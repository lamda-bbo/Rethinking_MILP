"""Separate out workloads that mostly reach low-capacity workers."""
import math

import gurobipy as gp
from gurobipy import GRB


class Partition:
    def __init__(self, p):
        self.p = p
        self.scale = max(p.c.values())
        means = sorted((sum(p.c[j] for j in js) / len(js), i)
                       for i, js in p.by_job.items())
        gap, n = max(((means[k][0] - means[k - 1][0], k)
                      for k in range(1, len(means))), default=(0., 0))
        group = {i for _, i in means[:n]} if gap > .10 * self.scale else set()
        self.A = [i for i in p.d if i not in group]
        self.B = sorted(group)
        order = sorted(p.c, key=p.c.get, reverse=True)
        self.b = [j for j in order if group.intersection(p.by_worker[j])]
        self.a = [j for j in order if not group.intersection(p.by_worker[j])]
        self.demand = math.fsum(p.d[i] for i in self.A)
        self.shared = {j for j in self.b if set(p.by_worker[j]) - group}
        self.patterns = {}
        self.alternatives = {}
        self.min_count = 0

    def estimate(self, spare):
        # Estimate the value of the last worker bought by A. These guesses
        # only choose multipliers. Every positive multiplier is valid.
        c = self.p.c
        peak = .36 * self.scale
        need = self.demand - spare + len(self.A) * .32 * self.scale
        for val in sorted((min(c[j], peak * len(self.p.by_worker[j]))
                           for j in self.a), reverse=True):
            need -= val
            if need <= 0:
                return val
        return min(c[j] for j in self.a)


class Reserve:
    """Upper envelope of how much group B can make available to A.

    For a price r, bound max(spare capacity on shared workers - r * count).
    B ignores which particular A workload can use the spare capacity.
    """

    def __init__(self, run, part):
        self.run, self.part = run, part
        self.bounds = []
        self.shared_order = []
        self.model = None
        if not part.B:
            part.patterns[0] = (0., frozenset())
            return
        p, b, jobs = part.p, part.b, set(part.B)
        m = self.model = run.model()
        use = self.use = m.addVars(b, vtype=GRB.BINARY)
        t = m.addVars(part.B, lb=p.floor)
        x = m.addVars([(i, j) for i, j in p.edge if i in jobs])
        available = self.available = {j: p.c[j] * use[j] - x.sum('*', j) for j in b}
        m.addConstrs(available[j] >= 0 for j in b)
        m.addConstrs(x.sum(i, '*') == p.d[i] + t[i] for i in part.B)
        m.addConstrs(x[i, j] <= t[i] for i, j in x)
        self.spare = gp.quicksum(available[j] for j in b if j in part.shared)
        self.count = use.sum()
        # A worker earlier in b has at least as much capacity. If it also
        # covers all B-neighbors and can spare at least as much, swapping
        # into it cannot hurt either subproblem objective.
        neighbors = {j: jobs.intersection(p.by_worker[j]) for j in b}

        def dominates(h, j):
            return neighbors[h] >= neighbors[j] and (
                j not in part.shared or h in part.shared)

        for k, j in enumerate(b):
            nearer = []
            for h in reversed(b[:k]):
                if dominates(h, j) and not any(dominates(h, g) for g in nearer):
                    order = m.addConstr(use[j] <= use[h])
                    if j in part.shared:
                        self.shared_order.append(order)
                    nearer.append(h)
        m.setObjective(self.count)
        if not run.optimize(m, 4.):
            return
        self.record()
        chosen = round(m.ObjVal)
        part.min_count = max(0, math.ceil(m.ObjBound - 1.e-5))
        fix = m.addConstr(self.count == chosen)
        m.setObjective(self.spare, GRB.MAXIMIZE)
        if run.optimize(m, 4.):
            self.record()
        m.remove(fix)
        m.addConstr(self.count >= part.min_count)

    def record(self):
        selected = frozenset(j for j, v in self.use.items() if v.X > .5)
        spare = self.spare.getValue()
        patterns = self.part.patterns
        if len(selected) not in patterns or spare > patterns[len(selected)][0]:
            patterns[len(selected)] = (spare, selected)

    def price(self, rate):
        part, m = self.part, self.model
        if m is None:
            return 0.
        # Slope is minus the number of B workers. A bound for a smaller
        # rate implies bounds for all larger rates.
        upper = min((val - (rate - r) * part.min_count
                     for r, val in self.bounds if rate >= r), default=math.inf)
        known = max(value - rate * n for n, (value, _) in part.patterns.items())
        if upper <= known + 1.e-6:
            return upper
        m.setObjective(self.spare - rate * self.count, GRB.MAXIMIZE)
        if self.run.optimize(m, 4.):
            self.record()
            upper = min(upper, m.ObjBound + 1.e-7)
        if math.isfinite(upper):
            self.bounds.append((rate, upper))
        return upper

    def multipliers(self, prices, surcharge):
        result = []
        for q, g in sorted(((q, g) for q in prices for g in (0., surcharge)),
                           key=lambda pair: pair[0] / (1 + pair[1])):
            upper = self.price(q / (1 + g))
            if math.isfinite(upper):
                result.append((q, g, upper))
        return result

    def weighted(self, rates, weights):
        """Value of spare capacity with worker-dependent weights."""
        part, m = self.part, self.model
        if m is None:
            return [(q, 0.) for q in rates]
        # Two shared workers now have different rewards. Ordering them
        # just by capacity and B edges would no longer be valid.
        if self.shared_order:
            m.remove(self.shared_order)
            self.shared_order.clear()
        reward = gp.quicksum(weights[j] * self.available[j] for j in part.shared)
        result = []
        best = math.inf
        for q in sorted(rates):
            if math.isfinite(best):
                result.append((q, best - q * part.min_count))
                continue
            m.setObjective(reward - q * self.count, GRB.MAXIMIZE)
            if not self.run.optimize(m, 2.):
                continue
            selected = frozenset(j for j, v in self.use.items() if v.X > .5)
            part.alternatives[selected] = self.spare.getValue()
            if m.ObjBound < GRB.INFINITY:
                upper = m.ObjBound + 1.e-7
                result.append((q, upper))
                if len(selected) == part.min_count and upper - m.ObjVal < 1.e-5:
                    best = upper + q * part.min_count
        return result

    def close(self):
        if self.model is not None:
            self.model.dispose()
