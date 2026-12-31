"""A capacity relaxation of the worker-selection problem.

For a job i, let t_i be its largest reservation. We may assume equality
between the total reservation and demand + t_i (by trimming any excess).
In group A, H denotes the A-only workers above a capacity threshold. The
model keeps their activation y_j and their total assigned work w_j. Other
supply, v_i, is allowed to move freely among jobs in A.

For q > 0, g >= 0, r = q / (1+g), take H large enough that every A-only
worker outside H has capacity <= r. Then

    sum(v) <= reserve_bound(r) + r * (K - sum(y))

for any feasible solution with K workers. Multiplying by (1+g) and using
sum(w) + sum(v) = demand(A) + sum(t) gives the master inequalities below.
We can relax K to be continuous. A lower bound on the master, rounded up,
also bounds the original count. The master only proposes workers. A
separate assignment LP must certify each solution.
"""
from statistics import median
import math

import gurobipy as gp
from gurobipy import GRB


class Projection:
    def __init__(self, run, part, prices, tight=False):
        self.run, self.part, self.p = run, part, part.p
        self.prices = prices
        self.tight = tight
        self.references = {i: set() for i in part.A}
        self.weighted = []
        self.A = part.A
        cutoff = min(q / (1 + g) for q, g, _ in prices)
        self.H = [j for j in part.a if self.p.c[j] >= cutoff - 1.e-10]
        self.high = set(self.H)
        self.adj = {i: [j for j in self.p.by_job[i] if j in self.high] for i in self.A}
        self.low_sets = []
        self.flow_cuts = []
        self.selection = None
        self.order = []
        self.target = None
        self.score = {}

    def strengthen(self, reserve, selected, trial):
        """Use a failed allocation's dual prices to identify scarce supply."""
        p = self.p
        typical = median(trial.demand_price[i] for i in self.A)
        if typical < 1.e-6:
            return
        weight = {i: min(1.15, max(0., trial.demand_price[i] / typical)) for i in self.A}
        for i in self.A:
            r = max(1, sum(j in selected for j in self.adj[i]) - 1)
            self.references[i].add(r)

        # Overloaded sets and cuts from neighborhoods of expensive jobs.
        for level in (.999, .95, .80):
            S = frozenset(i for i in self.A if weight[i] < level)
            if S and S not in self.low_sets:
                self.low_sets.append(S)
        for level in (1.0001, 1.004, 1.008, 1.012, 1.016, 1.020, 1.024, 1.028, 1.032):
            S = frozenset(i for i in self.A if weight[i] > level)
            if not S:
                continue
            F = frozenset(j for j in self.H
                          if sum(trial.peak[i] for i in p.by_worker[j] if i in S)
                          >= p.c[j] - 1.e-7)
            if (S, F) not in self.flow_cuts:
                self.flow_cuts.append((S, F))

        # Charge each shared worker rho per unit of spare capacity. Any
        # higher value on an incident job can be covered at most t_i times.
        rho = {}
        for j in self.part.shared:
            max_value = max(weight[i] for i in p.by_worker[j] if i in weight)
            price = trial.capacity_price.get(j, max_value * typical) / typical
            rho[j] = min(max_value, max(0., price))
        extra = {i: sum(max(0., weight[i] - rho[j]) for j in p.by_job[i] if j in rho)
                 for i in self.A}
        rates = sorted({q for q, _, _ in self.prices})
        for q, upper in reserve.weighted(rates, rho):
            # Workers outside H and B might now be worth more than q.
            upper += sum(max(0., p.c[j] * max(weight[i] for i in p.by_worker[j]) - q)
                         for j in self.part.a if j not in self.high)
            self.weighted.append((q, upper, weight, extra))

    def solve(self, seconds):
        m = self.run.model()
        try:
            return self.optimize(m, seconds)
        finally:
            m.dispose()

    def optimize(self, m, seconds):
        p = self.p
        qmax = max(q for q, _, _ in self.prices)
        qmin = min(q for q, _, _ in self.prices)
        n = {i: len(self.adj[i]) - 1 for i in self.A}
        if min(n.values()) < 1:
            return False

        # The individual coverage inequalities imply n_i*t_i + v_i >= d_i.
        # Lift the peak to T_i = max(t_i, d_i/n_i) for stronger bounds on
        # w_j when y_j is fractional. The extra amount h_i satisfies
        # n_i*h_i <= v_i. Relaxing the choice of h_i preserves the bound.
        L = {i: max(p.floor[i], p.d[i] / n[i]) for i in self.A}
        T = m.addVars(self.A, lb=L)
        h = m.addVars(self.A, ub={i: max(0., L[i] - p.floor[i]) for i in self.A})
        v = m.addVars(self.A)
        m.addConstrs(n[i] * h[i] <= v[i] for i in self.A)
        t = {i: T[i] - h[i] for i in self.A}
        y, w = {}, {}
        base_floor = p.floor if self.tight else L
        for j in self.H:
            jobs = p.by_worker[j]
            floor = sum(L[i] for i in jobs)
            cap = p.c[j]
            # If this worker were off we could set y=1 and w=qmax
            # without hurting any price inequality or overload cut.
            base = sum(base_floor[i] for i in jobs)
            rest_floor = min((sum(base_floor[i] for i in jobs if i not in S)
                              for S in self.low_sets), default=base)
            fixed = cap >= qmax and rest_floor >= qmax
            # Fixing the activation only guarantees credit qmax. Fix the
            # amount too only if every overload cut can absorb the full cap.
            if fixed and rest_floor >= cap:
                y[j], w[j] = 1., cap
                continue
            w[j] = m.addVar(ub=cap)
            if fixed:
                y[j] = 1.
            else:
                kind = GRB.CONTINUOUS if cap < qmin else GRB.BINARY
                y[j] = m.addVar(vtype=kind, ub=1.)
                m.addConstr(w[j] <= cap * y[j])
                if self.selection is not None:
                    y[j].Start = self.selection[j]
            if self.tight and base < cap:
                m.addConstr(w[j] <= gp.quicksum(t[i] for i in jobs) - base * (1 - y[j]))
            if floor < cap:
                m.addConstr(w[j] <= gp.quicksum(T[i] for i in jobs) - floor * (1 - y[j]))

        # If workers cannot give all their assigned work to the complement
        # of S, then S must be able to absorb the remainder.
        for S in self.low_sets:
            excess = []
            for j in self.H:
                jobs = p.by_worker[j]
                if S.isdisjoint(jobs):
                    continue
                rest = [i for i in jobs if i not in S]
                if sum(base_floor[i] for i in rest) >= p.c[j]:
                    continue
                if not rest:
                    excess.append(w[j])
                else:
                    z = m.addVar()
                    elsewhere = (gp.quicksum(t[i] - p.floor[i] * (1 - y[j]) for i in rest)
                                 if self.tight else gp.quicksum(T[i] for i in rest))
                    m.addConstr(z >= w[j] - elsewhere)
                    excess.append(z)
            m.addConstr(gp.quicksum(excess) <= gp.quicksum(p.d[i] + t[i] for i in S))

        # An inactive edge contributes zero. An active edge contributes
        # at most t_i. The floor term gives the same bound for fractional y
        # in the LP relaxation of these valid inequalities.
        for i in self.A:
            m.addConstr(n[i] * t[i] + v[i] >= p.d[i] + p.floor[i] *
                        (len(self.adj[i]) - gp.quicksum(y[j] for j in self.adj[i])))
            # If u is the number of active neighbors minus one, then
            # d <= u*t + v. At v=0 use a tangent of d/u at r. Choose the
            # v coefficient to be valid also at u=-1, t=floor. For any u
            # the worst t is either floor or d/u, so this covers both.
            for r in sorted(self.references[i]):
                d, ell = p.d[i], p.floor[i]
                a = (2*d/r + d/(r*r) - ell) / (d + ell)
                count_i = gp.quicksum(y[j] for j in self.adj[i]) - 1
                m.addConstr(t[i] + a*v[i] >= 2*d/r - (d/(r*r))*count_i)
        for S, F in self.flow_cuts:
            available = gp.quicksum(w[j] if self.tight else p.c[j] * y[j] for j in sorted(F))
            for i in sorted(S):
                available += v[i] + gp.quicksum(t[i] - p.floor[i] * (1 - y[j])
                                                for j in self.adj[i] if j not in F)
            m.addConstr(available >= gp.quicksum(p.d[i] + t[i] for i in sorted(S)))
        k = m.addVar(obj=1.)
        count = gp.quicksum(y.values())
        net = gp.quicksum(w.values()) - T.sum() + h.sum()
        for q, g, upper in self.prices:
            m.addConstr(net + q * (k - count) + (1 + g) * upper - g * v.sum()
                        >= self.part.demand)

        for q, upper, weight, extra in self.weighted:
            correction = gp.quicksum(extra[i] * t[i] - (weight[i] - 1) * v[i]
                                      for i in self.A)
            m.addConstr(net + q * (k - count) + upper + correction >= self.part.demand)

        if self.run.active is not None:
            m.Params.BestBdStop = len(self.run.active) - 1 + .0005
        m.Params.MIPGapAbs = .0001
        has_solution = self.run.optimize(m, seconds)
        if m.Status in (GRB.OPTIMAL, GRB.USER_OBJ_LIMIT, GRB.TIME_LIMIT, GRB.MEM_LIMIT):
            if abs(m.ObjBound) < len(p.c) + 1:
                self.run.lower = max(self.run.lower, m.ObjBound)
        if not has_solution:
            return False

        def value(a):
            return a if isinstance(a, float) else a.X

        self.target = math.ceil(m.ObjVal - 1.e-7)
        self.selection = {j: value(y[j]) for j in self.H}
        self.work = {j: value(w[j]) for j in self.H}
        self.peaks = dict(m.getAttr('X', T))
        self.t = {i: max(p.floor[i], self.peaks[i] - h[i].X) for i in self.A}
        self.v = dict(m.getAttr('X', v))
        self.run.log("count relaxation %.6f, bound %.6f" % (m.ObjVal, self.run.lower))
        # Rank the workers so the first few can extend a selection if
        # rounding alone does not yield a feasible flow.
        for j in self.part.a:
            act = self.selection.get(j, 0.)
            credit = self.work.get(j, 0.)
            if credit < 1.e-6 or 1.e-6 < act < .999999:
                credit = min(p.c[j], sum(self.t[i] for i in p.by_worker[j]))
            self.score[j] = credit + .01 * self.part.scale * act
        self.order = sorted(self.part.a, key=self.score.get, reverse=True)
        return True

    def separate(self):
        """Look for overloaded singleton jobs and a min-cut supply shortage."""
        p = self.p
        overloaded = set()
        peak = self.t if self.tight else self.peaks
        before = len(self.low_sets) + len(self.flow_cuts)
        for i in self.A:
            forced = sum(max(0., self.work[j] - sum(peak[a]
                             for a in p.by_worker[j] if a != i)) for j in self.adj[i])
            if forced > p.d[i] + self.t[i] + 1.e-6:
                overloaded.add(i)
                subset = frozenset([i])
                if subset not in self.low_sets:
                    self.low_sets.append(subset)
        if len(overloaded) > 1 and overloaded not in self.low_sets:
            self.low_sets.append(frozenset(overloaded))

        # Directed min cut. Sink-side jobs need their demand plus peak,
        # minus the contribution v. Each incident worker either pays its
        # capacity or the sum of the bounds on its arcs to sink-side jobs.
        with self.run.model() as m:
            jobs = m.addVars(self.A, ub=1.)
            workers = m.addVars(self.H, ub=1.)
            arc = m.addVars([(i, j) for i in self.A for j in self.adj[i]], ub=1.)
            m.addConstrs(arc[i, j] >= jobs[i] - workers[j] for i, j in arc)
            demand = gp.quicksum(jobs[i] * (p.d[i] + self.t[i] - self.v[i]) for i in self.A)
            supply = gp.quicksum(workers[j] * (self.work[j] if self.tight else
                                                p.c[j] * self.selection[j]) for j in self.H)
            supply += gp.quicksum(var * max(0., self.t[i] - p.floor[i] * (1 - self.selection[j]))
                                  for (i, j), var in arc.items())
            m.setObjective(demand - supply, GRB.MAXIMIZE)
            m.Params.Method = 1
            if self.run.optimize(m, 1.) and m.ObjVal > 1.e-6:
                S = frozenset(i for i in self.A if jobs[i].X > .5)
                F = frozenset(j for j in self.H if workers[j].X > .5
                              and not S.isdisjoint(p.by_worker[j]))
                if S and (S, F) not in self.flow_cuts:
                    self.flow_cuts.append((S, F))
        return before < len(self.low_sets) + len(self.flow_cuts)
