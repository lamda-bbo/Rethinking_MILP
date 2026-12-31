"""Read the original matrix, recognize the assignment graph, and check output."""
import json
import math
import os
import time
from collections import defaultdict
from pathlib import Path

import gurobipy as gp
from gurobipy import GRB


class OtherModel(ValueError):
    pass


def require(cond):
    if not cond:
        raise OtherModel("Unexpected input structure")


class Instance:
    def __init__(self, original):
        # Identify the rows by their coefficients. Work on the graph of
        # non-fixed reservations only, preserving the names for final output.
        require(not (original.NumQConstrs or original.NumQNZs or
                     original.NumGenConstrs or original.NumSOS))
        require(original.ModelSense == GRB.MINIMIZE)
        names = original.getAttr('VarName')
        lb = original.getAttr('LB')
        ub = original.getAttr('UB')
        types = original.getAttr('VType')
        obj = original.getAttr('Obj')
        require(all(v == 0 for v in lb))
        binary = {k for k, tp in enumerate(types) if tp == 'B'}
        require(binary and all(obj[k] > 0 and ub[k] == 1 for k in binary))
        require(all((tp == 'C' and obj[k] == 0) or k in binary for k, tp in enumerate(types)))
        self.worker = {k: names[k] for k in sorted(binary)}
        self.cost = {k: obj[k] for k in self.worker}
        links, limits, rows = {}, [], []
        for row, sense, rhs in zip(original.getConstrs(), original.getAttr('Sense'),
                                   original.getAttr('RHS')):
            expr = original.getRow(row)
            if sense == '>' and rhs == 0:
                require(expr.size() == 2)
                k, j = expr.getVar(0).index, expr.getVar(1).index
                v, u = expr.getCoeff(0), expr.getCoeff(1)
                if k in binary:
                    k, j, v, u = j, k, u, v
                require(j in binary and k not in binary and v == -1 and u > 0)
                if ub[k]:
                    require(k not in links)
                    links[k] = j, min(u, ub[k])
            else:
                members = set()
                for p in range(expr.size()):
                    k = expr.getVar(p).index
                    if ub[k]:
                        require(k not in binary and expr.getCoeff(p) == 1)
                        members.add(k)
                if sense == '<' and rhs >= 0:
                    if members:
                        limits.append((members, rhs))
                else:
                    require(sense == '>' and rhs > 0 and len(members) >= 2)
                    rows.append((members, rhs))

        require(len(links) == sum(t == 'C' and b > 0 for t, b in zip(types, ub)))
        linked = defaultdict(set)
        for k, (j, _) in links.items():
            linked[j].add(k)
        self.c = {}
        for members, rhs in limits:
            j = links[next(iter(members))][0]
            require(j not in self.c and members == linked[j] and rhs > 0)
            self.c[j] = rhs
        require(set(self.c) == set(linked))

        # In a failure group on n >= 3 edges, every row intersects every
        # other row. Use that fact to group them, then check all n omissions.
        index = {}
        groups = []
        for members, rhs in rows:
            i = next((index[k] for k in members if k in index), len(groups))
            if i == len(groups):
                groups.append((set(), [], rhs))
            edges, failures, d = groups[i]
            require(d == rhs)
            for k in members:
                require(index.setdefault(k, i) == i)
            edges.update(members)
            failures.append(members)
        require(set(index) == set(links))
        self.d, self.edge, self.limit = {}, {}, {}
        self.by_job = {}
        self.by_worker = {j: [] for j in self.c}
        self.floor = {}
        for i, (edges, failures, d) in enumerate(groups):
            require(len(edges) == len(failures) and
                    all(len(s) == len(edges) - 1 for s in failures) and
                    {next(iter(edges - s)) for s in failures} == edges)
            self.d[i] = d
            self.by_job[i] = []
            for k in sorted(edges):
                j, u = links[k]
                require((i, j) not in self.edge)
                self.edge[i, j] = names[k]
                self.limit[i, j] = min(u, self.c[j])
                self.by_job[i].append(j)
                self.by_worker[j].append(i)
            # Minimum possible peak reservation for this workload.
            vals = sorted(self.limit[i, j] for j in self.by_job[i])
            left = d
            for p, cap in enumerate(vals[:-1]):
                h = left / (len(vals) - p - 1)
                if h <= cap + 1e-10:
                    break
                left -= cap
            else:
                raise OtherModel("Infeasible single workload")
            self.floor[i] = max(0., h - 1e-10)
        self.unit = len(set(self.cost.values())) == 1
        self.full_edges = all(b == self.c[j] for (_, j), b in self.limit.items())

    def validate(self, amounts):
        loads = defaultdict(list)
        used = defaultdict(list)
        for (i, j), val in amounts.items():
            if not (0. <= val <= self.limit[i, j] + 1.e-7):
                return False
            loads[i].append(val)
            used[j].append(val)
        if any(math.fsum(values) > self.c[j] + 1.e-7 for j, values in used.items()):
            return False
        for i, d in self.d.items():
            if not loads[i] or math.fsum(loads[i]) - max(loads[i]) < d - 1.e-7:
                return False
        return True


def atomic_write(path, data):
    tmp = path.with_name(path.name + '.partial')
    with open(tmp, 'w') as f:
        json.dump(data, f, allow_nan=False, separators=(',', ':'))
    os.replace(tmp, path)


class Run:
    def __init__(self, env, output, deadline):
        self.env, self.output, self.deadline = env, Path(output), deadline
        self.started = time.monotonic()
        self.best = math.inf
        self.active = None
        self.lower = 0.

    def left(self):
        return self.deadline - time.monotonic() - 2.

    def log(self, *args):
        print('%.2fs' % (time.monotonic() - self.started), *args, flush=True)

    def model(self):
        m = gp.Model(env=self.env)
        m.Params.Threads = 2
        m.Params.Seed = 0
        m.Params.OutputFlag = 0
        m.Params.SoftMemLimit = 1.65
        m.Params.FeasibilityTol = 1.e-9
        m.Params.IntFeasTol = 1.e-8
        m.Params.OptimalityTol = 1.e-8
        m.Params.MIPGap = 0.
        return m

    def optimize(self, model, seconds):
        left = min(seconds, self.left())
        if left < .01:
            return False
        model.Params.TimeLimit = left
        model.optimize()
        return model.SolCount > 0

    def offer(self, problem, amounts):
        # Store only active workers with a positive reservation. These are
        # the only workers needed by the proposed continuous assignment.
        selection = frozenset(j for i, j in amounts)
        value = math.fsum(problem.cost[j] for j in selection)
        if value >= self.best or not problem.validate(amounts):
            return False
        data = {problem.worker[j]: 1 for j in selection}
        data.update({problem.edge[e]: x for e, x in amounts.items()})
        atomic_write(self.output, data)
        self.best, self.active = value, selection
        self.log("saved", value, "using", len(selection), "workers")
        return True

    def done(self):
        return self.active is not None and self.lower > len(self.active) - 1 + .0002
