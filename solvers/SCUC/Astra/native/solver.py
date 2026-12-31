"""Find a day-ahead commitment and return a dispatch in the MPS variables."""
import json
import math
import os
import sys
import time
import traceback

import gurobipy as gp

from dispatch import near_jobs, prepare, refine
from paths import merge, nearby
from planning import assign_jobs, select
from units import Day, T, baseload, onvec, valid


def write_solution(path, names, values):
    answer = {k: x for k, x in zip(names, values) if x}
    payload = json.dumps(answer, separators=(",", ":"), allow_nan=False)
    temp = path + ".partial"
    with open(temp, "w") as f:
        f.write(payload)
    os.replace(temp, path)


def binary_schedule(d, seqs, batch):
    ones = set()
    for a, s in zip(d.gen, seqs):
        g = a.num
        if not valid(a, s):
            return None
        u = onvec(a, s)
        for t, online in enumerate(u):
            if online:
                ones.add(f"u[{g},{t}]")
        last = -T
        for t in s:
            if u[t]:
                ones.add(f"v[{g},{t}]")
                warm = int(last >= 1 and t-last < a.tier)
                ones.add(f"sigma[{g},{t},{warm}]")
            else:
                ones.add(f"w[{g},{t}]")
                last = t
    for h in d.hz:
        for t in range(T):
            ones.add(f"zband[{h},{t},1]")
    for b, k in zip(d.batch, batch):
        ones.add(f"batch[{b.num},{k}]")
    return ones


class Incumbent:
    def __init__(self, d, path):
        self.d = d
        self.path = path
        self.cost = math.inf
        self.seqs = None
        self.batch = None
        self.model = None

    def dispose(self):
        if self.model is not None:
            self.model.dispose()

    def polish(self, seqs, batch, seconds=13, repeat=False):
        """Fix the discrete schedule in a copy of the unmodified input.

        Optimize the battery modes with both reserve requirements present.
        The original model also enforces the individual ramp and offer rows,
        all line limits, volume balances and terminal conditions.
        """
        d = self.d
        if d.left() < 5:
            return False
        if not repeat and self.seqs == seqs and self.batch == tuple(batch):
            return False
        ones = binary_schedule(d, seqs, batch)
        if ones is None:
            return False
        if self.model is None:
            self.model = m = d.model.copy()
            types = m.getAttr("VType")
            lb, ub = m.getAttr("LB"), m.getAttr("UB")
            fixed = [(n, v) for i, (n, v) in enumerate(zip(d.names, m.getVars()))
                     if types[i] == "B" and lb[i] < ub[i] and
                     not n.startswith(("ych[", "ydis[", "battery_hour["))]
            self.names, self.variables = zip(*fixed)
            m.Params.Method = 2
            m.Params.Cuts = 0
            m.Params.MIPGap = 1.e-6
            m.Params.MIPGapAbs = 65.
            m.Params.IntFeasTol = 1.e-8
            m.Params.FeasibilityTol = 1.e-8
        m = self.model
        m.reset()
        choices = [int(n in ones) for n in self.names]
        m.setAttr("LB", self.variables, choices)
        m.setAttr("UB", self.variables, choices)
        if not d.solve(m, seconds):
            print("No dispatch", m.Status, round(d.left(), 2))
            return False
        print("Dispatch", round(m.ObjVal, 3), "remaining", round(d.left(), 2))
        if m.ObjVal >= self.cost or m.MaxVio > 8.e-7:
            return False
        write_solution(self.path, d.names, m.getAttr("X"))
        self.seqs, self.batch = seqs, tuple(batch)
        self.cost = m.ObjVal
        print("Saved", round(self.cost, 5))
        return True


def restore(best, batch, menus, ref):
    """Search alternate commitments when the first dispatch fails."""
    d = best.d
    if ref is None:
        ref = [baseload(a)[0] if not a.kind else () for a in d.gen]
    alt = [[] for _ in batch]
    if d.left() > 65:
        base = merge(nearby(d, ref, 2, True), [v[:4] for v in menus])
        result = refine(d, batch, ref, alt, base, 28)
        if result and best.polish(result[1], result[2], 18):
            return True
    if d.left() > 68:
        fast = []
        for a, s in zip(d.gen, ref):
            x = [s]
            if a.kind == 0:
                x += baseload(a)
            elif a.kind == 1:
                x.extend([(), (2,), (2, 64)] if a.initial else [(), (0,), (20,), (56,), (65,)])
            else:
                x.extend([(), (0,), (0, 12), (0, 36), (60,), (68,)])
            fast.append(list(dict.fromkeys(v for v in x if valid(a, v))))
        result = refine(d, batch, ref, alt, fast, 40)
        if result and best.polish(result[1], result[2], 18):
            return True
    return False


def optimize(best):
    d = best.d
    batch = assign_jobs(d, 36)
    if batch is None:
        return
    print("Jobs", round(d.left(), 2))
    menus, wider, grid = prepare(d, batch)
    seed = select(d, batch, menus, 20, grid)
    if seed:
        best.polish(*seed, seconds=12)
    if best.seqs is None and not restore(best, batch, menus, seed[0] if seed else None):
        return
    print("First", best.cost, round(d.left(), 2))
    seqs, batch = best.seqs, best.batch
    for g, s in enumerate(seqs):
        if s not in wider[g]:
            wider[g].insert(0, s)

    # Reconsider whole-hour placements jointly with the individual unit
    # trajectories, then move starts at quarter-hour resolution.
    if d.left() > 103:
        v = select(d, batch, wider, min(68, d.left()-90), grid, 12, seqs)
        if v:
            seqs, batch = v
    if d.left() > 43:
        result = refine(d, batch, seqs, near_jobs(d, batch, 4), nearby(d, seqs, 3),
                        min(50, d.left()-24))
        if result is None and d.left() > 55:
            result = refine(d, batch, seqs, near_jobs(d, batch, 1),
                            nearby(d, seqs, 2, True), 29)
        if result and result[0] < best.cost:
            best.polish(result[1], result[2], 12)
    print("Second", best.cost, round(d.left(), 2))

    if d.left() > 46:
        batch, seqs = best.batch, best.seqs
        local = merge(nearby(d, seqs, 2, True), [v[:3] for v in wider])
        result = refine(d, batch, seqs, near_jobs(d, batch, 1), local, min(60, d.left()-23))
        if result and result[0] < best.cost-25:
            best.polish(result[1], result[2], 13)
    print("Third", best.cost, round(d.left(), 2))

    if d.left() > 38:
        batch, seqs = best.batch, best.seqs
        width = 8 if d.left() > 60 else 4
        result = refine(d, batch, seqs, near_jobs(d, batch, width), nearby(d, seqs, 3),
                        min(58, d.left()-22))
        if result and result[0] < best.cost-25:
            best.polish(result[1], result[2], 18)
    print("Final", best.cost, round(d.left(), 2))


def fallback(m, path, deadline):
    """Direct optimization if the structured approach is unavailable."""
    if deadline-time.monotonic() <= 6:
        return
    m.Params.MIPFocus = 1
    m.Params.Method = 2
    m.Params.IntFeasTol = 1.e-8
    m.Params.FeasibilityTol = 1.e-8
    m.Params.NoRelHeurTime = min(55., .5*(deadline-time.monotonic()))
    m.Params.TimeLimit = max(.001, deadline-time.monotonic()-6)
    m.optimize()
    if m.SolCount and m.MaxVio <= 8.e-7:
        write_solution(path, m.getAttr("VarName"), m.getAttr("X"))


def solve(mps, out):
    deadline = float(os.environ["MEB_CASE_DEADLINE"])
    with gp.Env(empty=True) as env:
        env.setParam("OutputFlag", 0)
        env.setParam("ThreadLimit", 2)
        env.start()
        with gp.read(mps, env=env) as m:
            m.Params.Threads = 2
            m.Params.Seed = 0
            m.Params.SoftMemLimit = 1.95
            best = None
            try:
                d = Day(m, env, deadline)
                best = Incumbent(d, out)
                optimize(best)
            except Exception:
                traceback.print_exc()
            finally:
                if best is not None:
                    best.dispose()
            if best is None or best.seqs is None:
                fallback(m, out, deadline)


if __name__ == "__main__":
    solve(*sys.argv[1:])
