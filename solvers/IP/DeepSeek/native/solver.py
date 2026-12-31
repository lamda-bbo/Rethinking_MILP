#!/usr/bin/env python3
"""Portfolio heuristic and exact LNS solver for balanced item placement."""
import glob
import itertools
import json
import math
import os
import random
import re
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

import gurobipy as gp


# ---------------------------------------------------------------------------
# Original-model parsing and structured state


def parse_model(model):
    place_re = re.compile(r"place_(\d+)_(\d+)$")
    deficit_re = re.compile(r"deficit_(\d+)_(\d+)$")
    max_re = re.compile(r"max_deficit_(\d+)$")
    places = {}
    deficit_vars = {}
    max_vars = {}
    for var in model.getVars():
        name = var.VarName
        mo = place_re.fullmatch(name)
        if mo:
            places[(int(mo.group(1)), int(mo.group(2)))] = var
            continue
        mo = deficit_re.fullmatch(name)
        if mo:
            deficit_vars[(int(mo.group(1)), int(mo.group(2)))] = var
            continue
        mo = max_re.fullmatch(name)
        if mo:
            max_vars[int(mo.group(1))] = var
            continue
        raise ValueError("unrecognized model variable")

    n = max(i for i, _ in places) + 1
    k = max(b for _, b in places) + 1
    R = max(r for _, r in deficit_vars) + 1
    if len(places) != n * k or len(deficit_vars) != k * R or len(max_vars) != R:
        raise ValueError("incomplete variable grid")
    if R > 16:
        raise ValueError("too many resources")

    for var in places.values():
        if str(var.VType) != "B" or abs(var.Obj) > 1e-12:
            raise ValueError("unexpected placement variable")
    for var in deficit_vars.values():
        if str(var.VType) != "C" or abs(var.Obj - 1.0) > 1e-9:
            raise ValueError("unexpected deficit variable")
    for var in max_vars.values():
        if str(var.VType) != "C":
            raise ValueError("unexpected max variable")

    wd = [[0.0] * n for _ in range(R)]
    ws = [[[0.0] * n for _ in range(k)] for _ in range(R)]
    wd_seen = [[False] * n for _ in range(R)]
    ws_seen = [[[False] * n for _ in range(k)] for _ in range(R)]
    for i in range(n):
        for b in range(k):
            var = places.get((i, b))
            if var is None:
                raise ValueError("missing placement variable")
            col = model.getCol(var)
            for z in range(col.size()):
                con = col.getConstr(z)
                coeff = col.getCoeff(z)
                name = con.ConstrName
                parts = name.split("_")
                if name.startswith("copies_ct_"):
                    if abs(coeff - 1.0) > 1e-12:
                        raise ValueError("unexpected copy coefficient")
                elif parts[0] == "supply" and parts[1] == "ct":
                    bb, rr = int(parts[2]), int(parts[3])
                    if bb != b:
                        raise ValueError("non-separable supply row")
                    ws[rr][b][i] = coeff
                    ws_seen[rr][b][i] = True
                elif parts[0] == "deficit" and parts[1] == "ct":
                    bb, rr = int(parts[2]), int(parts[3])
                    if bb != b:
                        raise ValueError("non-separable deficit row")
                    if wd_seen[rr][i] and abs(wd[rr][i] - coeff) > 1e-10:
                        raise ValueError("bin-dependent deficit weight")
                    wd[rr][i] = coeff
                    wd_seen[rr][i] = True
                else:
                    raise ValueError("unexpected placement row")

    target = [0.0] * R
    maxcoef = [0.0] * R
    cap = {}
    seen = set()
    for con in model.getConstrs():
        name = con.ConstrName
        parts = name.split("_")
        if name.startswith("copies_ct_"):
            if str(con.Sense) not in ("=", "==") or abs(con.RHS - 1.0) > 1e-9:
                raise ValueError("unexpected copy row")
        elif parts[0] == "supply" and parts[1] == "ct":
            b, r = int(parts[2]), int(parts[3])
            if str(con.Sense) not in ("<", "<="):
                raise ValueError("unexpected supply row")
            cap[(b, r)] = con.RHS
            seen.add(("supply", b, r))
        elif parts[0] == "deficit" and parts[1] == "ct":
            b, r = int(parts[2]), int(parts[3])
            if str(con.Sense) not in (">", ">="):
                raise ValueError("unexpected deficit row")
            if r in target and target[r] != 0.0 and abs(target[r] - con.RHS) > 1e-10:
                raise ValueError("bin-dependent target")
            target[r] = con.RHS
            seen.add(("deficit", b, r))
        elif parts[0] == "max" and parts[1] == "deficit":
            seen.add(("max", int(parts[3]), int(parts[4])))
        else:
            raise ValueError("unexpected constraint")
    if len(seen) != k * R * 3:
        raise ValueError("incomplete constraint grid")
    for r in range(R):
        if any(not wd_seen[r][i] for i in range(n)):
            raise ValueError("missing deficit weight")
        for b in range(k):
            if any(not ws_seen[r][b][i] for i in range(n)):
                raise ValueError("missing supply weight")
        var = max_vars.get(r)
        if var is None:
            raise ValueError("missing max variable")
        maxcoef[r] = var.Obj

    names = {
        "place": [[places[i, b].VarName for b in range(k)] for i in range(n)],
        "deficit": [[deficit_vars[b, r].VarName for r in range(R)] for b in range(k)],
        "max": [max_vars[r].VarName for r in range(R)],
    }
    return n, k, R, wd, ws, target, cap, maxcoef, names


def supply_feasible(inv, x, tol=8e-7):
    n, k, R, wd, ws, target, cap, maxcoef, names = inv
    loads = [[0.0] * R for _ in range(k)]
    for i, b in enumerate(x):
        if b < 0 or b >= k:
            return False
        for r in range(R):
            loads[b][r] += ws[r][b][i]
    return all(loads[b][r] <= cap[(b, r)] + tol for b in range(k) for r in range(R))


class State:
    __slots__ = ("inv", "x", "ld", "maxdef", "total_def", "obj")

    def __init__(self, inv, x):
        n, k, R, wd, ws, target, cap, maxcoef, names = inv
        self.inv = inv
        self.x = x[:]
        ld = [[0.0] * R for _ in range(k)]
        for i, b in enumerate(x):
            for r in range(R):
                ld[b][r] += wd[r][i]
        self.ld = ld
        d = [[max(0.0, target[r] - ld[b][r]) for r in range(R)] for b in range(k)]
        self.maxdef = [max(d[b][r] for b in range(k)) for r in range(R)]
        self.total_def = sum(sum(row) for row in d)
        self.obj = self.total_def + sum(maxcoef[r] * self.maxdef[r] for r in range(R))

    def feasible(self):
        return supply_feasible(self.inv, self.x)


# ---------------------------------------------------------------------------
# Temporary data files and C++ search interfaces


def write_data(inv, path):
    n, k, R, wd, ws, target, cap, maxcoef, names = inv
    with open(path, "w") as f:
        f.write(f"{n} {k} {R}\n")
        f.write(" ".join(repr(target[r]) for r in range(R)) + "\n")
        f.write(" ".join(repr(maxcoef[r]) for r in range(R)) + "\n")
        f.write(" ".join(repr(cap[(b, r)]) for b in range(k) for r in range(R)) + "\n")
        f.write(" ".join(repr(wd[r][i]) for r in range(R) for i in range(n)) + "\n")
        f.write(" ".join(repr(ws[r][b][i]) for r in range(R) for b in range(k) for i in range(n)) + "\n")


def write_perturbed_data(inv, path, delta, pseed):
    n, k, R, wd, ws, target, cap, maxcoef, names = inv
    H = min(5, k - 1)
    heavy = set(sorted(range(n), key=lambda i: (-sum(wd[r][i] for r in range(R)), i))[:H])
    lights = [i for i in range(n) if i not in heavy]
    rng = random.Random(pseed)
    nw = [row[:] for row in wd]
    if lights:
        for r in range(R):
            off = [rng.uniform(-delta, delta) for _ in lights]
            mean = sum(off) / len(off)
            for i, o in zip(lights, off):
                nw[r][i] += o - mean
    with open(path, "w") as f:
        f.write(f"{n} {k} {R}\n")
        f.write(" ".join(repr(target[r]) for r in range(R)) + "\n")
        f.write(" ".join(repr(maxcoef[r]) for r in range(R)) + "\n")
        f.write(" ".join(repr(cap[(b, r)]) for b in range(k) for r in range(R)) + "\n")
        f.write(" ".join(repr(nw[r][i]) for r in range(R) for i in range(n)) + "\n")
        f.write(" ".join(repr(ws[r][b][i]) for r in range(R) for b in range(k) for i in range(n)) + "\n")


def read_solution_file(path, n):
    lines = Path(path).read_text().splitlines()
    x = list(map(int, lines[2].split()))
    if len(x) != n:
        raise ValueError("bad solution file")
    return x


def save_solution_file(path, st):
    n, k, R = st.inv[0], st.inv[1], st.inv[2]
    tmp = path + ".tmp"
    with open(tmp, "w") as f:
        f.write(f"{st.obj:.17g} {st.total_def:.17g} {sum(st.maxdef):.17g}\n")
        f.write(" ".join(f"{v:.17g}" for v in st.maxdef) + "\n")
        f.write(" ".join(map(str, st.x)) + "\n")
    os.replace(tmp, path)


def read_attach_labels(path, n):
    lines = Path(path).read_text().splitlines()
    labels = list(map(int, lines[1].split()))
    if len(labels) != n:
        raise ValueError("bad attachment file")
    return labels


def write_attach_labels(path, labels):
    with open(path, "w") as f:
        f.write("0 0 0\n")
        f.write(" ".join(map(str, labels)) + "\n")


def start_proc(args):
    return subprocess.Popen(args, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def wait_proc(proc, timeout):
    try:
        return proc.wait(timeout=timeout)
    except subprocess.TimeoutExpired:
        proc.kill()
        proc.wait()
        return None


# ---------------------------------------------------------------------------
# Exact subproblem LNS


def solve_subset(inv, x, subset, env, timelimit, threads=2):
    n, k, R, wd, ws, target, cap, maxcoef, names = inv
    subset = tuple(sorted(subset))
    fixed_bins = [b for b in range(k) if b not in subset]
    items = [i for i in range(n) if x[i] in subset]
    ld = [[0.0] * R for _ in range(k)]
    for i, b in enumerate(x):
        for r in range(R):
            ld[b][r] += wd[r][i]
    fixed_max = [max([max(0.0, target[r] - ld[b][r]) for b in fixed_bins] or [0.0])
                 for r in range(R)]
    cur_max = [max(max(0.0, target[r] - ld[b][r]) for b in range(k)) for r in range(R)]
    cur_model_obj = sum(max(0.0, target[r] - ld[b][r]) for b in subset for r in range(R))
    cur_model_obj += sum(maxcoef[r] * cur_max[r] for r in range(R))
    cutoff = cur_model_obj - 1e-7

    m = gp.Model(env=env)
    m.Params.OutputFlag = 0
    m.Params.Threads = threads
    m.Params.Seed = 0
    m.Params.TimeLimit = max(0.02, timelimit)
    m.Params.MIPGap = 1e-9
    m.Params.MIPGapAbs = 1e-10
    m.Params.MIPFocus = 1
    m.Params.Cutoff = cutoff
    y = {}
    for i in items:
        for b in subset:
            y[i, b] = m.addVar(vtype=gp.GRB.BINARY)
        m.addConstr(gp.quicksum(y[i, b] for b in subset) == 1)
    d = {}
    for b in subset:
        for r in range(R):
            d[b, r] = m.addVar(lb=0.0, ub=max(1.0, target[r]))
            m.addConstr(d[b, r] + gp.quicksum(wd[r][i] * y[i, b] for i in items) >= target[r])
    md = {}
    for r in range(R):
        md[r] = m.addVar(lb=fixed_max[r], ub=max(1.0, target[r]))
        for b in subset:
            m.addConstr(md[r] >= d[b, r])
    for b in subset:
        for r in range(R):
            m.addConstr(gp.quicksum(ws[r][b][i] * y[i, b] for i in items) <= cap[(b, r)])
    m.setObjective(
        gp.quicksum(d[b, r] for b in subset for r in range(R))
        + gp.quicksum(maxcoef[r] * md[r] for r in range(R)),
        gp.GRB.MINIMIZE,
    )
    m.update()
    for i in items:
        for b in subset:
            y[i, b].Start = 1.0 if x[i] == b else 0.0
    for b in subset:
        for r in range(R):
            d[b, r].Start = max(0.0, target[r] - ld[b][r])
    for r in range(R):
        md[r].Start = cur_max[r]
    m.optimize()
    if m.SolCount == 0:
        m.dispose()
        return None
    newx = x[:]
    for i in items:
        for b in subset:
            if y[i, b].X > 0.5:
                newx[i] = b
                break
    m.dispose()
    return newx


def rank_combos(combos, st, rng):
    n, k, R = st.inv[0], st.inv[1], st.inv[2]
    worst = [min(range(k), key=lambda b: st.ld[b][r]) for r in range(R)]
    counts = [0] * k
    for b in st.x:
        counts[b] += 1
    small = [b for b in range(k) if counts[b] <= max(6, n // (2 * k))]
    ranked = []
    for s in combos:
        key = sum(10.0 for b in worst if b in s)
        key += sum((2.0 if b in small else 0.0) + sum(st.ld[b]) for b in s)
        key += rng.random() * 0.01
        ranked.append((key, s))
    ranked.sort(reverse=True)
    return [s for _, s in ranked]


def run_lns_block(inv, x, env, seconds, kind, rng, executor=None):
    n, k, R, wd, ws, target, cap, maxcoef, names = inv
    st = State(inv, x)
    end = time.monotonic() + seconds
    size = 3
    tlim = 0.5
    if kind == 1:
        tlim = 1.0
    elif kind == 2:
        tlim = -1.0
    elif kind == 3:
        size = 4
        tlim = 1.0
    combos = list(itertools.combinations(range(k), size))

    if executor is None:
        while time.monotonic() < end:
            for subset in rank_combos(combos, st, rng):
                if time.monotonic() >= end:
                    break
                if tlim < 0.0:
                    cnt = sum(1 for v in st.x if v in subset)
                    tl = 0.55 if cnt <= 42 else (1.1 if cnt <= 54 else 1.7)
                else:
                    tl = tlim
                nx = solve_subset(inv, st.x, subset, env,
                                  min(tl, max(0.03, end - time.monotonic())))
                if nx is not None and supply_feasible(inv, nx):
                    ns = State(inv, nx)
                    if ns.obj < st.obj - 1e-9:
                        st = ns
        return st

    while time.monotonic() < end:
        ranked = rank_combos(combos, st, rng)
        pos = 0
        while pos < len(ranked) and time.monotonic() < end:
            base = st
            batch = ranked[pos:pos + 2]
            pos += len(batch)
            tasks = []
            for subset in batch:
                if tlim < 0.0:
                    cnt = sum(1 for v in base.x if v in subset)
                    tl = 0.55 if cnt <= 42 else (1.1 if cnt <= 54 else 1.7)
                else:
                    tl = tlim
                tl = min(tl, max(0.03, end - time.monotonic()))
                tasks.append((subset, tl))
            futs = [executor.submit(solve_subset, inv, base.x, subset, env, tl, 1)
                    for subset, tl in tasks]
            results = [f.result() for f in futs]
            improved = None
            for nx in results:
                if nx is not None and supply_feasible(inv, nx):
                    ns = State(inv, nx)
                    if ns.obj < base.obj - 1e-9 and (improved is None or ns.obj < improved.obj):
                        improved = ns
            if improved is not None:
                st = improved
                break
    return st


# ---------------------------------------------------------------------------
# Surrogate attachment model and starts


def surrogate_supported(inv):
    n, k, R, wd, ws, target, cap, maxcoef, names = inv
    if n < 10 or k < 7 or R > 8:
        return False
    for r in range(R):
        c0 = cap[(0, r)]
        w0 = [ws[r][0][i] for i in range(n)]
        for b in range(1, k):
            if abs(cap[(b, r)] - c0) > 1e-12:
                return False
            if any(abs(ws[r][b][i] - w0[i]) > 1e-12 for i in range(n)):
                return False
    norms = sorted((sum(wd[r][i] for r in range(R)) for i in range(n)), reverse=True)
    return norms[4] > 1.5 and norms[5] < 0.6 * norms[4]


def surrogate_value(inv, x):
    n, k, R, wd, ws, target, cap, maxcoef, names = inv
    H = min(5, k - 1)
    heavy = sorted(range(n), key=lambda i: (-sum(wd[r][i] for r in range(R)), i))[:H]
    hbins = [x[i] for i in heavy]
    if len(set(hbins)) != H:
        return 1e100
    S = [[0.0] * R for _ in range(H)]
    for i in range(n):
        if i not in heavy and x[i] in hbins:
            j = hbins.index(x[i])
            for r in range(R):
                S[j][r] += wd[r][i]
    pbins = [b for b in range(k) if b not in hbins]
    if not pbins:
        return 1e100
    q = len(pbins)
    pond = [sum(wd[r][i] for i in range(n) if i not in heavy and x[i] in pbins) / q
            for r in range(R)]
    pd = [max(0.0, target[r] - pond[r]) for r in range(R)]
    hd = [[max(0.0, target[r] - wd[r][heavy[j]] - S[j][r]) for r in range(R)]
          for j in range(H)]
    md = [max([pd[r]] + [hd[j][r] for j in range(H)]) for r in range(R)]
    return (sum(maxcoef[r] * md[r] for r in range(R)) + q * sum(pd)
            + sum(sum(row) for row in hd))


def solve_surrogate_mip(inv, init_labels, env, timelimit):
    n, k, R, wd, ws, target, cap, maxcoef, names = inv
    H = min(5, k - 1)
    Q = k - H
    heavy = sorted(range(n), key=lambda i: (-sum(wd[r][i] for r in range(R)), i))[:H]
    hpos = {heavy[j]: j for j in range(H)}
    lights = [i for i in range(n) if i not in hpos]
    hload = [[wd[r][heavy[j]] for r in range(R)] for j in range(H)]
    hsup = [[ws[r][j][heavy[j]] for r in range(R)] for j in range(H)]
    TL = [sum(wd[r][i] for i in lights) for r in range(R)]
    TLS = [sum(ws[r][H][i] for i in lights) for r in range(R)]

    m = gp.Model(env=env)
    m.Params.OutputFlag = 0
    m.Params.Threads = 2
    m.Params.Seed = 0
    m.Params.TimeLimit = max(0.2, timelimit)
    m.Params.MIPFocus = 1
    m.Params.MIPGap = 1e-9
    x = {}
    for i in lights:
        for j in range(H):
            x[i, j] = m.addVar(vtype=gp.GRB.BINARY)
        m.addConstr(gp.quicksum(x[i, j] for j in range(H)) <= 1)
    dp = {}
    dh = {}
    for r in range(R):
        ub = max(1.0, target[r])
        dp[r] = m.addVar(lb=0.0, ub=ub)
        m.addConstr(
            dp[r] + (TL[r] - gp.quicksum(wd[r][i] * x[i, j] for i in lights for j in range(H))) / Q
            >= target[r]
        )
        m.addConstr(
            (TLS[r] - gp.quicksum(ws[r][j][i] * x[i, j] for i in lights for j in range(H))) / Q
            <= sum(cap[(b, r)] for b in range(H, k)) / Q
        )
        for j in range(H):
            dh[j, r] = m.addVar(lb=0.0, ub=ub)
            m.addConstr(dh[j, r] + hload[j][r]
                        + gp.quicksum(wd[r][i] * x[i, j] for i in lights) >= target[r])
            m.addConstr(hsup[j][r]
                        + gp.quicksum(ws[r][j][i] * x[i, j] for i in lights) <= cap[(j, r)])
    md = {}
    for r in range(R):
        md[r] = m.addVar(lb=0.0, ub=max(1.0, target[r]))
        m.addConstr(md[r] >= dp[r])
        for j in range(H):
            m.addConstr(md[r] >= dh[j, r])
    m.setObjective(
        gp.quicksum(dh[j, r] for j in range(H) for r in range(R))
        + Q * gp.quicksum(dp[r] for r in range(R))
        + gp.quicksum(maxcoef[r] * md[r] for r in range(R)),
        gp.GRB.MINIMIZE,
    )
    m.update()
    for i in lights:
        for j in range(H):
            x[i, j].Start = 1.0 if init_labels[i] == j else 0.0
    m.optimize()
    labels = [H] * n
    for j in range(H):
        labels[heavy[j]] = j
    if m.SolCount:
        for i in lights:
            for j in range(H):
                if x[i, j].X > 0.5:
                    labels[i] = j
                    break
    else:
        labels = init_labels[:]
    m.dispose()
    return labels


# ---------------------------------------------------------------------------
# Output validation and atomic writing


def build_values(inv, st):
    n, k, R, wd, ws, target, cap, maxcoef, names = inv
    d = [[max(0.0, target[r] - st.ld[b][r]) for r in range(R)] for b in range(k)]
    md = [max(d[b][r] for b in range(k)) for r in range(R)]
    values = {}
    for i, b in enumerate(st.x):
        values[names["place"][i][b]] = 1.0
    for b in range(k):
        for r in range(R):
            values[names["deficit"][b][r]] = d[b][r]
    for r in range(R):
        values[names["max"][r]] = md[r]
    return values


def validate_original(model, values):
    tol = 8e-7
    for var in model.getVars():
        val = values.get(var.VarName, 0.0)
        if not math.isfinite(val):
            return False
        if str(var.VType) != "C" and abs(val - round(val)) > tol:
            return False
        if val < var.LB - tol:
            return False
        if var.UB < 1e100 and val > var.UB + tol:
            return False
    for con in model.getConstrs():
        row = model.getRow(con)
        lhs = row.getConstant()
        for z in range(row.size()):
            lhs += row.getCoeff(z) * values.get(row.getVar(z).VarName, 0.0)
        sense = str(con.Sense)
        if sense in ("<", "<="):
            if lhs > con.RHS + tol:
                return False
        elif sense in (">", ">="):
            if lhs < con.RHS - tol:
                return False
        else:
            if abs(lhs - con.RHS) > tol:
                return False
    return True


def atomic_write_json(values, output_path):
    out = Path(output_path)
    clean = {k: float(v) for k, v in values.items()
             if isinstance(v, (int, float)) and math.isfinite(float(v)) and float(v) != 0.0}
    fd, tmp_name = tempfile.mkstemp(prefix=out.name + ".", suffix=".tmp", dir=str(out.parent))
    try:
        with os.fdopen(fd, "w") as f:
            json.dump(clean, f, separators=(",", ":"), allow_nan=False)
        os.chmod(tmp_name, 0o644)
        os.replace(tmp_name, out)
    finally:
        try:
            os.unlink(tmp_name)
        except FileNotFoundError:
            pass


def fallback_gurobi(model, deadline, output_path):
    remaining = deadline - time.monotonic()
    if remaining <= 0.2:
        return 1
    model.Params.Threads = 2
    model.Params.Seed = 0
    model.Params.OutputFlag = 0
    model.Params.TimeLimit = max(0.1, remaining - min(1.5, remaining * 0.1))
    model.optimize()
    if model.SolCount == 0:
        return 1
    sol = {v.VarName: v.X for v in model.getVars()
           if math.isfinite(v.X) and abs(v.X) > 0.0}
    atomic_write_json(sol, output_path)
    return 0


# ---------------------------------------------------------------------------
# Main orchestration


def main(model_path, output_path):
    deadline = float(os.environ.get("MEB_CASE_DEADLINE", time.monotonic() + 300.0))
    now = time.monotonic()
    reserve = min(4.0, max(1.0, 0.015 * max(0.0, deadline - now)))
    work_end = deadline - reserve

    with gp.Env(empty=True) as env:
        env.setParam("OutputFlag", 0)
        env.setParam("ThreadLimit", 2)
        env.start()
        with gp.read(model_path, env=env) as model:
            try:
                inv = parse_model(model)
            except Exception:
                return fallback_gurobi(model, deadline, output_path)
            n, k, R = inv[0], inv[1], inv[2]
            base = os.path.join(os.getcwd(), f".balanced_{os.getpid()}")
            data_path = base + ".dat"
            executor = None
            try:
                write_data(inv, data_path)
                if work_end - time.monotonic() < 8.0:
                    return fallback_gurobi(model, deadline, output_path)
                if work_end - time.monotonic() < 145.0:
                    executor = ThreadPoolExecutor(max_workers=2)
                    budget = min(30.0, max(2.0, (work_end - time.monotonic()) * 0.30))
                    quick_sol = base + ".quick"
                    qp = start_proc(["/build/search", data_path, f"{budget:.3f}",
                                     quick_sol, "5", "2"])
                    wait_proc(qp, budget + 10.0)
                    try:
                        st = State(inv, read_solution_file(quick_sol, n))
                    except Exception:
                        return fallback_gurobi(model, deadline, output_path)
                    if not st.feasible():
                        return fallback_gurobi(model, deadline, output_path)
                    rng = random.Random(2026)
                    block = 0
                    while work_end - time.monotonic() > 0.25:
                        use_executor = executor if (block % 2 == 1) else None
                        ns = run_lns_block(inv, st.x, env,
                                           min(15.0, work_end - time.monotonic()),
                                           (0, 0, 1, 2)[block % 4], rng, use_executor)
                        if ns.obj < st.obj - 1e-9:
                            st = ns
                        block += 1
                    values = build_values(inv, st)
                    if not supply_feasible(inv, st.x) or not validate_original(model, values):
                        return fallback_gurobi(model, deadline, output_path)
                    atomic_write_json(values, output_path)
                    return 0

                rng = random.Random(2026)
                executor = None
                starts = []
                supported = surrogate_supported(inv)

                if supported:
                    # Fast attachment seeds (original and lightly perturbed data).
                    d1 = base + ".d1"
                    write_perturbed_data(inv, d1, 0.001, 3)
                    a0 = base + ".a0"
                    ap = base + ".ap"
                    pa = start_proc(["/build/attach_search", data_path, "2", a0, "101"])
                    pb = start_proc(["/build/attach_search", d1, "2", ap, "102"])
                    wait_proc(pa, 12.0)
                    wait_proc(pb, 12.0)

                    try:
                        init_labels = read_attach_labels(a0, n)
                    except Exception:
                        init_labels = [5] * n
                    rem = work_end - time.monotonic()
                    milp_time = min(5.0, max(0.5, rem * 0.03))
                    milp_labels = solve_surrogate_mip(inv, init_labels, env, milp_time)
                    amilp = base + ".amilp"
                    write_attach_labels(amilp, milp_labels)

                    s0 = base + ".s0"
                    s1 = base + ".s1"
                    s2 = base + ".s2"
                    p1 = start_proc(["/build/pool_opt", data_path, "12", a0, s0, "201"])
                    p2 = start_proc(["/build/pool_opt", data_path, "12", amilp, s1, "202"])
                    wait_proc(p1, 24.0)
                    wait_proc(p2, 24.0)
                    # Run the alternate attachment's pool optimization without CPU contention.
                    p1 = start_proc(["/build/pool_opt", data_path, "8", ap, s2, "203"])
                    wait_proc(p1, 18.0)

                    gnames = [base + f".g{z}" for z in range(1, 5)]
                    seeds = ["5", "12345", "20006", "54321"]
                    q1 = start_proc(["/build/search", data_path, "18", gnames[0], seeds[0], "2"])
                    q2 = start_proc(["/build/search", data_path, "18", gnames[1], seeds[1], "2"])
                    wait_proc(q1, 30.0)
                    wait_proc(q2, 30.0)
                    q3 = start_proc(["/build/search", data_path, "14", gnames[2], seeds[2], "2"])
                    q4 = start_proc(["/build/search", data_path, "14", gnames[3], seeds[3], "2"])
                    wait_proc(q3, 26.0)
                    wait_proc(q4, 26.0)

                    for path in (s0, s1, s2) + tuple(gnames):
                        try:
                            st = State(inv, read_solution_file(path, n))
                            if st.feasible():
                                starts.append(st)
                        except Exception:
                            pass
                else:
                    gnames = [base + f".g{i}" for i in range(4)]
                    seeds = ["5", "12345", "20006", "54321"]
                    for z in range(0, 4, 2):
                        q1 = start_proc(["/build/search", data_path, "20", gnames[z], seeds[z], "2"])
                        q2 = start_proc(["/build/search", data_path, "20", gnames[z + 1], seeds[z + 1], "2"])
                        wait_proc(q1, 32.0)
                        wait_proc(q2, 32.0)
                    for path in gnames:
                        try:
                            st = State(inv, read_solution_file(path, n))
                            if st.feasible():
                                starts.append(st)
                        except Exception:
                            pass

                if not starts:
                    return fallback_gurobi(model, deadline, output_path)

                # Phase 2: quick screen of every basin, then deeper screening of the best.
                qcands = []
                quick = min(6.0, max(1.0, (work_end - time.monotonic()) * 0.15 / len(starts)))
                for st in starts:
                    if work_end - time.monotonic() < 12.0:
                        break
                    ns = run_lns_block(inv, st.x, env, quick, 0, rng, executor)
                    qcands.append(ns)
                if not qcands:
                    qcands = starts[:]
                qcands.sort(key=lambda s: s.obj)
                top = qcands[:min(4, len(qcands))]
                remain = work_end - time.monotonic()
                screen2 = min(11.0, max(1.0, max(0.0, remain - 25.0) * 0.55 / len(top)))
                cands = []
                for st in top:
                    if work_end - time.monotonic() < 8.0:
                        break
                    ns = run_lns_block(inv, st.x, env, screen2, 0, rng, executor)
                    cands.append(ns)
                gbest = min(cands or top, key=lambda s: s.obj)
                executor = ThreadPoolExecutor(max_workers=2)
                best_path = base + ".best"
                save_solution_file(best_path, gbest)

                # Phase 3: continuous deep LNS with varied exact neighborhood sizes.
                block = 0
                kinds = (0, 0, 1, 2, 3)
                while work_end - time.monotonic() > 0.25:
                    rem = work_end - time.monotonic()
                    dur = min(18.0, rem)
                    use_executor = executor if (block % 2 == 1) else None
                    ns = run_lns_block(inv, gbest.x, env, dur,
                                       kinds[block % len(kinds)], rng, use_executor)
                    if ns.obj < gbest.obj - 1e-9:
                        gbest = ns
                        save_solution_file(best_path, gbest)
                    block += 1

                # Complete validation against the untouched original model.
                if not supply_feasible(inv, gbest.x):
                    return fallback_gurobi(model, deadline, output_path)
                values = build_values(inv, gbest)
                if not validate_original(model, values):
                    return fallback_gurobi(model, deadline, output_path)
                atomic_write_json(values, output_path)
                return 0
            except Exception:
                if executor is not None:
                    try:
                        executor.shutdown(wait=True)
                    except Exception:
                        pass
                    executor = None
                try:
                    return fallback_gurobi(model, deadline, output_path)
                except Exception:
                    return 1
            finally:
                if executor is not None:
                    executor.shutdown(wait=True)
                for path in glob.glob(base + "*"):
                    try:
                        os.unlink(path)
                    except FileNotFoundError:
                        pass


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1], sys.argv[2]))
