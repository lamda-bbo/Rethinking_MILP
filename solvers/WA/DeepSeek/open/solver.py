#!/usr/local/optdev/python/bin/python3
"""Compact MILP solver for robust workload apportionment instances."""

from __future__ import annotations

import gc
import json
import math
import multiprocessing as mp
import os
import re
import shutil
import sys
import tempfile
import time
from collections import defaultdict
from pathlib import Path

import highspy
import numpy as np
import scipy.sparse as sp


INF = highspy.kHighsInf
DEBUG = os.environ.get("MEB_DEBUG") == "1"


def debug_log(*parts):
    if DEBUG:
        print("[solver]", *parts, file=sys.stderr, flush=True)


def parse_mps(path: str):
    """Parse a free-format MPS file into sparse, family-oriented structures."""
    section = None
    row_type = {}
    row_order = []
    rhs = {}
    rhs_vector = None
    bounds_raw = defaultdict(list)
    objective = {}
    col_order = []
    col_set = set()
    wanted_rows = defaultdict(list)
    obj_sense = 1.0
    obj_name = "COST"
    saw_ranges = False

    with open(path, "r", buffering=1024 * 1024) as handle:
        for line in handle:
            if not line.strip() or line[0] == "*":
                continue
            if not line[0].isspace():
                tok = line.split()
                key = tok[0].upper()
                if key in {
                    "NAME", "ROWS", "COLUMNS", "RHS", "BOUNDS", "RANGES",
                    "ENDATA", "OBJSENSE", "OBJNAME",
                }:
                    section = key
                    if key == "OBJSENSE" and len(tok) > 1:
                        obj_sense = -1.0 if tok[1].upper().startswith("MAX") else 1.0
                    if key == "OBJNAME" and len(tok) > 1:
                        obj_name = tok[1]
                    continue
                if section == "OBJSENSE":
                    obj_sense = -1.0 if tok[0].upper().startswith("MAX") else 1.0
                    continue
            tok = line.split()
            if section == "ROWS":
                if len(tok) < 2:
                    continue
                rtype, rname = tok[0].upper(), tok[1]
                row_type[rname] = rtype
                row_order.append(rname)
                if rtype == "N":
                    obj_name = rname
            elif section == "COLUMNS":
                if len(tok) >= 3 and tok[1].strip("'\"") == "MARKER":
                    continue
                if len(tok) < 3:
                    continue
                col = tok[0]
                if col not in col_set:
                    col_set.add(col)
                    col_order.append(col)
                for pos in range(1, len(tok), 2):
                    if pos + 1 >= len(tok):
                        break
                    row = tok[pos]
                    val = float(tok[pos + 1])
                    if row == obj_name or row_type.get(row) == "N":
                        objective[col] = objective.get(col, 0.0) + val
                    elif row.startswith(("worker_used_ct_", "worker_capacity_ct_", "workload_ct_")):
                        wanted_rows[row].append((col, val))
                    else:
                        wanted_rows["__OTHER__" + row].append((col, val))
            elif section == "RHS":
                if len(tok) < 3:
                    continue
                if rhs_vector is None:
                    rhs_vector = tok[0]
                elif tok[0] != rhs_vector:
                    continue
                for pos in range(1, len(tok), 2):
                    if pos + 1 < len(tok):
                        rhs[tok[pos]] = float(tok[pos + 1])
            elif section == "BOUNDS":
                if len(tok) >= 3:
                    btype = tok[0].upper()
                    val = float(tok[3]) if len(tok) > 3 else 0.0
                    bounds_raw[tok[2]].append((btype, val))
            elif section == "RANGES":
                saw_ranges = True

    return {
        "row_type": row_type,
        "row_order": row_order,
        "rhs": rhs,
        "bounds_raw": bounds_raw,
        "objective": objective,
        "col_order": col_order,
        "wanted_rows": wanted_rows,
        "obj_sense": obj_sense,
        "saw_ranges": saw_ranges,
    }


def effective_bounds(btype_list):
    lo, hi = 0.0, math.inf
    integer = False
    binary = False
    for btype, val in btype_list:
        if btype == "BV":
            lo, hi, integer, binary = 0.0, 1.0, True, True
        elif btype == "LO":
            lo = val
        elif btype == "UP":
            hi = min(hi, val)
        elif btype == "FX":
            lo = hi = val
        elif btype == "FR":
            lo, hi = -math.inf, math.inf
        elif btype == "MI":
            lo = -math.inf
        elif btype == "PL":
            hi = math.inf
        elif btype == "LI":
            lo, integer = val, True
        elif btype == "UI":
            hi, integer = val, True
    return lo, hi, integer, binary


def id_pair(name: str, prefix: str):
    if not name.startswith(prefix):
        return None
    nums = re.findall(r"\d+", name[len(prefix):])
    if len(nums) != 2:
        return None
    return int(nums[0]), int(nums[1])


def id_one(name: str, prefix: str):
    if not name.startswith(prefix):
        return None
    tail = name[len(prefix):]
    if not tail.isdigit():
        return None
    return int(tail)


def build_compact(parsed, dominance=True):
    """Return a validated compact representation, or None if off-family."""
    row_type = parsed["row_type"]
    rhs = parsed["rhs"]
    bounds_raw = parsed["bounds_raw"]
    objective = parsed["objective"]
    col_order = parsed["col_order"]
    wanted = parsed["wanted_rows"]

    if parsed["saw_ranges"]:
        return None

    # Every row must be the objective, a worker link, a capacity row, or a failure row.
    link_rows = {}
    cap_rows = {}
    fail_rows = defaultdict(dict)
    obj_rows = []
    for rname in parsed["row_order"]:
        rtype = row_type[rname]
        if rtype == "N":
            obj_rows.append(rname)
        elif rname.startswith("worker_used_ct_"):
            nums = re.findall(r"\d+", rname[len("worker_used_ct_"):])
            if len(nums) != 2 or rtype != "G":
                return None
            link_rows[(int(nums[0]), int(nums[1]))] = rname
        elif rname.startswith("worker_capacity_ct_"):
            w = id_one(rname, "worker_capacity_ct_")
            if w is None or rtype != "L":
                return None
            cap_rows[w] = rname
        elif rname.startswith("workload_ct_"):
            nums = re.findall(r"\d+", rname)
            if len(nums) != 2 or rtype != "G":
                return None
            l, f = int(nums[0]), int(nums[1])
            fail_rows[l][f] = rname
        else:
            return None
    if len(obj_rows) != 1 or any(k.startswith("__OTHER__") for k in wanted):
        return None

    y_bounds = {}
    x_bounds = {}
    other_vars = []
    for col in col_order:
        lo, hi, integer, binary = effective_bounds(bounds_raw.get(col, []))
        if col.startswith("worker_used_"):
            w = id_one(col, "worker_used_")
            if w is None or not integer or abs(lo) > 1e-9 or abs(hi - 1.0) > 1e-9:
                return None
            y_bounds[w] = (lo, hi, objective.get(col, 0.0))
        elif col.startswith("reserved_capacity_"):
            pair = id_pair(col, "reserved_capacity_")
            if pair is None or integer:
                return None
            x_bounds[pair] = (col, lo, hi)
        else:
            other_vars.append(col)
    if other_vars or not y_bounds:
        return None
    if any(val < -1e-12 for val in objective.values()):
        return None
    if any(abs(objective.get(col, 0.0)) > 1e-12 for (l, w), (col, lo, hi) in x_bounds.items()):
        return None

    xvars = []
    for (l, w), (col, lo, hi) in sorted(x_bounds.items()):
        if abs(lo) > 1e-9 or not math.isfinite(hi):
            return None
        if hi > 1e-12:
            xvars.append((col, l, w, lo, hi))
    if not xvars:
        return None
    x_by_w = defaultdict(set)
    for (l, w), (col, lo, hi) in x_bounds.items():
        x_by_w[w].add(col)

    workers_all = sorted(y_bounds)
    L = max(l for _, l, w, lo, hi in xvars) + 1
    allowed_by_l = defaultdict(list)
    for col, l, w, lo, hi in xvars:
        if w not in y_bounds or l < 0:
            return None
        allowed_by_l[l].append((w, col, lo, hi))
    if set(allowed_by_l) != set(range(L)):
        return None

    # Demand from public failure constraints, then verify links and failure rows.
    demand = [None] * L
    for l in range(L):
        fail_map = fail_rows.get(l, {})
        if not fail_map:
            return None
        vals = [rhs.get(r, 0.0) for r in fail_map.values()]
        if max(vals) - min(vals) > 1e-8:
            return None
        demand[l] = vals[0]
        if demand[l] <= 0:
            return None
    # Validate every allowed link and recover the exact demand coefficient.
    for l in range(L):
        for w, col, lo, hi in allowed_by_l[l]:
            rname = link_rows.get((l, w))
            if rname is None:
                return None
            coefs = wanted.get(rname, [])
            yname = f"worker_used_{w}"
            if len(coefs) != 2:
                return None
            dct = {}
            for cname, val in coefs:
                if cname in dct:
                    dct[cname] += val
                else:
                    dct[cname] = val
            if set(dct) != {yname, col}:
                return None
            if abs(dct[col] + 1.0) > 1e-9 or dct[yname] <= 0 or abs(rhs.get(rname, 0.0)) > 1e-9:
                return None
            if abs(dct[yname] - demand[l]) > 1e-8:
                return None
    allowed_pairs = {(l, w) for l in range(L) for w, col, lo, hi in allowed_by_l[l]}
    for l in range(L):
        for w in workers_all:
            if (l, w) in allowed_pairs:
                continue
            rname = link_rows.get((l, w))
            if rname is None:
                continue
            if abs(rhs.get(rname, 0.0)) > 1e-9:
                return None
            yname = f"worker_used_{w}"
            xname = f"reserved_capacity_{l}_{w}"
            for cname, val in wanted.get(rname, []):
                if cname == yname:
                    if val < -1e-9:
                        return None
                elif cname == xname:
                    continue
                elif abs(val) > 1e-9:
                    return None
    # Validate capacity rows and recover capacities.
    cap_by_w = {}
    for w in workers_all:
        rname = cap_rows.get(w)
        if rname is None:
            return None
        cap = rhs.get(rname, 0.0)
        if cap <= 0:
            return None
        cap_by_w[w] = cap
        coefs = wanted.get(rname, [])
        seen = set()
        for cname, val in coefs:
            if not cname.startswith("reserved_capacity_"):
                return None
            pair = id_pair(cname, "reserved_capacity_")
            if pair is None or pair[1] != w or abs(val - 1.0) > 1e-9:
                return None
            seen.add(cname)
        expected = x_by_w[w]
        # Fixed-zero variables are harmless, but every declared capacity column must occur.
        if not expected.issubset(seen):
            return None

    # Validate failure rows against the allowed edges of each workload.
    for l in range(L):
        allowed_ws = {w for w, col, lo, hi in allowed_by_l[l]}
        allowed_cols_l = {col for w, col, lo, hi in allowed_by_l[l]}
        fail_map = fail_rows.get(l, {})
        if set(fail_map) != allowed_ws:
            return None
        for f, rname in fail_map.items():
            expected = {
                col for w, col, lo, hi in allowed_by_l[l] if w != f
            }
            coefs = wanted.get(rname, [])
            seen = set()
            for cname, val in coefs:
                if abs(val - 1.0) > 1e-9:
                    return None
                seen.add(cname)
            # Fixed-zero variables may also be listed in the original row.
            if not expected.issubset(seen) or not seen.issubset(allowed_cols_l):
                return None
            if abs(rhs.get(rname, 0.0) - demand[l]) > 1e-8:
                return None

    # Restrict the model to workers incident to at least one allowed edge.
    connected = sorted({w for _, l, w, lo, hi in xvars})
    wmap = {w: i for i, w in enumerate(connected)}
    W = len(connected)
    E = len(xvars)
    n = W + E + L
    cost = np.zeros(n)
    lb = np.zeros(n)
    ub = np.full(n, np.inf)
    for wi, w in enumerate(connected):
        ub[wi] = 1.0
        cost[wi] = y_bounds[w][2] * parsed["obj_sense"]
    x_ub_orig = []
    for ei, (col, l, w, lo, hi) in enumerate(xvars):
        cap = cap_by_w[w]
        upper = min(hi, cap, demand[l])
        if upper <= 0:
            return None
        ub[W + ei] = upper
        x_ub_orig.append(hi)
    for l in range(L):
        max_u = max(min(hi, cap_by_w[w], demand[l]) for w, col, lo, hi in allowed_by_l[l])
        ub[W + E + l] = max_u

    row_lo = []
    row_hi = []
    rr = []
    cc = []
    vv = []

    def addrow(lo, hi, coefs):
        ridx = len(row_lo)
        row_lo.append(lo)
        row_hi.append(hi)
        for cidx, val in coefs:
            rr.append(ridx)
            cc.append(cidx)
            vv.append(val)

    byw = defaultdict(list)
    byl = defaultdict(list)
    for ei, (col, l, w, lo, hi) in enumerate(xvars):
        byw[w].append(ei)
        byl[l].append(ei)

    # Disaggregated worker capacity: sum_l x_lw - C_w y_w <= 0.
    for w in connected:
        wi = wmap[w]
        cap = cap_by_w[w]
        addrow(-INF, 0.0, [(W + ei, 1.0) for ei in byw[w]] + [(wi, -cap)])

    # Assignment upper-link constraints.
    for ei, (col, l, w, lo, hi) in enumerate(xvars):
        addrow(-INF, 0.0, [(W + ei, 1.0), (wmap[w], -demand[l])])

    # Robust-failure rows via a per-workload maximum assignment variable.
    for ei, (col, l, w, lo, hi) in enumerate(xvars):
        addrow(-INF, 0.0, [(W + ei, 1.0), (W + E + l, -1.0)])
    for l in range(L):
        addrow(
            demand[l],
            INF,
            [(W + ei, 1.0) for ei in byl[l]] + [(W + E + l, -1.0)],
        )

    # Exact canonical dominance inequalities y_u <= y_v. They preserve an optimum.
    dominance_pairs = []
    dominance_safe = all(
        abs(hi - cap_by_w[w]) <= 1e-9 for col, l, w, lo, hi in xvars
    )
    if dominance and dominance_safe:
        masks = [0] * W
        for ei, (col, l, w, lo, hi) in enumerate(xvars):
            masks[wmap[w]] |= 1 << l
        for i in range(W):
            wi = connected[i]
            ci = cost[i]
            for j in range(W):
                if i == j:
                    continue
                wj = connected[j]
                if cost[j] > ci + 1e-9:
                    continue
                if ((masks[j] & masks[i]) == masks[i]
                        and cap_by_w[wj] >= cap_by_w[wi] - 1e-9
                        and (masks[j] != masks[i]
                             or cap_by_w[wj] > cap_by_w[wi] + 1e-9
                             or cost[j] < ci - 1e-9
                             or j < i)):
                    dominance_pairs.append((i, j))
                    addrow(-INF, 0.0, [(i, 1.0), (j, -1.0)])

    A = sp.csc_matrix(
        (np.asarray(vv, dtype=np.float64),
         (np.asarray(rr, dtype=np.int32), np.asarray(cc, dtype=np.int32))),
        shape=(len(row_lo), n),
    )
    return {
        "xvars": xvars,
        "workers": connected,
        "wmap": wmap,
        "y_bounds": y_bounds,
        "demand": demand,
        "caps": cap_by_w,
        "W": W,
        "E": E,
        "L": L,
        "n": n,
        "cost": cost,
        "lb": lb,
        "ub": ub,
        "row_lo": np.asarray(row_lo, dtype=np.float64),
        "row_hi": np.asarray(row_hi, dtype=np.float64),
        "A": A,
        "allowed_by_l": allowed_by_l,
        "x_ub_orig": x_ub_orig,
        "dominance_pairs": dominance_pairs,
        "degrees": np.asarray([len(byw[w]) for w in connected], dtype=np.int32),
    }


def make_highs_model(compact, integral=True):
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("log_to_console", False)
    h.setOptionValue("threads", 1)
    lp = highspy.HighsLp()
    lp.num_col_ = compact["n"]
    lp.num_row_ = len(compact["row_lo"])
    lp.col_cost_ = compact["cost"]
    lp.col_lower_ = compact["lb"]
    lp.col_upper_ = compact["ub"]
    lp.row_lower_ = compact["row_lo"]
    lp.row_upper_ = compact["row_hi"]
    lp.a_matrix_.format_ = highspy.MatrixFormat.kColwise
    lp.a_matrix_.start_ = compact["A"].indptr.astype(np.int32)
    lp.a_matrix_.index_ = compact["A"].indices.astype(np.int32)
    lp.a_matrix_.value_ = compact["A"].data.astype(np.float64)
    itype = highspy.HighsVarType.kInteger if integral else highspy.HighsVarType.kContinuous
    lp.integrality_ = [
        itype if i < compact["W"] else highspy.HighsVarType.kContinuous
        for i in range(compact["n"])
    ]
    h.passModel(lp)
    return h


def validate_compact_solution(compact, y, x, tol=2e-6):
    if not (len(y) == compact["W"] and len(x) == compact["E"]):
        return False
    if not np.all(np.isfinite(y)) or not np.all(np.isfinite(x)):
        return False
    if np.any(y < -tol) or np.any(y > 1.0 + tol):
        return False
    if np.any(np.abs(y - np.rint(y)) > tol):
        return False
    if np.any(x < -tol):
        return False
    uses = np.zeros(compact["W"])
    by_l = [[] for _ in range(compact["L"])]
    for ei, (col, l, w, lo, hi) in enumerate(compact["xvars"]):
        wi = compact["wmap"][w]
        val = x[ei]
        if val < -tol or val > min(hi, compact["caps"][w], compact["demand"][l]) + tol:
            return False
        if val > compact["demand"][l] * y[wi] + tol:
            return False
        uses[wi] += val
        by_l[l].append(val)
    for wi, w in enumerate(compact["workers"]):
        if uses[wi] > compact["caps"][w] * y[wi] + tol:
            return False
    for l, vals in enumerate(by_l):
        if not vals:
            return False
        total = sum(vals)
        if total - max(vals) < compact["demand"][l] - tol:
            return False
    return True


def compact_solution_dict(compact, y, x):
    out = {}
    for wi, w in enumerate(compact["workers"]):
        val = float(y[wi])
        if val != 0.0:
            out[f"worker_used_{w}"] = val
    for ei, (col, l, w, lo, hi) in enumerate(compact["xvars"]):
        val = float(x[ei])
        if val != 0.0:
            out[col] = val
    return out


def solution_score(compact, y):
    return float(np.dot(compact["cost"][:compact["W"]], y))


def encode_y_hex(y):
    bits = (np.asarray(y) > 0.5).astype(np.uint8)
    return np.packbits(bits).tobytes().hex()


def decode_y_hex(text, width):
    try:
        raw = bytes.fromhex(str(text))
        bits = np.unpackbits(np.frombuffer(raw, dtype=np.uint8))[:width]
        if len(bits) != width:
            return None
        return bits.astype(np.float64)
    except Exception:
        return None


def collect_highs_alternatives(compact, h, best_y, best_score, limit=5):
    W = compact["W"]
    threshold = best_score + max(2.0, 0.01 * abs(best_score))
    seen = {encode_y_hex(best_y)}
    alternatives = []
    try:
        saved = h.getSavedMipSolutions()
    except Exception:
        return alternatives
    for record in reversed(saved):
        values = record.col_value
        if len(values) != compact["n"]:
            continue
        y = np.rint(np.clip(np.asarray(values[:W], dtype=np.float64), 0.0, 1.0))
        score = solution_score(compact, y)
        if score > threshold + 1e-7 or score < best_score - 1e-7:
            continue
        encoded = encode_y_hex(y)
        if encoded in seen:
            continue
        seen.add(encoded)
        alternatives.append(encoded)
        if len(alternatives) >= limit:
            break
    return alternatives


def polish_x(compact, y, time_limit=20.0):
    """Resolve the continuous allocation with y fixed to clean numerical residuals."""
    h = make_highs_model(compact, integral=False)
    W, E = compact["W"], compact["E"]
    y_fixed = np.rint(np.clip(y, 0.0, 1.0))
    h.changeColsBounds(
        W,
        np.arange(W, dtype=np.int32),
        y_fixed,
        y_fixed,
    )
    cost = np.zeros(compact["n"])
    h.changeColsCost(compact["n"], np.arange(compact["n"], dtype=np.int32), cost)
    h.setOptionValue("primal_feasibility_tolerance", 1e-9)
    h.setOptionValue("dual_feasibility_tolerance", 1e-9)
    h.setOptionValue("time_limit", max(0.2, float(time_limit)))
    h.run()
    if h.getInfo().primal_solution_status != highspy.SolutionStatus.kSolutionStatusFeasible:
        return None
    vals = np.asarray(h.getSolution().col_value, dtype=np.float64)
    if len(vals) != compact["n"]:
        return None
    return y_fixed, np.clip(vals[W:W + E], 0.0, None)


def extract_valid_solution(compact, vals, tol=5e-6):
    if vals is None or len(vals) != compact["n"]:
        return None
    vals = np.asarray(vals, dtype=np.float64)
    if not np.all(np.isfinite(vals)):
        return None
    W, E = compact["W"], compact["E"]
    y = np.rint(np.clip(vals[:W], 0.0, 1.0))
    x = np.clip(vals[W:W + E], 0.0, None)
    if not validate_compact_solution(compact, y, x, tol=tol):
        return None
    values = compact_solution_dict(compact, y, x)
    return values, y, x


def run_structured(compact, deadline, margin=7.0):
    if deadline - time.monotonic() < 2.0:
        return None
    h = make_highs_model(compact, integral=True)
    h.setOptionValue("mip_rel_gap", 0.0)
    h.setOptionValue("mip_abs_gap", 0.0)
    h.setOptionValue("mip_improving_solution_save", True)
    budget = max(0.5, deadline - time.monotonic() - margin)
    h.setOptionValue("time_limit", budget)
    h.run()

    sol = h.getSolution()
    if not sol.col_value or len(sol.col_value) != compact["n"]:
        return None
    vals = np.asarray(sol.col_value, dtype=np.float64)
    extracted = extract_valid_solution(compact, vals, tol=6e-6)
    if extracted is None:
        y = np.rint(np.clip(vals[:compact["W"]], 0.0, 1.0))
        polished = polish_x(compact, y, time_limit=3.0)
        if polished is None:
            return None
        pvals = np.zeros(compact["n"])
        pvals[:compact["W"]] = polished[0]
        pvals[compact["W"]:compact["W"] + compact["E"]] = polished[1]
        extracted = extract_valid_solution(compact, pvals, tol=2e-6)
        if extracted is None:
            return None
    values, y, x = extracted
    score = solution_score(compact, y)
    return {
        "solver": "highs",
        "score": score,
        "values": values,
        "alternatives": collect_highs_alternatives(compact, h, y, score),
    }


def collect_scip_alternatives(compact, model, ys, best_y, best_score, limit=5):
    threshold = best_score + max(2.0, 0.01 * abs(best_score))
    seen = {encode_y_hex(best_y)}
    alternatives = []
    try:
        sols = model.getSols()
    except Exception:
        return alternatives
    ranked = []
    for sol in sols:
        try:
            score = float(model.getSolObjVal(sol))
        except Exception:
            continue
        if best_score - 1e-7 <= score <= threshold + 1e-7:
            ranked.append((score, sol))
    ranked.sort(key=lambda item: item[0])
    for _, sol in ranked:
        try:
            y = np.fromiter(
                (1.0 if model.getSolVal(sol, var) > 0.5 else 0.0 for var in ys),
                dtype=np.float64,
                count=compact["W"],
            )
        except Exception:
            continue
        encoded = encode_y_hex(y)
        if encoded in seen:
            continue
        seen.add(encoded)
        alternatives.append(encoded)
        if len(alternatives) >= limit:
            break
    return alternatives


def run_scip_structured(compact, deadline, margin=7.0):
    remaining = deadline - time.monotonic()
    if remaining < 2.0:
        return None
    from pyscipopt import Model, quicksum

    W, E, L, n = compact["W"], compact["E"], compact["L"], compact["n"]
    workers = compact["workers"]
    xvars = compact["xvars"]
    demand = compact["demand"]
    caps = compact["caps"]
    ub = compact["ub"]
    cost = compact["cost"]

    model = Model("meb_compact")
    model.hideOutput()
    model.setIntParam("parallel/maxnthreads", 1)
    model.setIntParam("lp/threads", 1)
    model.setIntParam("randomization/randomseedshift", 0)

    ys = [model.addVar(vtype="B", obj=float(cost[i]), name=f"y{i}") for i in range(W)]
    xs = [model.addVar(lb=0.0, ub=float(ub[W + i]), obj=0.0, name=f"x{i}") for i in range(E)]
    ms = [model.addVar(lb=0.0, ub=float(ub[W + E + l]), obj=0.0, name=f"m{l}") for l in range(L)]

    byw = [[] for _ in range(W)]
    byl = [[] for _ in range(L)]
    for ei, (col, l, w, lo, hi) in enumerate(xvars):
        wi = compact["wmap"][w]
        byw[wi].append(ei)
        byl[l].append(ei)

    expressions = []
    for wi, w in enumerate(workers):
        expressions.append(
            quicksum(xs[ei] for ei in byw[wi]) - float(caps[w]) * ys[wi] <= 0.0
        )
    for ei, (col, l, w, lo, hi) in enumerate(xvars):
        wi = compact["wmap"][w]
        expressions.append(xs[ei] - float(demand[l]) * ys[wi] <= 0.0)
        expressions.append(xs[ei] - ms[l] <= 0.0)
    for l in range(L):
        expressions.append(
            quicksum(xs[ei] for ei in byl[l]) - ms[l] >= float(demand[l])
        )
    for i, j in compact.get("dominance_pairs", []):
        expressions.append(ys[i] - ys[j] <= 0.0)
    for expression in expressions:
        model.addCons(expression)
    del expressions

    model.setRealParam("limits/gap", 0.0)
    model.setRealParam("limits/absgap", 0.0)
    solve_time = max(0.5, deadline - time.monotonic() - margin)
    model.setRealParam("limits/time", solve_time)
    model.optimize()
    if model.getNSols() <= 0:
        return None
    sol = model.getBestSol()
    vals = np.zeros(n, dtype=np.float64)
    for i, var in enumerate(ys):
        vals[i] = model.getSolVal(sol, var)
    for i, var in enumerate(xs):
        vals[W + i] = model.getSolVal(sol, var)
    for l, var in enumerate(ms):
        vals[W + E + l] = model.getSolVal(sol, var)
    extracted = extract_valid_solution(compact, vals, tol=6e-6)
    if extracted is None:
        y = np.rint(np.clip(vals[:W], 0.0, 1.0))
        polished = polish_x(compact, y, time_limit=3.0)
        if polished is None:
            return None
        pvals = np.zeros(n)
        pvals[:W] = polished[0]
        pvals[W:W + E] = polished[1]
        extracted = extract_valid_solution(compact, pvals, tol=2e-6)
        if extracted is None:
            return None
    values, y, x = extracted
    score = solution_score(compact, y)
    return {
        "solver": "scip",
        "score": score,
        "values": values,
        "alternatives": collect_scip_alternatives(compact, model, ys, y, score),
    }


def values_to_vectors(compact, values):
    W, E = compact["W"], compact["E"]
    y = np.zeros(W, dtype=np.float64)
    for wi, w in enumerate(compact["workers"]):
        val = values.get(f"worker_used_{w}")
        if val is not None:
            y[wi] = float(val)
    x = np.fromiter(
        (float(values.get(col, 0.0)) for col, l, w, lo, hi in compact["xvars"]),
        dtype=np.float64,
        count=E,
    )
    return y, x


def _portfolio_worker(kind, compact, deadline, output_name):
    try:
        if kind == "highs":
            result = run_structured(compact, deadline)
        else:
            result = run_scip_structured(compact, deadline)
        if result is not None:
            write_json_atomic(Path(output_name), result)
    except BaseException:
        pass


def full_vector(compact, y, x):
    W, E, L, n = compact["W"], compact["E"], compact["L"], compact["n"]
    values = np.zeros(n, dtype=np.float64)
    values[:W] = y
    values[W:W + E] = x
    for ei, (col, l, w, lo, hi) in enumerate(compact["xvars"]):
        if x[ei] > values[W + E + l]:
            values[W + E + l] = x[ei]
    return values


def build_lns_mask(compact, y0, x0, other_ys, extra_active, extra_inactive, seed, active_mode):
    W = compact["W"]
    free = np.zeros(W, dtype=bool)
    sols = [np.asarray(y0, dtype=np.float64)] + [
        np.asarray(sol, dtype=np.float64) for sol in other_ys[:7]
    ]
    if len(sols) > 1:
        stack = np.vstack([sol > 0.5 for sol in sols])
        counts = stack.sum(axis=0)
        free |= (counts > 0) & (counts < len(sols))

    caps = np.asarray([compact["caps"][w] for w in compact["workers"]], dtype=np.float64)
    degs = np.asarray(compact["degrees"], dtype=np.float64)
    use = np.zeros(W, dtype=np.float64)
    for ei, (col, l, w, lo, hi) in enumerate(compact["xvars"]):
        use[compact["wmap"][w]] += x0[ei]
    active = np.where((y0 > 0.5) & ~free)[0]
    inactive = np.where((y0 < 0.5) & ~free)[0]
    rng = np.random.default_rng(int(seed) + 101)

    if active.size and extra_active > 0:
        count = min(extra_active, active.size)
        if active_mode == "cap":
            scores = caps[active]
            chosen = active[np.argsort(scores)[:count]]
        elif active_mode == "useabs":
            scores = use[active]
            chosen = active[np.argsort(scores)[:count]]
        elif active_mode == "capdeg":
            scores = caps[active] * degs[active]
            chosen = active[np.argsort(scores)[:count]]
        else:
            scale = max(1e-9, float(np.mean(use[active])))
            weights = np.exp(-2.0 * use[active] / scale) * (
                np.mean(caps[active]) / np.maximum(caps[active], 1e-9)
            )
            chosen = rng.choice(active, size=count, replace=False, p=weights / weights.sum())
        free[chosen] = True
    if inactive.size and extra_inactive > 0:
        count = min(extra_inactive, inactive.size)
        value = caps[inactive] * degs[inactive]
        if active_mode != "random":
            chosen = inactive[np.argsort(-value)[:count]]
        else:
            weights = value / value.sum() if value.sum() > 0 else np.ones(inactive.size) / inactive.size
            chosen = rng.choice(inactive, size=count, replace=False, p=weights)
        free[chosen] = True
    return free


def run_lns_highs(compact, y0, x0, free_mask, wall_deadline, seed):
    W = compact["W"]
    if wall_deadline - time.monotonic() < 0.7:
        return None
    score0 = solution_score(compact, y0)
    h = make_highs_model(compact, integral=True)
    h.setOptionValue("time_limit", max(0.2, wall_deadline - time.monotonic() - 0.35))
    h.setOptionValue("mip_rel_gap", 0.0)
    h.setOptionValue("mip_abs_gap", 0.0)
    h.setOptionValue("random_seed", int(seed))
    h.setOptionValue("mip_improving_solution_save", True)
    if score0 > 0:
        h.setOptionValue("objective_target", float(score0 - max(1e-4, min(0.5, abs(score0) * 1e-6))))

    lb = np.zeros(W, dtype=np.float64)
    ub = np.ones(W, dtype=np.float64)
    fixed = ~free_mask
    lb[fixed] = y0[fixed]
    ub[fixed] = y0[fixed]
    h.changeColsBounds(W, np.arange(W, dtype=np.int32), lb, ub)
    warm = full_vector(compact, y0, x0)
    h.setSolution(compact["n"], np.arange(compact["n"], dtype=np.int32), warm)
    h.run()
    sol = h.getSolution()
    if not sol.col_value or len(sol.col_value) != compact["n"]:
        return None
    extracted = extract_valid_solution(compact, sol.col_value, tol=6e-6)
    if extracted is None:
        return None
    values, y, x = extracted
    score = solution_score(compact, y)
    if score >= score0 - 1e-7:
        return None
    return {
        "solver": "lns",
        "score": score,
        "values": values,
        "alternatives": collect_highs_alternatives(compact, h, y, score, limit=3),
    }


def compute_lp_relaxation(compact, time_limit=5.0):
    h = make_highs_model(compact, integral=False)
    h.setOptionValue("time_limit", max(0.5, float(time_limit)))
    h.run()
    if h.getInfo().primal_solution_status != highspy.SolutionStatus.kSolutionStatusFeasible:
        return None
    values = np.asarray(h.getSolution().col_value, dtype=np.float64)
    if len(values) < compact["W"]:
        return None
    return values[:compact["W"]].copy()


def build_trade_lp_mask(compact, y0, ylp):
    W = compact["W"]
    caps = np.asarray([compact["caps"][w] for w in compact["workers"]], dtype=np.float64)
    max_cap = float(np.max(caps)) if W else 1.0
    degs = np.asarray(compact["degrees"], dtype=np.float64)
    active = y0 > 0.5
    inactive = ~active
    free = np.zeros(W, dtype=bool)
    free |= active & (degs <= 2.0) & (caps >= 0.80 * max_cap) & (ylp < 0.60)
    free |= inactive & (degs >= 2.0) & (caps >= 0.60 * max_cap) & (ylp > 1e-5)
    zero_cand = np.where(inactive & (degs >= 2.0) & (caps >= 0.60 * max_cap) & (ylp <= 1e-5))[0]
    if zero_cand.size:
        order = zero_cand[np.argsort(-(caps[zero_cand] * degs[zero_cand]))[:20]]
        free[order] = True
    return free


def run_scip_lns(compact, y0, free_mask, wall_deadline):
    if wall_deadline - time.monotonic() < 1.0:
        return None
    from pyscipopt import Model, quicksum, SCIP_PARAMSETTING

    W, E, L, n = compact["W"], compact["E"], compact["L"], compact["n"]
    workers = compact["workers"]
    xvars = compact["xvars"]
    demand = compact["demand"]
    caps = compact["caps"]
    ub = compact["ub"]
    cost = compact["cost"]

    model = Model("meb_lns")
    model.hideOutput()
    model.setIntParam("parallel/maxnthreads", 1)
    model.setIntParam("lp/threads", 1)
    model.setIntParam("randomization/randomseedshift", 0)
    model.setSeparating(SCIP_PARAMSETTING.OFF)

    ys = []
    for i in range(W):
        if free_mask[i]:
            ys.append(model.addVar(vtype="B", obj=float(cost[i]), name=f"y{i}"))
        else:
            value = float(np.rint(y0[i]))
            ys.append(model.addVar(vtype="B", lb=value, ub=value, obj=float(cost[i]), name=f"y{i}"))
    xs = [model.addVar(lb=0.0, ub=float(ub[W + i]), obj=0.0, name=f"x{i}") for i in range(E)]
    ms = [model.addVar(lb=0.0, ub=float(ub[W + E + l]), obj=0.0, name=f"m{l}") for l in range(L)]

    byw = [[] for _ in range(W)]
    byl = [[] for _ in range(L)]
    for ei, (col, l, w, lo, hi) in enumerate(xvars):
        wi = compact["wmap"][w]
        byw[wi].append(ei)
        byl[l].append(ei)
    expressions = []
    for wi, w in enumerate(workers):
        expressions.append(quicksum(xs[ei] for ei in byw[wi]) - float(caps[w]) * ys[wi] <= 0.0)
    for ei, (col, l, w, lo, hi) in enumerate(xvars):
        wi = compact["wmap"][w]
        expressions.append(xs[ei] - float(demand[l]) * ys[wi] <= 0.0)
        expressions.append(xs[ei] - ms[l] <= 0.0)
    for l in range(L):
        expressions.append(quicksum(xs[ei] for ei in byl[l]) - ms[l] >= float(demand[l]))
    for i, j in compact.get("dominance_pairs", []):
        expressions.append(ys[i] - ys[j] <= 0.0)
    for expression in expressions:
        model.addCons(expression)
    del expressions

    score0 = solution_score(compact, y0)
    if all(abs(cost[i] - 1.0) <= 1e-9 for i in range(W)):
        delta = 0.5
    else:
        delta = max(1e-5, min(0.5, abs(score0) * 1e-6))
    model.setObjlimit(float(score0 - delta))
    model.setIntParam("limits/solutions", 1)
    model.setRealParam("limits/gap", 0.0)
    model.setRealParam("limits/absgap", 0.0)
    model.setRealParam("limits/time", max(0.4, wall_deadline - time.monotonic() - 0.35))
    model.optimize()
    if model.getNSols() <= 0:
        return None
    sol = model.getBestSol()
    vals = np.zeros(n, dtype=np.float64)
    for i, var in enumerate(ys):
        vals[i] = model.getSolVal(sol, var)
    for i, var in enumerate(xs):
        vals[W + i] = model.getSolVal(sol, var)
    for l, var in enumerate(ms):
        vals[W + E + l] = model.getSolVal(sol, var)
    extracted = extract_valid_solution(compact, vals, tol=6e-6)
    if extracted is None:
        return None
    values, y, x = extracted
    score = solution_score(compact, y)
    if score >= score0 - 1e-7:
        return None
    return {"solver": "scip_lns", "score": score, "values": values, "alternatives": []}


def _lns_worker(kind, compact, y0, x0, free_mask, wall_deadline, seed, output_name):
    try:
        if kind == "scip":
            result = run_scip_lns(compact, y0, free_mask, wall_deadline)
        else:
            result = run_lns_highs(compact, y0, x0, free_mask, wall_deadline, seed)
        if result is not None:
            write_json_atomic(Path(output_name), result)
    except BaseException:
        pass


def refine_solutions(compact, candidates, deadline, tmpdir: Path):
    if not candidates:
        return None
    candidates.sort(key=lambda item: (item[0], item[1]))
    best_score, _, best_values, best_y, best_x, _ = candidates[0]
    pool_entries = [(best_score, best_y)]
    for item in candidates:
        pool_entries.append((item[0], item[3]))
        for encoded in item[5]:
            alt_y = decode_y_hex(encoded, compact["W"])
            if alt_y is not None:
                pool_entries.append((solution_score(compact, alt_y), alt_y))
    dedup = {}
    for score, y in pool_entries:
        key = encode_y_hex(y)
        if key not in dedup or score < dedup[key][0]:
            dedup[key] = (score, y)
    pool_entries = sorted(dedup.values(), key=lambda item: item[0])[:10]
    solution_pool = [y for _, y in pool_entries]
    refine_end = deadline - 6.0
    total = refine_end - time.monotonic()
    if total < 3.0:
        return best_values
    ylp = None
    if total >= 10.0:
        ylp = compute_lp_relaxation(compact, time_limit=min(4.0, max(1.0, total * 0.12)))
    waves = 2 if total >= 40.0 else 1
    schedule = [
        (("scip", 0, 0, 0, "trade"), ("highs", 80, 80, 1, "useabs")),
        (("highs", 80, 80, 2, "capdeg"), ("highs", 160, 160, 3, "random")),
        (("highs", 150, 150, 4, "cap"), ("highs", 240, 200, 5, "useabs")),
    ]
    ctx = mp.get_context("fork")
    for wave_idx in range(waves):
        remaining = refine_end - time.monotonic()
        if remaining < 2.5:
            break
        if wave_idx == 0 and waves > 1:
            wave_budget = min(32.0, max(8.0, remaining * 0.57))
        else:
            wave_budget = max(2.0, remaining - 0.8)
        wall_deadline = min(refine_end, time.monotonic() + wave_budget)
        specs = schedule[min(wave_idx, len(schedule) - 1)]
        debug_log("refine wave", wave_idx, "budget", round(wall_deadline - time.monotonic(), 2),
                  "best", best_score, "pool", len(solution_pool))
        processes = []
        paths = []
        for slot, (kind, na, ni, seed, active_mode) in enumerate(specs):
            other_ys = solution_pool[1:3] if slot == 0 else solution_pool[1:8]
            if kind == "scip":
                if ylp is not None:
                    mask = build_trade_lp_mask(compact, best_y, ylp)
                else:
                    kind = "highs"
                    mask = build_lns_mask(compact, best_y, best_x, other_ys, 40, 40, seed + 10 * wave_idx, "cap")
            else:
                mask = build_lns_mask(
                    compact, best_y, best_x, other_ys, na, ni,
                    seed + 10 * wave_idx, active_mode,
                )
            debug_log("refine slot", wave_idx, slot, kind, "free", int(mask.sum()))
            out_path = tmpdir / f"lns_{wave_idx}_{slot}.json"
            paths.append(out_path)
            proc = ctx.Process(
                target=_lns_worker,
                args=(kind, compact, best_y.copy(), best_x.copy(), mask,
                      wall_deadline, seed + 10 * wave_idx, str(out_path)),
            )
            proc.start()
            processes.append(proc)
        while time.monotonic() < wall_deadline and any(p.is_alive() for p in processes):
            time.sleep(0.05)
        for proc in processes:
            if proc.is_alive():
                proc.terminate()
        for proc in processes:
            proc.join(timeout=0.4)
            if proc.is_alive():
                proc.kill()
                proc.join(timeout=0.4)
        improved = False
        for out_path in paths:
            if not out_path.is_file():
                continue
            try:
                payload = json.loads(out_path.read_text())
                values = payload.get("values", {})
                y, x = values_to_vectors(compact, values)
                if not validate_compact_solution(compact, y, x, tol=8e-6):
                    continue
                score = solution_score(compact, y)
                if score < best_score - 1e-7:
                    debug_log("refine improved", best_score, "->", score, "wave", wave_idx)
                    best_score = score
                    best_values = values
                    best_y, best_x = y, x
                    pool_entries.insert(0, (best_score, best_y))
                    for encoded in payload.get("alternatives", []):
                        alt_y = decode_y_hex(encoded, compact["W"])
                        if alt_y is not None:
                            pool_entries.append((solution_score(compact, alt_y), alt_y))
                    dedup = {}
                    for pscore, py in [(best_score, best_y)] + pool_entries:
                        key = encode_y_hex(py)
                        if key not in dedup or pscore < dedup[key][0]:
                            dedup[key] = (pscore, py)
                    pool_entries = sorted(dedup.values(), key=lambda item: item[0])[:10]
                    solution_pool = [py for _, py in pool_entries]
                    improved = True
            except Exception:
                continue
        if improved and time.monotonic() >= refine_end - 2.0:
            break
    return best_values


def simple_all_workers_fallback(compact, deadline):
    remaining = deadline - time.monotonic()
    if remaining < 1.0:
        return None
    y = np.ones(compact["W"], dtype=np.float64)
    polished = polish_x(compact, y, time_limit=max(0.3, min(6.0, remaining - 0.7)))
    if polished is None:
        return None
    pvals = np.zeros(compact["n"])
    pvals[:compact["W"]] = polished[0]
    pvals[compact["W"]:compact["W"] + compact["E"]] = polished[1]
    extracted = extract_valid_solution(compact, pvals, tol=1e-6)
    return extracted[0] if extracted is not None else None


def solve_portfolio(compact, deadline, output_path: Path):
    output_path.parent.mkdir(parents=True, exist_ok=True)
    tmpdir = Path(tempfile.mkdtemp(prefix=".meb_solver_", dir=str(output_path.parent)))
    try:
        now = time.monotonic()
        remaining_total = deadline - now
        if remaining_total >= 90.0:
            refine_reserve = min(62.0, max(28.0, 0.21 * remaining_total))
        else:
            refine_reserve = max(3.0, min(8.0, 0.2 * remaining_total))
        worker_deadline = deadline - refine_reserve + 6.5
        ctx = mp.get_context("fork")
        processes = []
        candidate_paths = []
        for kind in ("highs", "scip"):
            cand_path = tmpdir / f"{kind}.json"
            candidate_paths.append((kind, cand_path))
            proc = ctx.Process(
                target=_portfolio_worker,
                args=(kind, compact, worker_deadline, str(cand_path)),
            )
            proc.daemon = False
            proc.start()
            processes.append(proc)

        wait_until = min(deadline - 1.5, worker_deadline - 5.2)
        while time.monotonic() < wait_until and any(p.is_alive() for p in processes):
            time.sleep(0.1)
        for proc in processes:
            if proc.is_alive():
                proc.terminate()
        for proc in processes:
            proc.join(timeout=0.5)
            if proc.is_alive():
                proc.kill()
                proc.join(timeout=0.5)

        candidates = []
        for order, (kind, cand_path) in enumerate(candidate_paths):
            if not cand_path.is_file():
                continue
            try:
                payload = json.loads(cand_path.read_text())
                values = payload.get("values")
                if not isinstance(values, dict):
                    continue
                y, x = values_to_vectors(compact, values)
                if not validate_compact_solution(compact, y, x, tol=8e-6):
                    continue
                score = solution_score(compact, y)
                alts = []
                for encoded in payload.get("alternatives", []):
                    alt_y = decode_y_hex(encoded, compact["W"])
                    if alt_y is not None:
                        alts.append(encoded)
                candidates.append((score, order, values, y, x, alts))
            except Exception:
                continue
        if not candidates:
            return simple_all_workers_fallback(compact, deadline)
        candidates.sort(key=lambda item: (item[0], item[1]))
        best_score, _, best_values, best_y, best_x, _ = candidates[0]
        debug_log(
            "main candidates", [(c[0], c[1], len(c[5])) for c in candidates],
            "best", best_score,
        )

        # Clean the warm start before local refinement.
        if deadline - time.monotonic() > 4.0:
            polished = polish_x(compact, best_y, time_limit=2.0)
            if polished is not None and validate_compact_solution(compact, polished[0], polished[1], tol=2e-7):
                best_y, best_x = polished
                best_values = compact_solution_dict(compact, best_y, best_x)
                candidates[0] = (
                    best_score, candidates[0][1], best_values, best_y, best_x,
                    candidates[0][5],
                )

        refined = refine_solutions(compact, candidates, deadline, tmpdir)
        if refined is not None:
            try:
                ry, rx = values_to_vectors(compact, refined)
                if validate_compact_solution(compact, ry, rx, tol=8e-6):
                    rscore = solution_score(compact, ry)
                    if rscore < best_score - 1e-7:
                        best_score = rscore
                        best_y, best_x = ry, rx
                        best_values = refined
            except Exception:
                pass

        remaining = deadline - time.monotonic()
        if remaining > 1.0:
            polished = polish_x(
                compact,
                best_y,
                time_limit=max(0.25, min(2.5, remaining - 0.8)),
            )
            if polished is not None:
                py, px = polished
                if validate_compact_solution(compact, py, px, tol=2e-7):
                    best_values = compact_solution_dict(compact, py, px)
        return best_values
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)


def generic_solution(path: str, deadline: float):
    """Fallback for an unrecognized MPS variant: solve the original model with HiGHS."""
    remaining = deadline - time.monotonic()
    if remaining < 1.0:
        return None
    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    h.setOptionValue("mip_feasibility_tolerance", 1e-7)
    h.setOptionValue("primal_feasibility_tolerance", 1e-7)
    if h.readModel(path) != highspy.HighsStatus.kOk:
        return None
    budget = max(0.3, deadline - time.monotonic() - 2.5)
    h.setOptionValue("time_limit", budget)
    h.run()
    sol = h.getSolution()
    ncols = h.getNumCol()
    if (h.getInfo().primal_solution_status
            != highspy.SolutionStatus.kSolutionStatusFeasible
            or len(sol.col_value) != ncols):
        return None
    out = {}
    for idx, val in enumerate(sol.col_value):
        if val != 0.0 and math.isfinite(val):
            name_result = h.getColName(idx)
            name = name_result[1] if isinstance(name_result, tuple) else name_result
            out[str(name)] = float(val)
    return out


def write_json_atomic(path: Path, data: dict):
    path.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(
        prefix=path.name + ".",
        suffix=".tmp",
        dir=str(path.parent),
    )
    try:
        with os.fdopen(fd, "w") as handle:
            json.dump(data, handle, separators=(",", ":"), allow_nan=False)
            handle.flush()
            os.fsync(handle.fileno())
        os.chmod(tmp_name, 0o644)
        os.replace(tmp_name, path)
    except BaseException:
        try:
            os.unlink(tmp_name)
        except OSError:
            pass
        raise


def main():
    input_arg = sys.argv[1]
    input_path = os.path.join(input_arg, "model.mps") if os.path.isdir(input_arg) else input_arg
    output_path = Path(sys.argv[2])
    start = time.monotonic()
    deadline = float(os.environ.get("MEB_CASE_DEADLINE", start + 300.0))
    parsed = parse_mps(input_path)
    compact = build_compact(parsed, dominance=True)
    result = None
    if compact is not None:
        del parsed
        gc.collect()
        result = solve_portfolio(compact, deadline, output_path)
    if result is None:
        result = generic_solution(input_path, deadline)
    if result is None:
        result = {}
    write_json_atomic(output_path, result)


if __name__ == "__main__":
    main()
