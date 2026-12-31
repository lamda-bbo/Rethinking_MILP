#!/usr/bin/env python3
import bisect
import json
import math
import os
import re
import sys
import time
from collections import defaultdict
from pathlib import Path

import gurobipy as gp
from gurobipy import GRB

INF = float("inf")
RESERVE_SECONDS = 5.0
WROTE_OUTPUT = False


def atomic_write(solution_path, values):
    global WROTE_OUTPUT
    path = Path(solution_path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + f".partial.{os.getpid()}")
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(values, fh, allow_nan=False, separators=(",", ":"))
    os.replace(tmp, path)
    WROTE_OUTPUT = True


def fallback_original(env, model_path, solution_path, deadline):
    remaining = deadline - time.monotonic()
    if remaining <= 0.25:
        return False
    with gp.read(model_path, env=env) as model:
        model.Params.Threads = 2
        model.Params.Seed = 0
        model.Params.OutputFlag = 0
        model.Params.TimeLimit = max(0.1, remaining - 1.0)
        model.optimize()
        if model.SolCount <= 0:
            return False
        values = {}
        for var in model.getVars():
            val = float(var.X)
            if math.isfinite(val) and abs(val) > 1e-14:
                values[var.VarName] = val
        atomic_write(solution_path, values)
        return True


def solve(env, model_path, solution_path, deadline):
    t_start = time.monotonic()
    y_data = []       # (orig_worker_id, original_name, lb, ub, cost)
    x_data = []       # (orig_workload_id, orig_worker_id, name, lb, ub)
    worker_cap = {}   # orig_worker_id -> capacity
    workload_dem = {} # orig_workload_id -> demand
    workload_failures = defaultdict(set)

    with gp.read(model_path, env=env) as orig:
        recognized_vars = 0
        for var in orig.getVars():
            name = var.VarName
            if name.startswith("worker_used_"):
                if var.VType != GRB.BINARY:
                    return fallback_original(env, model_path, solution_path, deadline)
                try:
                    wid = int(name.rsplit("_", 1)[1])
                except ValueError:
                    return fallback_original(env, model_path, solution_path, deadline)
                recognized_vars += 1
                y_data.append((wid, name, float(var.LB), float(var.UB), float(var.Obj)))
            elif name.startswith("reserved_capacity_"):
                match = re.match(r"reserved_capacity_(\d+)_(\d+)$", name)
                if not match:
                    return fallback_original(env, model_path, solution_path, deadline)
                recognized_vars += 1
                iid = int(match.group(1))
                wid = int(match.group(2))
                lb = float(var.LB)
                ub = float(var.UB)
                if ub > lb + 1e-12:
                    if lb > 1e-9:
                        return fallback_original(env, model_path, solution_path, deadline)
                    x_data.append((iid, wid, name, lb, ub))
                elif abs(lb) > 1e-9:
                    return fallback_original(env, model_path, solution_path, deadline)
            else:
                return fallback_original(env, model_path, solution_path, deadline)
        if recognized_vars != orig.NumVars:
            return fallback_original(env, model_path, solution_path, deadline)

        recognized_rows = 0
        for constr in orig.getConstrs():
            rname = constr.ConstrName
            if rname.startswith("worker_capacity_ct_"):
                if constr.Sense != GRB.LESS_EQUAL:
                    return fallback_original(env, model_path, solution_path, deadline)
                try:
                    wid = int(rname.rsplit("_", 1)[1])
                except ValueError:
                    return fallback_original(env, model_path, solution_path, deadline)
                recognized_rows += 1
                worker_cap[wid] = float(constr.RHS)
            elif rname.startswith("workload_ct_"):
                match = re.match(r"workload_ct_(\d+)_failure_(\d+)$", rname)
                if not match or constr.Sense != GRB.GREATER_EQUAL:
                    return fallback_original(env, model_path, solution_path, deadline)
                recognized_rows += 1
                iid = int(match.group(1))
                failed_wid = int(match.group(2))
                demand = float(constr.RHS)
                old = workload_dem.get(iid)
                if old is not None and abs(old - demand) > 1e-8:
                    return fallback_original(env, model_path, solution_path, deadline)
                workload_dem[iid] = demand
                workload_failures[iid].add(failed_wid)
            elif rname.startswith("worker_used_ct_"):
                if constr.Sense != GRB.GREATER_EQUAL:
                    return fallback_original(env, model_path, solution_path, deadline)
                recognized_rows += 1
            else:
                return fallback_original(env, model_path, solution_path, deadline)
        if recognized_rows != orig.NumConstrs:
            return fallback_original(env, model_path, solution_path, deadline)

    if not y_data or not x_data or not workload_dem:
        return fallback_original(env, model_path, solution_path, deadline)

    y_data.sort(key=lambda item: item[0])
    worker_ids = [item[0] for item in y_data]
    wid_to_pos = {wid: pos for pos, wid in enumerate(worker_ids)}
    J = len(y_data)

    workload_ids = sorted(workload_dem)
    iid_to_pos = {iid: pos for pos, iid in enumerate(workload_ids)}
    I = len(workload_ids)

    y_names = [item[1] for item in y_data]
    y_lb_orig = [item[2] for item in y_data]
    y_ub_orig = [item[3] for item in y_data]
    costs = [item[4] for item in y_data]
    cap = [0.0] * J
    dem = [0.0] * I

    for wid, pos in wid_to_pos.items():
        if wid not in worker_cap:
            return fallback_original(env, model_path, solution_path, deadline)
        cap[pos] = worker_cap[wid]
    for iid, pos in iid_to_pos.items():
        dem[pos] = workload_dem[iid]

    if any(c <= 0.0 or not math.isfinite(c) for c in cap):
        return fallback_original(env, model_path, solution_path, deadline)
    if any(d < 0.0 or not math.isfinite(d) for d in dem):
        return fallback_original(env, model_path, solution_path, deadline)

    x_names = []
    xi = []
    xj = []
    xub_orig = []
    for iid, wid, name, lb, ub in x_data:
        if iid not in iid_to_pos or wid not in wid_to_pos:
            return fallback_original(env, model_path, solution_path, deadline)
        ipos = iid_to_pos[iid]
        jpos = wid_to_pos[wid]
        # The original failure constraint set must match the allowed assignment set.
        if wid not in workload_failures[iid]:
            return fallback_original(env, model_path, solution_path, deadline)
        x_names.append(name)
        xi.append(ipos)
        xj.append(jpos)
        xub_orig.append(ub)

    E = len(x_names)
    if I * J > 50_000_000 or E > 200_000:
        return fallback_original(env, model_path, solution_path, deadline)

    byi = [[] for _ in range(I)]
    byj = [[] for _ in range(J)]
    xub = [0.0] * E
    eff = [0.0] * E
    edge_ub_by_wi = {}
    for e in range(E):
        i = xi[e]
        j = xj[e]
        ub = min(xub_orig[e], dem[i])
        if ub < -1e-12:
            return fallback_original(env, model_path, solution_path, deadline)
        if ub <= 1e-12:
            continue
        xub[e] = ub
        eff[e] = min(cap[j], ub)
        byi[i].append(e)
        byj[j].append(e)
        edge_ub_by_wi[(j, i)] = ub

    # Verify every workload's failure rows equal its allowed workers.
    for ipos, iid in enumerate(workload_ids):
        allowed_wids = {worker_ids[xj[e]] for e in byi[ipos]}
        if allowed_wids != workload_failures[iid]:
            return fallback_original(env, model_path, solution_path, deadline)
        if len(byi[ipos]) < 2:
            return fallback_original(env, model_path, solution_path, deadline)

    def sum_min_at(sorted_vals, prefix, z):
        r = bisect.bisect_right(sorted_vals, z)
        return prefix[r] + (len(sorted_vals) - r) * z

    def needed_z(sorted_vals, prefix, demand, removed_cap=None):
        n = len(sorted_vals) - (1 if removed_cap is not None else 0)
        if n < 2:
            return INF
        if removed_cap is not None and abs(removed_cap - sorted_vals[-1]) <= 1e-15:
            max_remaining = sorted_vals[-2]
        else:
            max_remaining = sorted_vals[-1]
        hi = min(demand, max_remaining)
        if hi <= 0.0:
            return 0.0 if demand <= 0.0 else INF

        def robust_capacity(z):
            total = sum_min_at(sorted_vals, prefix, z)
            if removed_cap is not None:
                total -= min(removed_cap, z)
            return total - min(max_remaining, z)

        if robust_capacity(hi) < demand - 1e-9:
            return INF
        lo = 0.0
        for _ in range(58):
            mid = (lo + hi) * 0.5
            if robust_capacity(mid) >= demand:
                hi = mid
            else:
                lo = mid
        return hi

    z_lo = [0.0] * I
    z_hi = [0.0] * I
    L0 = [None] * E
    forced_one = set()

    for i in range(I):
        effi = [eff[e] for e in byi[i]]
        sorted_vals = sorted(effi)
        prefix = [0.0]
        for val in sorted_vals:
            prefix.append(prefix[-1] + val)
        max_eff = sorted_vals[-1]
        z_hi[i] = min(dem[i], max_eff)
        base_need = needed_z(sorted_vals, prefix, dem[i])
        if not math.isfinite(base_need) or base_need > z_hi[i] + 1e-8:
            return fallback_original(env, model_path, solution_path, deadline)
        z_lo[i] = max(0.0, min(base_need, z_hi[i]))
        for e in byi[i]:
            need_without = needed_z(sorted_vals, prefix, dem[i], eff[e])
            if not math.isfinite(need_without) or need_without > z_hi[i] + 1e-8:
                forced_one.add(xj[e])
                L0[e] = None
            else:
                L0[e] = max(0.0, min(need_without, z_hi[i]))

    model_lb = list(y_lb_orig)
    model_ub = list(y_ub_orig)
    for j in range(J):
        if j in forced_one:
            model_lb[j] = max(model_lb[j], 1.0)
        if not byj[j]:
            model_ub[j] = min(model_ub[j], 0.0)
        if model_lb[j] > model_ub[j] + 1e-9:
            return fallback_original(env, model_path, solution_path, deadline)

    # Dominance / capacity-order reduction.  A worker can be moved upward to a
    # worker with a superset of allowed workloads and at least as much capacity.
    dominance_edges = []
    all_unit_costs = all(abs(c - costs[0]) <= 1e-12 for c in costs)
    if all_unit_costs:
        w_adj = [frozenset(xi[e] for e in byj[j]) for j in range(J)]
        groups = defaultdict(list)
        for j in range(J):
            if w_adj[j] and model_ub[j] > 0.5:
                groups[w_adj[j]].append(j)
        dom = [set() for _ in range(J)]
        for adj, members in groups.items():
            members.sort(key=lambda j: (-cap[j], -model_lb[j], j))
            for a, b in zip(members, members[1:]):
                if cap[a] + 1e-12 >= cap[b] and model_ub[a] + 1e-12 >= model_ub[b]:
                    dom[b].add(a)
        active_workers = [j for j in range(J) if w_adj[j] and model_ub[j] > 0.5]
        for j in active_workers:
            aj = w_adj[j]
            jcap = cap[j]
            for k in active_workers:
                if k == j or cap[k] + 1e-12 < jcap:
                    continue
                ak = w_adj[k]
                if len(ak) <= len(aj) or not aj.issubset(ak):
                    continue
                if any(edge_ub_by_wi[(k, i)] + 1e-12 < edge_ub_by_wi[(j, i)] for i in aj):
                    continue
                dom[j].add(k)
        for j in range(J):
            members = sorted(dom[j])
            for k in members:
                if any(k in dom[l] for l in members if l != k):
                    continue
                dominance_edges.append((j, k))

    model = gp.Model(env=env)
    model.Params.OutputFlag = 0
    model.Params.Threads = 2
    model.Params.Seed = 0

    Y = [
        model.addVar(
            vtype=GRB.BINARY,
            lb=model_lb[j],
            ub=model_ub[j],
            obj=costs[j],
            name=f"y_{j}",
        )
        for j in range(J)
    ]
    X = [model.addVar(lb=0.0, ub=xub[e], name=f"x_{e}") for e in range(E)]
    Z = [model.addVar(lb=z_lo[i], ub=z_hi[i], name=f"z_{i}") for i in range(I)]
    model.update()

    for i in range(I):
        model.addConstr(gp.quicksum(X[e] for e in byi[i]) - Z[i] == dem[i])
    for e in range(E):
        i = xi[e]
        j = xj[e]
        l0 = L0[e]
        if l0 is None:
            model.addConstr(X[e] - Z[i] <= 0)
        else:
            model.addConstr(X[e] - Z[i] - l0 * Y[j] <= -l0)
        if cap[j] > dem[i] + 1e-12:
            model.addConstr(X[e] - dem[i] * Y[j] <= 0)
    for j in range(J):
        model.addConstr(gp.quicksum(X[e] for e in byj[j]) - cap[j] * Y[j] <= 0)
    for j, k in dominance_edges:
        model.addConstr(Y[j] - Y[k] <= 0)
    model.update()

    # Original-constraint checker for the compact variables.
    def check_and_build(active_vals, x_vals):
        tol = 5e-7
        max_violation = 0.0
        out = {}
        for j in range(J):
            val = float(active_vals[j])
            if not math.isfinite(val):
                return None, INF
            if val < model_lb[j] - tol or val > model_ub[j] + tol:
                return None, INF
            rounded = round(val)
            if abs(rounded - val) > 2e-6:
                return None, INF
            if rounded < 0 or rounded > 1:
                return None, INF
            active_vals[j] = float(rounded)
            if rounded:
                out[y_names[j]] = 1.0
        by_worker = [0.0] * J
        by_work = [0.0] * I
        for e, val in enumerate(x_vals):
            if not math.isfinite(val):
                return None, INF
            if val < -tol or val > xub_orig[e] + tol:
                max_violation = max(max_violation, -val, val - xub_orig[e])
            i = xi[e]
            j = xj[e]
            by_worker[j] += val
            by_work[i] += val
            uw_viol = val - dem[i] * active_vals[j]
            if uw_viol > max_violation:
                max_violation = uw_viol
            if abs(val) > 1e-13:
                out[x_names[e]] = float(val)
        for j in range(J):
            cap_viol = by_worker[j] - cap[j]
            if cap_viol > max_violation:
                max_violation = cap_viol
        for i in range(I):
            for e in byi[i]:
                fail_viol = dem[i] - (by_work[i] - x_vals[e])
                if fail_viol > max_violation:
                    max_violation = fail_viol
        objective = sum(costs[j] * active_vals[j] for j in range(J))
        if max_violation > tol:
            return None, objective
        return out, objective

    greedy_active = None
    greedy_x = None
    greedy_out = None
    greedy_obj = INF

    # Fast LP rounding heuristic.  Feasibility is monotone as selected workers
    # are added, so greedily drop fractional workers with the lowest LP values.
    try:
        for var in Y:
            var.VType = GRB.CONTINUOUS
        model.Params.TimeLimit = max(1.0, min(20.0, deadline - time.monotonic() - RESERVE_SECONDS))
        model.optimize()
        lp_ok = model.Status == GRB.OPTIMAL
        ylp = [float(Y[j].X) for j in range(J)] if lp_ok else None

        if lp_ok:
            base_one = [
                ylp[j] >= 1.0 - 1e-6 or model_lb[j] > 0.5
                for j in range(J)
            ]
            base_zero = [
                ylp[j] <= 1e-6 or model_ub[j] < 0.5
                for j in range(J)
            ]
            fractional = [
                j for j in range(J)
                if not base_one[j] and not base_zero[j]
            ]
        else:
            base_one = [model_lb[j] > 0.5 for j in range(J)]
            base_zero = [model_ub[j] < 0.5 for j in range(J)]
            fractional = [
                j for j in range(J)
                if not base_one[j] and not base_zero[j]
            ]

        # Start with all fractional workers active.
        current_active = [False] * J
        for j in range(J):
            if model_ub[j] < 0.5:
                current_active[j] = False
            elif base_one[j]:
                current_active[j] = True
            elif j in fractional:
                current_active[j] = True
            else:
                current_active[j] = False
            val = 1.0 if current_active[j] else 0.0
            val = max(model_lb[j], min(model_ub[j], val))
            Y[j].LB = val
            Y[j].UB = val
        model.update()
        model.Params.TimeLimit = 3.0
        model.optimize()
        if model.Status != GRB.OPTIMAL:
            # All-active fallback.
            for j in range(J):
                val = 0.0 if model_ub[j] < 0.5 else max(1.0, model_lb[j])
                current_active[j] = val > 0.5
                Y[j].LB = val
                Y[j].UB = val
            model.update()
            model.optimize()
            if model.Status != GRB.OPTIMAL:
                raise RuntimeError("No feasible all-active LP")

        if lp_ok:
            heuristic_deadline = min(
                deadline - RESERVE_SECONDS - 2.0,
                time.monotonic() + max(3.0, min(18.0, 0.07 * max(0.0, deadline - t_start))),
            )
            # Remove low-value/high-cost fractional workers first.
            if all_unit_costs:
                order = sorted(fractional, key=lambda j: (ylp[j], j))
            else:
                order = sorted(
                    fractional,
                    key=lambda j: (
                        ylp[j] / max(costs[j], 1e-9) if costs[j] > 0 else INF,
                        j,
                    ),
                )
            for j in order:
                if time.monotonic() >= heuristic_deadline:
                    break
                if costs[j] <= 0.0 or not current_active[j]:
                    continue
                Y[j].LB = 0.0
                Y[j].UB = 0.0
                model.update()
                model.Params.TimeLimit = max(0.05, min(0.75, heuristic_deadline - time.monotonic()))
                model.optimize()
                if model.Status == GRB.OPTIMAL:
                    current_active[j] = False
                else:
                    Y[j].LB = 1.0
                    Y[j].UB = 1.0
                    model.update()

        final_active = []
        for j in range(J):
            val = 1.0 if current_active[j] else 0.0
            val = max(model_lb[j], min(model_ub[j], val))
            final_active.append(val)
            Y[j].LB = val
            Y[j].UB = val
        model.update()
        model.Params.TimeLimit = 3.0
        model.optimize()
        if model.Status == GRB.OPTIMAL:
            gx = [float(X[e].X) for e in range(E)]
            candidate, obj = check_and_build(final_active[:], gx)
            if candidate is not None:
                greedy_active = final_active[:]
                greedy_x = gx[:]
                greedy_out = candidate
                greedy_obj = obj
                atomic_write(solution_path, greedy_out)
    except Exception:
        greedy_active = None
        greedy_x = None
        greedy_out = None
        greedy_obj = INF

    # Restore binary model and launch the exact compact MIP, seeded by the
    # greedy feasible solution if available.
    for j in range(J):
        Y[j].VType = GRB.BINARY
        Y[j].LB = model_lb[j]
        Y[j].UB = model_ub[j]
        if greedy_active is not None:
            Y[j].Start = greedy_active[j]
    if greedy_active is not None:
        for e in range(E):
            X[e].Start = greedy_x[e]
        for i in range(I):
            X_i_start = 0.0
            for e in byi[i]:
                X_i_start += greedy_x[e]
            Z[i].Start = max(z_lo[i], min(z_hi[i], X_i_start - dem[i]))
        model.NumStart = 1
    model.update()

    mip_remaining = deadline - time.monotonic() - RESERVE_SECONDS
    if mip_remaining > 1.0:
        model.Params.Threads = 2
        model.Params.Seed = 0
        model.Params.OutputFlag = 0
        model.Params.TimeLimit = mip_remaining
        model.optimize()

        if model.SolCount > 0:
            active = [float(Y[j].X) for j in range(J)]
            xvals = [float(X[e].X) for e in range(E)]
            candidate, obj = check_and_build(active[:], xvals)
            if candidate is None:
                # Clean up by fixing rounded y and solving a tiny LP.
                rounded_y = []
                for j in range(J):
                    val = float(Y[j].X)
                    rv = 1.0 if val >= 0.5 else 0.0
                    rv = max(model_lb[j], min(model_ub[j], rv))
                    rounded_y.append(rv)
                for j in range(J):
                    Y[j].VType = GRB.CONTINUOUS
                    Y[j].LB = rounded_y[j]
                    Y[j].UB = rounded_y[j]
                model.update()
                model.Params.TimeLimit = max(0.2, min(2.0, deadline - time.monotonic() - 1.0))
                model.optimize()
                if model.Status == GRB.OPTIMAL:
                    cleaned_x = [float(X[e].X) for e in range(E)]
                    candidate, obj = check_and_build(rounded_y[:], cleaned_x)
            if candidate is not None and obj < greedy_obj - 1e-9:
                atomic_write(solution_path, candidate)
                greedy_out = candidate
                greedy_obj = obj

    return greedy_out is not None


def main(argv):
    if len(argv) < 3:
        return 1
    model_path = argv[1]
    solution_path = argv[2]
    deadline = float(os.environ.get("MEB_CASE_DEADLINE", time.monotonic() + 300.0))
    try:
        with gp.Env(empty=True) as env:
            env.setParam("OutputFlag", 0)
            env.setParam("ThreadLimit", 2)
            env.start()
            ok = solve(env, model_path, solution_path, deadline)
            if not ok:
                ok = fallback_original(env, model_path, solution_path, deadline)
            return 0 if ok else 1
    except Exception:
        try:
            if WROTE_OUTPUT:
                return 0
            with gp.Env(empty=True) as env:
                env.setParam("OutputFlag", 0)
                env.setParam("ThreadLimit", 2)
                env.start()
                return 0 if fallback_original(env, model_path, solution_path, deadline) else 1
        except Exception:
            return 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
