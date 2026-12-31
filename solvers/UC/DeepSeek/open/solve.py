#!/usr/local/optdev/python/bin/python3
import collections
import json
import math
import os
import re
import sys
import tempfile
import time

import highspy
import numpy as np


INF = highspy.kHighsInf

RE_NET_ROW = re.compile(r"^([bvl])(\d+)\[(\d+)\]$")
RE_NET_COL = re.compile(r"^([fdo])(\d+)\[(\d+)\]$")
RE_P_COL = re.compile(r"^p\[(\d+),(\d+)\]$")
RE_COMMIT_COL = re.compile(r"^[uyz]\[\d+,\d+\]$")


def xparse_var(name):
    m = RE_NET_COL.fullmatch(name)
    if not m:
        return None
    return m.group(1), int(m.group(2)), int(m.group(3))


def xparse_p(name):
    m = RE_P_COL.fullmatch(name)
    if not m:
        return None
    return int(m.group(1)), int(m.group(2))


def apply_bound(bounds, name, btype, val):
    lb, ub = bounds.get(name, (0.0, INF))
    if btype == "LO":
        lb = val
    elif btype == "UP":
        ub = val
    elif btype == "FX":
        lb = val
        ub = val
    elif btype == "FR":
        lb, ub = -INF, INF
    elif btype == "MI":
        lb = -INF
    elif btype == "PL":
        ub = INF
    elif btype == "BV":
        lb, ub = 0.0, 1.0
    elif btype == "LI":
        lb = val
    elif btype == "UI":
        ub = val
    else:
        raise ValueError(f"Unsupported MPS bound type {btype} for {name}")
    bounds[name] = (lb, ub)


def preprocess_mps(mps_path, master_path):
    net_rows = collections.defaultdict(list)
    net_row_types = {}
    net_row_id = {}
    net_row_rhs = collections.defaultdict(float)
    net_row_range = collections.defaultdict(float)
    net_col_terms = collections.defaultdict(list)
    net_col_cost = collections.defaultdict(float)
    net_bounds = {}
    p_bus = {}
    sec = None
    obj_row = "OBJ"

    master_out = open(master_path, "w", buffering=1024 * 1024)

    def emit_pair(first, second, third):
        master_out.write(f"    {first}  {second}  {third}\n")

    with open(mps_path, "r", errors="ignore") as f:
        for line in f:
            if not line or line[0] == "*":
                continue
            if line[0] not in " \t":
                sec = line.split()[0]
                if sec in ("NAME", "ROWS", "COLUMNS", "RHS", "RANGES", "BOUNDS", "ENDATA"):
                    master_out.write(line)
                continue
            tok = line.split()
            if sec == "ROWS":
                if len(tok) < 2:
                    continue
                typ, name = tok[0], tok[1]
                if typ == "N":
                    obj_row = name
                m = RE_NET_ROW.fullmatch(name)
                if m:
                    hour = int(m.group(2))
                    idx = len(net_rows[hour])
                    net_rows[hour].append(name)
                    net_row_id[name] = (hour, idx, m.group(1))
                    net_row_types[name] = typ
                else:
                    master_out.write(f" {typ}  {name}\n")
            elif sec == "COLUMNS":
                if "MARKER" in line:
                    master_out.write(line)
                    continue
                pairs = []
                if len(tok) >= 3:
                    pairs.append((tok[0], tok[1], tok[2]))
                if len(tok) >= 5:
                    pairs.append((tok[0], tok[3], tok[4]))
                for col, row, valstr in pairs:
                    val = float(valstr)
                    ncol = xparse_var(col)
                    if row == obj_row:
                        if ncol is not None:
                            net_col_cost[col] += val
                        else:
                            emit_pair(col, row, valstr)
                        continue
                    row_info = net_row_id.get(row)
                    if row_info is None:
                        if ncol is not None:
                            raise ValueError(f"Network variable {col} used in non-network row {row}")
                        emit_pair(col, row, valstr)
                        continue
                    hour, local_idx, kind = row_info
                    if ncol is not None:
                        if ncol[1] != hour:
                            raise ValueError(f"Network variable {col} appears in hour {hour} row {row}")
                        net_col_terms[col].append((local_idx, val))
                    elif col.startswith("p["):
                        pv = xparse_p(col)
                        if pv is not None and kind == "b":
                            p_bus[pv] = (hour, local_idx, val)
                    else:
                        raise ValueError(f"Unexpected column {col} in network row {row}")
            elif sec == "RHS":
                pairs = []
                if len(tok) >= 3:
                    pairs.append((tok[1], tok[2]))
                if len(tok) >= 5:
                    pairs.append((tok[3], tok[4]))
                for row, valstr in pairs:
                    val = float(valstr)
                    if row in net_row_id:
                        net_row_rhs[row] = val
                    else:
                        master_out.write(f"    {tok[0]}  {row}  {valstr}\n")
            elif sec == "RANGES":
                pairs = []
                if len(tok) >= 3:
                    pairs.append((tok[1], tok[2]))
                if len(tok) >= 5:
                    pairs.append((tok[3], tok[4]))
                for row, valstr in pairs:
                    val = float(valstr)
                    if row in net_row_id:
                        net_row_range[row] = val
                    else:
                        master_out.write(f"    {tok[0]}  {row}  {valstr}\n")
            elif sec == "BOUNDS":
                if len(tok) < 3:
                    continue
                btype, col = tok[0], tok[2]
                val = float(tok[3]) if len(tok) >= 4 else (1.0 if btype == "BV" else 0.0)
                if xparse_var(col) is not None:
                    apply_bound(net_bounds, col, btype, val)
                else:
                    master_out.write(line)
    master_out.close()
    return {
        "net_rows": dict(net_rows),
        "net_row_types": net_row_types,
        "net_row_id": net_row_id,
        "net_row_rhs": dict(net_row_rhs),
        "net_row_range": dict(net_row_range),
        "net_col_terms": dict(net_col_terms),
        "net_col_cost": dict(net_col_cost),
        "net_bounds": net_bounds,
        "p_bus": p_bus,
    }


def build_network_models(data):
    net_rows = data["net_rows"]
    net_row_types = data["net_row_types"]
    net_row_rhs = data["net_row_rhs"]
    net_row_range = data["net_row_range"]
    net_col_terms = data["net_col_terms"]
    net_col_cost = data["net_col_cost"]
    net_bounds = data["net_bounds"]
    p_bus = data["p_bus"]

    T = max(net_rows.keys()) + 1 if net_rows else 0
    cols_by_hour = collections.defaultdict(list)
    for col in set(net_col_terms.keys()) | set(net_bounds.keys()):
        parsed = xparse_var(col)
        if parsed is not None:
            cols_by_hour[parsed[1]].append(col)

    models = []
    meta = []
    for t in range(T):
        names = net_rows.get(t, [])
        if not names:
            raise ValueError(f"Missing network rows for hour {t}")
        cols = sorted(
            cols_by_hour[t],
            key=lambda c: (c[0], int(RE_NET_COL.fullmatch(c).group(3))),
        )
        starts = [0]
        inds = []
        vals = []
        costs = []
        lo = []
        hi = []
        for c in cols:
            costs.append(net_col_cost.get(c, 0.0))
            lb, ub = net_bounds.get(c, (0.0, INF))
            lo.append(lb)
            hi.append(ub)
            for r, v in net_col_terms.get(c, ()):
                inds.append(r)
                vals.append(v)
            starts.append(len(inds))

        rlo = []
        rup = []
        for r in names:
            typ = net_row_types[r]
            b = net_row_rhs.get(r, 0.0)
            rg = net_row_range.get(r, 0.0)
            if typ == "E":
                if rg > 0:
                    rlo.append(b)
                    rup.append(b + rg)
                elif rg < 0:
                    rlo.append(b + rg)
                    rup.append(b)
                else:
                    rlo.append(b)
                    rup.append(b)
            elif typ == "L":
                rlo.append(b - abs(rg) if abs(rg) > 0 else -INF)
                rup.append(b)
            elif typ == "G":
                rlo.append(b)
                rup.append(b + abs(rg) if abs(rg) > 0 else INF)
            else:
                raise ValueError(f"Unexpected row type {typ} for {r}")

        lp = highspy.HighsLp()
        lp.num_col_ = len(cols)
        lp.num_row_ = len(names)
        lp.sense_ = highspy.ObjSense.kMinimize
        lp.col_cost_ = np.asarray(costs, dtype=np.float64)
        lp.col_lower_ = np.asarray(lo, dtype=np.float64)
        lp.col_upper_ = np.asarray(hi, dtype=np.float64)
        lp.row_lower_ = np.asarray(rlo, dtype=np.float64)
        lp.row_upper_ = np.asarray(rup, dtype=np.float64)
        lp.a_matrix_.format_ = highspy.MatrixFormat.kColwise
        lp.a_matrix_.start_ = np.asarray(starts, dtype=np.int32)
        lp.a_matrix_.index_ = np.asarray(inds, dtype=np.int32)
        lp.a_matrix_.value_ = np.asarray(vals, dtype=np.float64)
        lp.col_names_ = cols
        lp.row_names_ = names

        h = highspy.Highs()
        h.setOptionValue("output_flag", False)
        h.setOptionValue("threads", 1)
        h.passModel(lp)

        bus_rows = np.asarray(
            sorted(i for i, r in enumerate(names) if net_row_id_kind(data, r) == "b"),
            dtype=np.int32,
        )
        bus_pos = {int(r): p for p, r in enumerate(bus_rows)}
        updates = []
        update_full = []
        for (g, hour), (rh, bidx, coeff) in p_bus.items():
            if hour == t:
                pos = bus_pos[bidx]
                updates.append((g, float(coeff), pos))
                update_full.append((g, float(coeff), pos, int(bidx)))
        models.append(h)
        meta.append({
            "cols": cols,
            "bus_rows": bus_rows,
            "bus_base_lo": np.asarray([rlo[int(i)] for i in bus_rows], dtype=np.float64),
            "bus_base_hi": np.asarray([rup[int(i)] for i in bus_rows], dtype=np.float64),
            "updates": updates,
            "update_full": update_full,
        })
    return models, meta


def net_row_id_kind(data, row):
    return data["net_row_id"][row][2]


def parse_row_aggregate(data, meta):
    """Validate network structure and derive generic hourly bus-balance aggregates."""
    net_row_id = data["net_row_id"]
    net_rows = data["net_rows"]
    net_row_types = data["net_row_types"]
    net_row_rhs = data["net_row_rhs"]
    net_col_terms = data["net_col_terms"]
    net_col_cost = data["net_col_cost"]
    net_bounds = data["net_bounds"]
    p_bus = data["p_bus"]
    T = len(meta)
    agg_rhs = np.zeros(T)
    s_lo = np.zeros(T)
    s_hi = np.zeros(T)
    cmin_d = np.zeros(T)
    d_lb_sum = np.zeros(T)
    d_ub_sum = np.zeros(T)
    common_ad = [None] * T
    all_d_nonneg = [True] * T
    bus_sets = []
    d_stats = [[] for _ in range(T)]
    p_terms = [collections.defaultdict(float) for _ in range(T)]
    for t in range(T):
        bus_rows = set()
        rhs_sum = 0.0
        for i, r in enumerate(net_rows[t]):
            if net_row_id[r][2] == "b":
                bus_rows.add(i)
                rhs_sum += net_row_rhs.get(r, 0.0)
            if net_row_types[r] != "E" and net_row_id[r][2] in ("b", "v"):
                raise ValueError(f"Expected equality network row {r}, got {net_row_types[r]}")
        bus_sets.append(bus_rows)
        agg_rhs[t] = rhs_sum

    for c, terms in net_col_terms.items():
        parsed = xparse_var(c)
        if parsed is None:
            continue
        family, t, _ = parsed
        bus_rows = bus_sets[t]
        if family == "f":
            s = sum(v for ridx, v in terms if ridx in bus_rows)
            if abs(s) > 1e-7:
                raise ValueError("Branch flow does not cancel in bus balance rows")
        elif family == "d":
            ac = 0.0
            for ridx, v in terms:
                if ridx in bus_rows:
                    ac += v
            lb, _ = net_bounds.get(c, (0.0, INF))
            ub = net_bounds.get(c, (0.0, INF))[1]
            d_lb_sum[t] += lb
            d_ub_sum[t] += ub
            if lb < -1e-9:
                all_d_nonneg[t] = False
            cost = net_col_cost.get(c, 0.0)
            d_stats[t].append((ac, lb, ub, cost))
    for t in range(T):
        if d_stats[t]:
            coeffs = {round(x[0], 10) for x in d_stats[t]}
            if len(coeffs) == 1:
                common_ad[t] = next(iter(coeffs))
            cmin_d[t] = min(x[3] for x in d_stats[t])
            for ac, lb, ub, _ in d_stats[t]:
                if ac >= 0:
                    s_lo[t] += ac * lb
                    s_hi[t] += ac * ub
                else:
                    s_lo[t] += ac * ub
                    s_hi[t] += ac * lb
    for (g, t), (_, _, coeff) in p_bus.items():
        p_terms[t][g] += coeff
    standard = [False] * T
    for t in range(T):
        standard[t] = (
            bool(d_stats[t])
            and all_d_nonneg[t]
            and common_ad[t] is not None
            and abs(common_ad[t] + 1.0) <= 1e-9
            and all(abs(v + 1.0) <= 1e-9 for v in p_terms[t].values())
        )
    return {
        "rhs": agg_rhs,
        "s_lo": s_lo,
        "s_hi": s_hi,
        "cmin_d": cmin_d,
        "d_lb_sum": d_lb_sum,
        "d_ub_sum": d_ub_sum,
        "common_ad": common_ad,
        "p_terms": p_terms,
        "standard": standard,
        "all_d_nonneg": all_d_nonneg,
    }


class SolverState:
    def __init__(self, mps_path, out_path, deadline):
        self.mps_path = mps_path
        self.out_path = os.path.abspath(out_path)
        self.deadline = deadline
        self.start = time.monotonic()
        self.best_true = math.inf
        self.best_master = None
        self.best_net = None
        self.cut_keys = set()
        self.output_written = False

    def remaining(self):
        return self.deadline - time.monotonic()

    def write_output(self, master_values, net_values):
        out = {}
        nm = len(self.master_orig_names)
        for i in range(nm):
            v = float(master_values[i])
            if not math.isfinite(v) or abs(v) <= 1e-12:
                continue
            if RE_COMMIT_COL.fullmatch(self.master_orig_names[i]):
                rv = round(v)
                if abs(v - rv) <= 1e-5:
                    v = float(rv)
            out[self.master_orig_names[i]] = v
        for t, vals in enumerate(net_values):
            cols = self.nets[t]["cols"]
            for c, v in zip(cols, vals):
                v = float(v)
                if not math.isfinite(v) or abs(v) <= 1e-12:
                    continue
                if c[0] in ("d", "o") and -1e-6 < v < 0.0:
                    v = 0.0
                out[c] = v
        out_dir = os.path.dirname(self.out_path) or "."
        fd, tmp = tempfile.mkstemp(prefix=".ucsol_", suffix=".tmp", dir=out_dir)
        try:
            with os.fdopen(fd, "w") as f:
                json.dump(out, f, allow_nan=False, separators=(",", ":"))
            os.chmod(tmp, 0o644)
            os.replace(tmp, self.out_path)
            self.output_written = True
        finally:
            if os.path.exists(tmp):
                os.unlink(tmp)

    def record_solution(self, sol, total_net, net_sols):
        uc_obj = float(np.dot(self.orig_cost, sol[:len(self.orig_cost)]))
        true_obj = uc_obj + total_net
        if true_obj < self.best_true - 1e-4:
            self.best_true = true_obj
            self.best_master = np.array(sol[:len(self.orig_cost)], dtype=np.float64, copy=True)
            self.best_net = [np.array(s, dtype=np.float64, copy=True) for s in net_sols]
            self.write_output(self.best_master, self.best_net)
        return true_obj

    def evaluate_network(self, sol, add_cuts=True, store_solutions=True):
        total_net = 0.0
        max_viol = 0.0
        added = 0
        net_sols = []
        for t in range(self.T):
            meta = self.nets[t]
            h = self.net_models[t]
            lo = meta["bus_base_lo"].copy()
            hi = meta["bus_base_hi"].copy()
            for g, coeff, pos in meta["updates"]:
                val = float(sol[self.p_index[t][g]])
                lo[pos] -= coeff * val
                hi[pos] -= coeff * val
            nbus = len(meta["bus_rows"])
            h.changeRowsBounds(nbus, meta["bus_rows"], lo, hi)
            h.run()
            if h.getModelStatus() != highspy.HighsModelStatus.kOptimal:
                h.clearSolver()
                h.run()
            if h.getModelStatus() != highspy.HighsModelStatus.kOptimal:
                print(f"network subproblem {t} status {h.modelStatusToString(h.getModelStatus())}", flush=True)
                return None
            ninfo = h.getInfo()
            nsol = h.getSolution()
            if not nsol.value_valid:
                return None
            obj_t = float(ninfo.objective_function_value)
            total_net += obj_t
            if store_solutions or add_cuts:
                nsol_vals = np.asarray(nsol.col_value, dtype=np.float64)
                if store_solutions:
                    net_sols.append(nsol_vals)
                else:
                    net_sols.append(None)

            if add_cuts:
                gcut = np.zeros(self.G, dtype=np.float64)
                row_dual = nsol.row_dual
                for g, coeff, pos, row_idx in meta.get("update_full", ()):
                    gcut[g] += -coeff * float(row_dual[row_idx])
                p_pairs = self.p_cols[t]
                p_values = np.asarray([sol[idx] for _, idx in p_pairs], dtype=np.float64)
                p_gs = [g for g, _ in p_pairs]
                eta_val = float(sol[self.eta_cols[t]]) * self.eta_scale
                viol = obj_t - eta_val
                max_viol = max(max_viol, viol)
                gcs = np.asarray([gcut[g] for g in p_gs], dtype=np.float64) / self.eta_scale
                gdotp = float(np.dot(gcs, p_values))
                cut_rhs = gdotp - obj_t / self.eta_scale
                nz = np.nonzero(np.abs(gcs) > 1e-12)[0]
                key = (
                    t,
                    tuple(np.round(gcs[nz], 8)),
                    round(cut_rhs, 6),
                )
                if viol > 1e-3 and key not in self.cut_keys:
                    self.cut_keys.add(key)
                    idx_cut = [p_pairs[i][1] for i in nz] + [self.eta_cols[t]]
                    val_cut = list(gcs[nz]) + [-1.0]
                    self.master.addRow(-INF, cut_rhs, len(idx_cut),
                                       np.asarray(idx_cut, dtype=np.int32),
                                       np.asarray(val_cut, dtype=np.float64))
                    added += 1
        return total_net, max_viol, added, net_sols

    def set_fixed_commitment(self, sol):
        for i in self.commit_cols:
            v = 1.0 if sol[i] > 0.5 else 0.0
            self.master.changeColBounds(i, v, v)

    def unfix_commitment(self):
        nc = len(self.commit_cols)
        self.master.changeColsBounds(
            nc,
            np.asarray(self.commit_cols, dtype=np.int32),
            np.asarray([self.commit_orig_lb[k] for k in range(nc)], dtype=np.float64),
            np.asarray([self.commit_orig_ub[k] for k in range(nc)], dtype=np.float64),
        )

    def set_warm_start(self, sol):
        sv = np.asarray(sol, dtype=np.float64)
        try:
            self.master.setSolution(
                len(sv), np.arange(len(sv), dtype=np.int32), sv
            )
        except Exception:
            pass

    def run_fixed_benders(self, sol, max_iters=10, reserve=20.0):
        self.set_fixed_commitment(sol)
        last_sol = None
        for _ in range(max_iters):
            if self.remaining() <= reserve:
                break
            self.master.setOptionValue("time_limit", max(1.0, min(30.0, self.remaining() - reserve - 2.0)))
            self.master.run()
            if self.master.getModelStatus() not in (
                highspy.HighsModelStatus.kOptimal,
                highspy.HighsModelStatus.kTimeLimit,
            ):
                print("fixed master status", self.master.modelStatusToString(self.master.getModelStatus()), flush=True)
                break
            nsol = self.master.getSolution()
            if not nsol.value_valid:
                break
            sol = np.asarray(nsol.col_value, dtype=np.float64)
            last_sol = sol
            if self.remaining() <= reserve:
                break
            res = self.evaluate_network(sol, add_cuts=True, store_solutions=True)
            if res is None:
                break
            total_net, max_viol, added, net_sols = res
            true_obj = self.record_solution(sol, total_net, net_sols)
            print(f"fixed iter net={total_net:.3f} true={true_obj:.3f} viol={max_viol:.3f} cuts={added} rem={self.remaining():.1f}", flush=True)
            if added == 0 or max_viol < 1.0:
                break
        if self.remaining() > reserve:
            self.master.setOptionValue("time_limit", max(1.0, min(20.0, self.remaining() - reserve - 2.0)))
            self.master.run()
            if self.master.getSolution().value_valid:
                last_sol = np.asarray(self.master.getSolution().col_value, dtype=np.float64)
        return last_sol if last_sol is not None else sol

    def run_mip(self, time_limit, gap, seed, heuristic_effort, extra_heuristics=False):
        self.master.setOptionValue("time_limit", max(1.0, time_limit))
        self.master.setOptionValue("mip_rel_gap", gap)
        self.master.setOptionValue("mip_abs_gap", 20.0)
        self.master.setOptionValue("random_seed", int(seed))
        self.master.setOptionValue("mip_heuristic_effort", float(heuristic_effort))
        self.master.setOptionValue("mip_heuristic_run_shifting", bool(extra_heuristics))
        self.master.setOptionValue("mip_heuristic_run_zi_round", bool(extra_heuristics))
        tm = time.monotonic()
        self.master.run()
        info = self.master.getInfo()
        nsol = self.master.getSolution()
        print(
            f"mip status={self.master.modelStatusToString(self.master.getModelStatus())} "
            f"obj={info.objective_function_value:.3f} bound={info.mip_dual_bound:.3f} "
            f"t={time.monotonic()-tm:.1f}",
            flush=True,
        )
        if nsol.value_valid:
            return np.asarray(nsol.col_value, dtype=np.float64), float(info.mip_dual_bound)
        return None, math.inf


def main():
    if len(sys.argv) < 3:
        raise SystemExit("usage: solve.py INPUT_DIR OUTPUT [TOOL]")
    input_arg = sys.argv[1]
    output_path = sys.argv[2]
    if os.path.isdir(input_arg):
        mps_path = os.path.join(input_arg, "model.mps")
    else:
        mps_path = input_arg
    start_monotonic = time.monotonic()
    try:
        deadline = float(os.environ["MEB_CASE_DEADLINE"])
    except Exception:
        deadline = start_monotonic + 1150.0

    tmp_dir_obj = None
    try:
        try:
            tmp_dir_obj = tempfile.TemporaryDirectory(prefix="ucwork_", dir=os.getcwd())
        except Exception:
            tmp_dir_obj = tempfile.TemporaryDirectory(prefix="ucwork_")
        tmp_dir = tmp_dir_obj.name
        master_path = os.path.join(tmp_dir, "master.mps")

        state = SolverState(mps_path, output_path, deadline)
        tphase = time.monotonic()
        data = preprocess_mps(mps_path, master_path)
        tphase = time.monotonic()
        net_models, nets = build_network_models(data)
        state.net_models = net_models
        state.nets = nets
        state.T = len(nets)

        master = highspy.Highs()
        master.setOptionValue("output_flag", False)
        master.setOptionValue("threads", 1)
        master.setOptionValue("presolve", "on")
        master.setOptionValue("mip_abs_gap", 20.0)
        master.readModel(master_path)
        state.master = master
        state.master_orig_names = list(master.getLp().col_names_)
        state.master_nm = len(state.master_orig_names)
        state.orig_cost = np.asarray(master.getLp().col_cost_, dtype=np.float64).copy()

        p_by_t = collections.defaultdict(dict)
        max_t = -1
        max_g = -1
        for i, name in enumerate(state.master_orig_names):
            pv = xparse_p(name)
            if pv is not None:
                g, t = pv
                p_by_t[t][g] = i
                max_t = max(max_t, t)
                max_g = max(max_g, g)
        state.G = max_g + 1
        if max_t + 1 != state.T:
            raise ValueError(f"Master time count {max_t+1} differs from network count {state.T}")
        state.p_index = []
        state.p_cols = []
        for t in range(state.T):
            gs = sorted(p_by_t[t].keys())
            state.p_cols.append([(g, p_by_t[t][g]) for g in gs])
            state.p_index.append({g: p_by_t[t][g] for g in gs})

        state.commit_cols = [
            i for i, n in enumerate(state.master_orig_names) if RE_COMMIT_COL.fullmatch(n)
        ]
        mlp = master.getLp()
        col_lower = np.asarray(mlp.col_lower_)
        col_upper = np.asarray(mlp.col_upper_)
        state.commit_orig_lb = [float(col_lower[i]) for i in state.commit_cols]
        state.commit_orig_ub = [float(col_upper[i]) for i in state.commit_cols]

        agg = parse_row_aggregate(data, nets)
        cost_mags = [
            abs(float(v))
            for v in data["net_col_cost"].values()
            if math.isfinite(float(v)) and abs(float(v)) > 1e-12
        ]
        if cost_mags:
            state.eta_scale = float(np.median(cost_mags))
            if not math.isfinite(state.eta_scale) or state.eta_scale <= 0.0:
                state.eta_scale = 1000.0
        else:
            state.eta_scale = 1.0
        state.eta_scale = min(max(state.eta_scale, 1e-3), 1e6)

        net_lower = np.zeros(state.T, dtype=np.float64)
        for t in range(state.T):
            lb_t = 0.0
            for c in nets[t]["cols"]:
                cost = data["net_col_cost"].get(c, 0.0)
                lbc, ubc = data["net_bounds"].get(c, (0.0, INF))
                if cost > 0:
                    if lbc <= -INF / 2:
                        lb_t = -INF
                        break
                    lb_t += cost * lbc
                elif cost < 0:
                    if ubc >= INF / 2:
                        lb_t = -INF
                        break
                    lb_t += cost * ubc
            net_lower[t] = lb_t
        data.clear()

        state.eta_cols = []
        for t in range(state.T):
            col = master.getNumCol()
            lower = net_lower[t] / state.eta_scale if math.isfinite(net_lower[t]) else -INF
            if lower <= -INF / 2:
                lower = -INF
            master.addCol(state.eta_scale, lower, INF, 0, [], [])
            state.eta_cols.append(col)

        s_cols = []
        for t in range(state.T):
            flex = float(agg["d_ub_sum"][t] - agg["d_lb_sum"][t])
            margin = 1e-5 if flex > 1e-5 else 0.0
            if agg["standard"][t]:
                demand_t = -float(agg["rhs"][t])
                p_items = sorted(agg["p_terms"][t].items())
                p_indices = np.asarray(
                    [state.p_index[t][g] for g, _ in p_items if g in state.p_index[t]],
                    dtype=np.int32,
                )
                p_vals = np.ones(len(p_indices), dtype=np.float64)
                upper = demand_t - float(agg["d_lb_sum"][t]) - margin
                master.addRow(-INF, upper, len(p_indices), p_indices, p_vals)
                d_ub = float(agg["d_ub_sum"][t])
                lower = demand_t - d_ub if d_ub < INF / 2 else -INF
                master.addRow(lower, INF, len(p_indices), p_indices, p_vals)
                cscale = float(agg["cmin_d"][t]) / state.eta_scale
                idx2 = np.append(p_indices, state.eta_cols[t]).astype(np.int32)
                vals2 = np.append(np.full(len(p_indices), cscale), 1.0)
                master.addRow(cscale * demand_t, INF, len(idx2), idx2, vals2)
                continue

            lo_s = float(agg["s_lo"][t])
            hi_s = float(agg["s_hi"][t])
            ad = agg["common_ad"][t]
            if ad is not None and math.isfinite(hi_s) and math.isfinite(lo_s):
                if ad < 0:
                    hi_s = min(hi_s, ad * margin)
                elif ad > 0:
                    lo_s = max(lo_s, ad * margin)
                if lo_s > hi_s:
                    lo_s, hi_s = float(agg["s_lo"][t]), float(agg["s_hi"][t])
            scol = master.getNumCol()
            master.addCol(0.0, lo_s, hi_s, 0, [], [])
            s_cols.append(scol)

            p_items = sorted(agg["p_terms"][t].items())
            row_idx = [state.p_index[t][g] for g, _ in p_items if g in state.p_index[t]]
            row_val = [float(a) for g, a in p_items if g in state.p_index[t]]
            row_idx.append(scol)
            row_val.append(1.0)
            rhs_val = float(agg["rhs"][t])
            master.addRow(
                rhs_val,
                rhs_val,
                len(row_idx),
                np.asarray(row_idx, dtype=np.int32),
                np.asarray(row_val, dtype=np.float64),
            )

            if ad is not None and abs(ad) > 1e-12 and agg["all_d_nonneg"][t]:
                ratio = float(agg["cmin_d"][t]) / (ad * state.eta_scale)
                master.addRow(
                    0.0,
                    INF,
                    2,
                    np.asarray([state.eta_cols[t], scol], dtype=np.int32),
                    np.asarray([1.0, -ratio], dtype=np.float64),
                )
        print(
            f"setup complete T={state.T} G={state.G} master_cols={state.master_nm} "
            f"rem={state.remaining():.1f}",
            flush=True,
        )

        init_lim = min(80.0, max(20.0, state.remaining() - 180.0))
        sol, _ = state.run_mip(init_lim, 0.01, 0, 0.05)
        if sol is None:
            init_lim = min(150.0, max(20.0, state.remaining() - 120.0))
            sol, _ = state.run_mip(init_lim, 0.02, 0, 0.05)
        if sol is None:
            raise RuntimeError("No feasible master solution")
        sol = state.run_fixed_benders(sol, max_iters=10, reserve=35.0)

        round_specs = [
            (140.0, 0.0020, 0, 0.05, False),
            (180.0, 0.0012, 1, 0.10, False),
            (240.0, 0.0008, 2, 0.15, True),
            (300.0, 0.0005, 3, 0.15, True),
            (360.0, 0.0003, 4, 0.20, True),
            (420.0, 0.0002, 5, 0.20, True),
            (480.0, 0.0001, 6, 0.20, True),
            (540.0, 0.00005, 7, 0.20, True),
        ]
        reserve = 20.0
        ridx = 0
        while state.remaining() > 55.0:
            avail = state.remaining() - reserve - 20.0
            if avail < 20.0:
                break
            if ridx < len(round_specs):
                target, gap, seed, heur, extra_heur = round_specs[ridx]
            else:
                target = 540.0
                gap = 0.00005
                seed = ridx + 3
                heur = 0.20
                extra_heur = True
            tlim = min(target, avail)
            state.unfix_commitment()
            state.set_warm_start(sol)
            new_sol, lower_bound = state.run_mip(tlim, gap, seed, heur, extra_heur)
            if new_sol is not None:
                sol = new_sol
                sol = state.run_fixed_benders(sol, max_iters=8, reserve=15.0)
                if math.isfinite(lower_bound) and state.best_true < math.inf:
                    rel_gap = (state.best_true - lower_bound) / max(1.0, abs(state.best_true))
                    if rel_gap <= 0.00005 and rel_gap >= 0.0:
                        print(f"early stop rel_gap={rel_gap:.6f}", flush=True)
                        break
            ridx += 1
            if state.remaining() < 55.0:
                break

        if state.best_master is None:
            if sol is not None and state.remaining() > 10.0:
                state.set_fixed_commitment(sol)
                master.run()
                if master.getSolution().value_valid:
                    cur = np.asarray(master.getSolution().col_value, dtype=np.float64)
                    res = state.evaluate_network(cur, add_cuts=False, store_solutions=True)
                    if res is not None:
                        state.record_solution(cur, res[0], res[3])
        print(f"finished best={state.best_true:.6f} rem={state.remaining():.1f}", flush=True)
    finally:
        if tmp_dir_obj is not None:
            tmp_dir_obj.cleanup()


if __name__ == "__main__":
    main()
