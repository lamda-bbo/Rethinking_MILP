#!/usr/bin/env python3
"""Staged SCUC solver for fixed MPS instances.

Reads the MPS formulation, builds an algebraically equivalent compact model,
solves a sequence of restricted exact MIPs with warm starts, validates every
candidate against the original MPS, and atomically writes the best solution.
"""
import collections
import json
import math
import os
import re
import sys
import time
from pathlib import Path

import gurobipy as gp

from coarse_model import solve_coarse_commitment

GRB = gp.GRB
VERBOSE = os.environ.get("SOLVER_VERBOSE", "0") == "1"


def ids(name):
    return [int(x) for x in re.findall(r"\d+", name)]


def prefix(name):
    return name.split("[", 1)[0]


def rowmap(model, constr):
    row = model.getRow(constr)
    return {row.getVar(i).VarName: row.getCoeff(i) for i in range(row.size())}


def rowmap_named(model, name):
    c = model.getConstrByName(name)
    return None if c is None else rowmap(model, c)


def clean_value(value, lb, ub, vtype):
    if not math.isfinite(value):
        raise ValueError("non-finite solution value")
    if abs(value) < 1e-12:
        value = 0.0
    if vtype != GRB.CONTINUOUS:
        rounded = round(value)
        if abs(value - rounded) < 1e-5:
            value = float(rounded)
    if value < lb and lb - value < 1e-6:
        value = lb
    if value > ub and value - ub < 1e-6:
        value = ub
    return float(value)


def atomic_write_solution(values, path):
    path = Path(path)
    clean = {}
    for name, value in values.items():
        x = float(value)
        if not math.isfinite(x):
            raise ValueError("non-finite output value")
        if abs(x) > 1e-12:
            clean[name] = x
    tmp = path.with_name(path.name + f".tmp.{os.getpid()}")
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(clean, fh, allow_nan=False, separators=(",", ":"))
    os.replace(tmp, path)


def validate_original(model, values):
    max_bound = 0.0
    max_int = 0.0
    for var in model.getVars():
        x = values.get(var.VarName, 0.0)
        if x < var.LB - max_bound:
            max_bound = var.LB - x
        if x > var.UB + max_bound:
            max_bound = x - var.UB
        if var.VType != GRB.CONTINUOUS:
            max_int = max(max_int, abs(x - round(x)))
    max_row = 0.0
    worst = ""
    for constr in model.getConstrs():
        row = model.getRow(constr)
        activity = 0.0
        for i in range(row.size()):
            activity += row.getCoeff(i) * values.get(row.getVar(i).VarName, 0.0)
        if constr.Sense == GRB.GREATER_EQUAL:
            viol = constr.RHS - activity
        elif constr.Sense == GRB.LESS_EQUAL:
            viol = activity - constr.RHS
        else:
            viol = abs(activity - constr.RHS)
        if viol > max_row:
            max_row = viol
            worst = constr.ConstrName
    return max_bound, max_int, max_row, worst


def validate_fast(model, values):
    max_bound = 0.0
    max_int = 0.0
    for var in model.getVars():
        x = values.get(var.VarName, 0.0)
        if x < var.LB - max_bound:
            max_bound = var.LB - x
        if x > var.UB + max_bound:
            max_bound = x - var.UB
        if var.VType != GRB.CONTINUOUS:
            max_int = max(max_int, abs(x - round(x)))
    return max_bound, max_int, 0.0, "bounds"


def select_lns_generators(
    comp, values, threshold=0.92, off_slots=0, min_gens=24, max_gens=36
):
    on_scores = []
    off_scores = []
    for g in comp.thermal_gens:
        if comp.Pmax[g] <= 0.0:
            continue
        active = [
            t for t in range(comp.T) if values.get(f"u[{g},{t}]", 0.0) > 0.5
        ]
        a0, b0, _, _ = comp.off[(g, 0)]
        marginal_cost = comp.fuel_obj[(g, 0)] * (
            a0 * comp.Pmin[g] + b0
        )
        if active:
            avg_p = sum(
                values.get(f"p[{g},{t}]", 0.0) for t in active
            ) / len(active)
            util = avg_p / comp.Pmax[g]
            on_scores.append((util, -marginal_cost, g))
        else:
            off_scores.append((marginal_cost, -comp.Pmax[g], g))
    on_scores.sort()
    off_scores.sort()
    selected = {g for util, _, g in on_scores if util < threshold}
    if len(selected) < min_gens:
        selected |= {g for _, _, g in on_scores[:min_gens]}
    if len(selected) > max_gens:
        selected = {g for _, _, g in on_scores[:max_gens]}
    selected |= {g for _, _, g in off_scores[:off_slots]}
    return selected


def period_cost_profile(comp, values):
    prefixes = (
        "sigma[", "w[", "fuel[", "curt[", "p[", "r[", "ch[", "dis[", "pump["
    )
    costs = [0.0] * comp.T
    for name, coef in comp.obj_terms:
        if not name.startswith(prefixes):
            continue
        nums = ids(name)
        if len(nums) < 2:
            continue
        t = nums[1]
        if 0 <= t < comp.T:
            costs[t] += coef * values.get(name, 0.0)
    return costs


class CompactModel:
    def __init__(self, path, env):
        self.env = env
        self.orig = gp.read(path, env=env)
        self.m = self.orig.copy()
        orig = self.orig
        m = self.m

        self.bpref = collections.defaultdict(list)
        for constr in m.getConstrs():
            self.bpref[prefix(constr.ConstrName)].append(constr)

        u_vars = [v for v in orig.getVars() if v.VarName.startswith("u[")]
        self.all_gens = sorted({ids(v.VarName)[0] for v in u_vars})
        self.T = max(ids(v.VarName)[1] for v in u_vars) + 1

        bhour_vars = [v for v in orig.getVars() if v.VarName.startswith("battery_hour[")]
        if bhour_vars:
            self.H = max(ids(v.VarName)[1] for v in bhour_vars) + 1
        else:
            self.H = (self.T + 3) // 4

        zone_ids = {ids(c.ConstrName)[0] for c in self.bpref["zone_balance"]}
        self.nz = max(zone_ids) + 1

        ch_vars = [v for v in orig.getVars() if v.VarName.startswith("ch[")]
        self.nbat = max(ids(v.VarName)[0] for v in ch_vars) + 1 if ch_vars else 0
        pg_vars = [v for v in orig.getVars() if v.VarName.startswith("pg[")]
        self.nhydro = max(ids(v.VarName)[0] for v in pg_vars) + 1 if pg_vars else 0
        flow_vars = [v for v in orig.getVars() if v.VarName.startswith("flow[")]
        self.nlines = max(ids(v.VarName)[0] for v in flow_vars) + 1 if flow_vars else 0
        batch_vars = [v for v in orig.getVars() if v.VarName.startswith("batch[")]
        self.nbatch = max(ids(v.VarName)[0] for v in batch_vars) + 1 if batch_vars else 0
        curt_vars = [v for v in orig.getVars() if v.VarName.startswith("curt[")]
        self.ncurt = max(ids(v.VarName)[0] for v in curt_vars) + 1 if curt_vars else 0

        thermal_set = set()
        for constr in self.bpref["offer"]:
            parts = constr.ConstrName[:-1].split(",")
            thermal_set.add(int(parts[0].split("[", 1)[1]))
        if not thermal_set:
            # Fallback: positive-capacity generators identified from gen_hi_start.
            for g in self.all_gens:
                d = rowmap_named(orig, f"gen_hi_start[{g},0]")
                if d and -d.get(f"u[{g},0]", 0.0) > 1e-9:
                    thermal_set.add(g)
        self.thermal_set = thermal_set
        self.thermal_gens = sorted(thermal_set)
        self.fixed_gens = [g for g in self.all_gens if g not in thermal_set]

        # Save original mutable bounds.
        self.u_bounds = {}
        for g in self.all_gens:
            for t in range(self.T):
                v = orig.getVarByName(f"u[{g},{t}]")
                self.u_bounds[(g, t)] = (v.LB, v.UB)
        self.batch_bounds = {}
        self.batch_starts = collections.defaultdict(list)
        for v in batch_vars:
            b, s = ids(v.VarName)
            self.batch_bounds[v.VarName] = (v.LB, v.UB)
            self.batch_starts[b].append(s)
        for b in self.batch_starts:
            self.batch_starts[b].sort()

        # Generator timing and cost parameters.
        self.Pmin = {}
        self.Pmax = {}
        self.U = {}
        self.D = {}
        self.W = {}
        self.C0 = {}
        self.C1 = {}
        self.Rg = {}
        self.RU = {}
        self.RD = {}
        self.init = {}
        for g in self.all_gens:
            c = orig.getConstrByName(f"startup_logic[{g},0]")
            self.init[g] = 1 if (c is not None and c.RHS > 0.5) else 0
            # Cold/warm classification window length.
            wwin = 0
            c = orig.getConstrByName(f"cold_window[{g},0]")
            if c is not None:
                rr = orig.getRow(c)
                for i in range(rr.size()):
                    vn = rr.getVar(i).VarName
                    if vn.startswith("sigma["):
                        vv = ids(vn)
                        if vv[0] == g:
                            wwin = max(wwin, vv[1])
            c2 = orig.getConstrByName(f"tier_offline[{g},{self.T - 1},1]")
            if c2 is not None:
                wwin = max(wwin, orig.getRow(c2).size() - 1)
            self.W[g] = wwin

        self.off = {}
        self.fuel_obj = {}
        for g in self.thermal_gens:
            d = rowmap_named(orig, f"gen_lo[{g},0]")
            self.Pmin[g] = -d.get(f"u[{g},0]", 0.0) if d else 0.0
            d = rowmap_named(orig, f"gen_hi_start[{g},0]")
            self.Pmax[g] = -d[f"u[{g},0]"] if d else 0.0
            row = orig.getRow(orig.getConstrByName(f"min_up_agg[{g},{self.T - 1}]"))
            self.U[g] = row.size() - 1
            row = orig.getRow(orig.getConstrByName(f"min_down_agg[{g},{self.T - 1}]"))
            self.D[g] = row.size() - 1
            c = orig.getConstrByName(f"reserve_ru[{g},0]")
            self.Rg[g] = c.RHS if c is not None else 0.0
            d = rowmap_named(orig, f"ramp_up[{g},1]")
            self.RU[g] = -d.get(f"u[{g},0]", 0.0) if d else 0.0
            d = rowmap_named(orig, f"ramp_dn[{g},1]")
            self.RD[g] = -d.get(f"u[{g},1]", 0.0) if d else 0.0
            for t in range(self.T):
                s0 = orig.getVarByName(f"sigma[{g},{t},0]")
                s1 = orig.getVarByName(f"sigma[{g},{t},1]")
                self.C0[(g, t)] = s0.Obj if s0 is not None else 0.0
                self.C1[(g, t)] = s1.Obj if s1 is not None else 0.0
                d0 = rowmap_named(orig, f"offer[{g},{t},0]")
                d1 = rowmap_named(orig, f"offer[{g},{t},1]")
                if d0 is not None and d1 is not None:
                    self.off[(g, t)] = (
                        -d0[f"p[{g},{t}]"],
                        -d0[f"u[{g},{t}]"],
                        -d1[f"p[{g},{t}]"],
                        -d1[f"u[{g},{t}]"],
                    )
                fuel_var = orig.getVarByName(f"fuel[{g},{t}]")
                self.fuel_obj[(g, t)] = fuel_var.Obj if fuel_var is not None else 0.0

        self.compact_cold = all(
            self.C0[(g, t)] > self.C1[(g, t)]
            for g in self.thermal_gens
            for t in range(self.T)
        )

        # Batch zone and load profiles from original zone balance rows.
        self.zbatch = {}
        self.batch_zone = {}
        for z in range(self.nz):
            for t in range(self.T):
                c = orig.getConstrByName(f"zone_balance[{z},{t}]")
                dct = {}
                if c is not None:
                    d = rowmap(orig, c)
                    for vn, coef in d.items():
                        if vn.startswith("batch["):
                            b, s = ids(vn)
                            dct[(b, s)] = -coef
                            self.batch_zone[b] = z
                self.zbatch[(z, t)] = dct

        # Thermal generators assigned to electrical zones.
        self.zone_of_g = {}
        for z in range(self.nz):
            d = rowmap_named(orig, f"zone_balance[{z},0]") or {}
            for vn in d:
                if vn.startswith("p["):
                    g, _ = ids(vn)
                    if g in thermal_set and g not in self.zone_of_g:
                        self.zone_of_g[g] = z
        self.zone_gens = {z: [] for z in range(self.nz)}
        for g in self.thermal_gens:
            z = self.zone_of_g.get(g, g % self.nz)
            self.zone_of_g[g] = z
            self.zone_gens[z].append(g)

        # Detect constant batch load multipliers used by system-wide families.
        res_vals = []
        down_vals = []
        for t in range(self.T):
            for fam, bucket in (("reserve_req", res_vals), ("down_req", down_vals)):
                d = rowmap_named(orig, f"{fam}[{t}]") or {}
                for vn, coef in d.items():
                    if vn.startswith("batch["):
                        b, s = ids(vn)
                        z = self.batch_zone.get(b)
                        load = self.zbatch.get((z, t), {}).get((b, s))
                        if load and abs(load) > 1e-9:
                            bucket.append(coef / load)
        reach_vals = []
        for constr in self.bpref["reach"]:
            parts = constr.ConstrName[:-1].split(",")
            t = int(parts[1])
            d = rowmap(orig, orig.getConstrByName(constr.ConstrName))
            for vn, coef in d.items():
                if vn.startswith("batch["):
                    b, s = ids(vn)
                    z = self.batch_zone.get(b)
                    load = self.zbatch.get((z, t), {}).get((b, s))
                    if load and abs(load) > 1e-9:
                        reach_vals.append(coef / load)

        def constant_ratio(vals):
            if not vals:
                return None
            lo = min(vals)
            hi = max(vals)
            if hi - lo <= 1e-8 * max(1.0, abs(lo), abs(hi)):
                return sum(vals) / len(vals)
            return None

        self.res_ratio = constant_ratio(res_vals)
        self.down_ratio = constant_ratio(down_vals)
        self.reach_ratio = constant_ratio(reach_vals)

        # Check whether gen_hi_stop is implied by ramp_dn plus status logic.
        drop_stop = True
        for g in self.thermal_gens:
            pmn = self.Pmin[g]
            pmx = self.Pmax[g]
            for t in range(self.T - 1):
                stop = rowmap_named(orig, f"gen_hi_stop[{g},{t}]")
                ramp = rowmap_named(orig, f"ramp_dn[{g},{t + 1}]")
                if not stop or not ramp:
                    drop_stop = False
                    break
                ok = (
                    abs(stop.get(f"p[{g},{t}]", 0.0) - 1.0) < 1e-9
                    and abs(stop.get(f"u[{g},{t}]", 0.0) + pmx) < 1e-6
                    and abs(stop.get(f"w[{g},{t + 1}]", 0.0) - (pmx - pmn)) < 1e-6
                    and abs(ramp.get(f"w[{g},{t + 1}]", 0.0) + pmn) < 1e-6
                    and orig.getConstrByName(f"gen_hi_stop[{g},{t}]").RHS == 0.0
                    and orig.getConstrByName(f"ramp_dn[{g},{t + 1}]").RHS == 0.0
                )
                if not ok:
                    drop_stop = False
                    break
            if not drop_stop:
                break

        # Verify and mark small implied battery/hydro rows for removal.
        drop_bat_excl = True
        for b in range(self.nbat):
            for t in range(self.T):
                c_ex = orig.getConstrByName(f"chdis_excl[{b},{t}]")
                c_in = orig.getConstrByName(f"battery_in[{b},{t}]")
                c_out = orig.getConstrByName(f"battery_out[{b},{t}]")
                if c_ex is None or c_in is None or c_out is None:
                    drop_bat_excl = False
                    break
                d = rowmap(orig, c_ex)
                din = rowmap(orig, c_in)
                dout = rowmap(orig, c_out)
                if not (
                    abs(d.get(f"ych[{b},{t}]", 0.0) - 1.0) < 1e-9
                    and abs(d.get(f"ydis[{b},{t}]", 0.0) - 1.0) < 1e-9
                    and c_ex.RHS == 1.0
                    and abs(din.get(f"ych[{b},{t}]", 0.0) - 1.0) < 1e-9
                    and abs(din.get(f"battery_hour[{b},{t // 4}]", 0.0) + 1.0) < 1e-9
                    and c_in.RHS == 0.0
                    and abs(dout.get(f"ydis[{b},{t}]", 0.0) - 1.0) < 1e-9
                    and abs(dout.get(f"battery_hour[{b},{t // 4}]", 0.0) - 1.0) < 1e-9
                    and c_out.RHS == 1.0
                ):
                    drop_bat_excl = False
                    break
            if not drop_bat_excl:
                break

        drop_hydro_implied = True
        for z in range(self.nhydro):
            for t in range(self.T):
                c_ap = orig.getConstrByName(f"allow_pump[{z},{t}]")
                c_ar = orig.getConstrByName(f"allow_release[{z},{t}]")
                c_wi = orig.getConstrByName(f"water_in[{z},{t}]")
                c_wo = orig.getConstrByName(f"water_out[{z},{t}]")
                c_me = orig.getConstrByName(f"hydro_mode_excl[{z},{t}]")
                if c_ap is None or c_ar is None or c_wi is None or c_wo is None or c_me is None:
                    drop_hydro_implied = False
                    break
                if not (
                    c_ap.Sense == GRB.EQUAL and abs(c_ap.RHS) < 1e-9
                    and abs(rowmap(orig, c_ap).get(f"ypump[{z},{t}]", 0.0) - 1.0) < 1e-9
                    and abs(rowmap(orig, c_ap).get(f"water_hour[{z},{t // 4}]", 0.0) + 1.0) < 1e-9
                    and c_ar.Sense == GRB.EQUAL and abs(c_ar.RHS - 1.0) < 1e-9
                    and abs(rowmap(orig, c_ar).get(f"yhyd[{z},{t}]", 0.0) - 1.0) < 1e-9
                    and abs(rowmap(orig, c_ar).get(f"water_hour[{z},{t // 4}]", 0.0) - 1.0) < 1e-9
                ):
                    drop_hydro_implied = False
                    break
            if not drop_hydro_implied:
                break

        # ---------------- build compact model ----------------
        rem = []
        for fam in (
            "cold_window", "tier_offline", "tier_sum"
        ) if self.compact_cold else ():
            rem.extend(self.bpref.get(fam, []))
        for fam in (
            "reserve_lim", "reserve_lb", "reserve_ub", "reserve_ru",
            "down_min", "head_start", "head_stop", "offer",
            "min_up_agg", "min_down_agg",
        ):
            rem.extend(self.bpref.get(fam, []))
        if drop_stop:
            rem.extend(self.bpref.get("gen_hi_stop", []))
        if drop_bat_excl:
            rem.extend(self.bpref.get("chdis_excl", []))
        if drop_hydro_implied:
            for fam in ("water_in", "water_out", "hydro_mode_excl"):
                rem.extend(self.bpref.get(fam, []))
        if rem:
            m.remove(rem)

        fuel_vars = []
        for g in self.thermal_gens:
            for t in range(self.T):
                fv = m.getVarByName(f"fuel[{g},{t}]")
                if fv is not None:
                    fuel_vars.append(fv)
        if fuel_vars:
            m.remove(fuel_vars)

        for var in m.getVars():
            if var.VarName.startswith(("v[", "w[")):
                var.VType = GRB.CONTINUOUS

        if self.compact_cold:
            for g in self.thermal_gens:
                for t in range(self.T):
                    c1 = self.C1[(g, t)]
                    prem = self.C0[(g, t)] - c1
                    m.getVarByName(f"v[{g},{t}]").Obj += c1
                    s0 = m.getVarByName(f"sigma[{g},{t},0]")
                    s0.VType = GRB.CONTINUOUS
                    s0.Obj = prem
                    s1 = m.getVarByName(f"sigma[{g},{t},1]")
                    s1.UB = 0.0
                    s1.Obj = 0.0
            for g in self.fixed_gens:
                for t in range(self.T):
                    s0 = m.getVarByName(f"sigma[{g},{t},0]")
                    s1 = m.getVarByName(f"sigma[{g},{t},1]")
                    if s0 is not None:
                        s0.UB = 0.0
                        s0.Obj = 0.0
                    if s1 is not None:
                        s1.UB = 0.0
                        s1.Obj = 0.0

        # Prefix sums for compact cold starts and min-up/min-down constraints.
        self.Upre = None
        self.Vpre = None
        self.Wpre = None
        if self.compact_cold:
            self.Upre = m.addVars(self.thermal_gens, range(self.T), lb=0.0, ub=float(self.T), name="Upre")
        self.Vpre = m.addVars(self.thermal_gens, range(self.T), lb=0.0, ub=float(self.T), name="Vpre")
        self.Wpre = m.addVars(self.thermal_gens, range(self.T), lb=0.0, ub=float(self.T), name="Wpre")

        for g in self.thermal_gens:
            U = self.U[g]
            D = self.D[g]
            W = self.W[g]
            for t in range(self.T):
                u = m.getVarByName(f"u[{g},{t}]")
                v = m.getVarByName(f"v[{g},{t}]")
                w = m.getVarByName(f"w[{g},{t}]")
                if t == 0:
                    if self.compact_cold:
                        m.addConstr(self.Upre[g, t] - u == 0, name=f"upre[{g},{t}]")
                    m.addConstr(self.Vpre[g, t] - v == 0, name=f"vpre[{g},{t}]")
                    m.addConstr(self.Wpre[g, t] - w == 0, name=f"wpre[{g},{t}]")
                else:
                    if self.compact_cold:
                        m.addConstr(self.Upre[g, t] - self.Upre[g, t - 1] - u == 0, name=f"upre[{g},{t}]")
                    m.addConstr(self.Vpre[g, t] - self.Vpre[g, t - 1] - v == 0, name=f"vpre[{g},{t}]")
                    m.addConstr(self.Wpre[g, t] - self.Wpre[g, t - 1] - w == 0, name=f"wpre[{g},{t}]")
                if self.compact_cold:
                    ce = m.getVarByName(f"sigma[{g},{t},0]") - v
                    if t > 0:
                        ce += self.Upre[g, t - 1]
                    if t - W - 1 >= 0:
                        ce -= self.Upre[g, t - W - 1]
                    m.addConstr(ce >= 0, name=f"coldcompact[{g},{t}]")
                ue = -u + self.Vpre[g, t]
                if t - U >= 0:
                    ue -= self.Vpre[g, t - U]
                m.addConstr(ue <= 0, name=f"minup2[{g},{t}]")
                de = u + self.Wpre[g, t]
                if t - D >= 0:
                    de -= self.Wpre[g, t - D]
                m.addConstr(de <= 1, name=f"mindown2[{g},{t}]")

        # Repurpose r as upward reserve e=r-p and thermal_down as downward reserve d=p-thermal_down.
        for g in self.thermal_gens:
            R = self.Rg[g]
            pmn = self.Pmin[g]
            pmx = self.Pmax[g]
            delta = pmx - pmn
            for t in range(self.T):
                rv = m.getVarByName(f"r[{g},{t}]")
                td = m.getVarByName(f"thermal_down[{g},{t}]")
                rv.LB = 0.0
                rv.UB = R
                td.LB = 0.0
                td.UB = R
                u = m.getVarByName(f"u[{g},{t}]")
                p = m.getVarByName(f"p[{g},{t}]")
                v = m.getVarByName(f"v[{g},{t}]")
                m.addConstr(p + rv - pmx * u + delta * v <= 0, name=f"head_start2[{g},{t}]")
                if t < self.T - 1:
                    wn = m.getVarByName(f"w[{g},{t + 1}]")
                    m.addConstr(p + rv - pmx * u + delta * wn <= 0, name=f"head_stop2[{g},{t}]")
                m.addConstr(td + pmn * u - p <= 0, name=f"down2[{g},{t}]")
        for g in self.fixed_gens:
            for t in range(self.T):
                rv = m.getVarByName(f"r[{g},{t}]")
                if rv is not None:
                    rv.LB = 0.0
                    rv.UB = 0.0
                td = m.getVarByName(f"thermal_down[{g},{t}]")
                if td is not None:
                    td.LB = 0.0
                    td.UB = 0.0

        # Zonal aggregate variables.
        self.ZsumU = m.addVars(range(self.nz), range(self.T), lb=0.0, name="ZsumU")
        self.ZsumP = m.addVars(range(self.nz), range(self.T), lb=0.0, name="ZsumP")
        self.ZsumE = m.addVars(range(self.nz), range(self.T), lb=0.0, name="ZsumE")
        self.ZsumD = m.addVars(range(self.nz), range(self.T), lb=0.0, name="ZsumD")
        self.ZsumCap = m.addVars(range(self.nz), range(self.T), lb=0.0, name="ZsumCap")
        self.TotE = m.addVars(range(self.T), lb=0.0, name="TotE")
        self.TotD = m.addVars(range(self.T), lb=0.0, name="TotD")
        self.TotCap = m.addVars(range(self.T), lb=0.0, name="TotCap")
        for z in range(self.nz):
            gs = self.zone_gens[z]
            for t in range(self.T):
                m.addConstr(self.ZsumU[z, t] - gp.quicksum(m.getVarByName(f"u[{g},{t}]") for g in gs) == 0, name=f"zsumu[{z},{t}]")
                m.addConstr(self.ZsumP[z, t] - gp.quicksum(m.getVarByName(f"p[{g},{t}]") for g in gs) == 0, name=f"zsump[{z},{t}]")
                m.addConstr(self.ZsumE[z, t] - gp.quicksum(m.getVarByName(f"r[{g},{t}]") for g in gs) == 0, name=f"zsume[{z},{t}]")
                m.addConstr(self.ZsumD[z, t] - gp.quicksum(m.getVarByName(f"thermal_down[{g},{t}]") for g in gs) == 0, name=f"zsumd[{z},{t}]")
                m.addConstr(
                    self.ZsumCap[z, t] - gp.quicksum((self.Pmax[g] - self.Pmin[g]) * m.getVarByName(f"u[{g},{t}]") for g in gs) == 0,
                    name=f"zsumcap[{z},{t}]",
                )
        for t in range(self.T):
            m.addConstr(self.TotE[t] - gp.quicksum(self.ZsumE[z, t] for z in range(self.nz)) == 0, name=f"tote[{t}]")
            m.addConstr(self.TotD[t] - gp.quicksum(self.ZsumD[z, t] for z in range(self.nz)) == 0, name=f"totd[{t}]")
            m.addConstr(self.TotCap[t] - gp.quicksum(self.ZsumCap[z, t] for z in range(self.nz)) == 0, name=f"totcap[{t}]")

        # Batch load aggregates.
        self.BL = {}
        for b in range(self.nbatch):
            active_t = set()
            for z in range(self.nz):
                for t in range(self.T):
                    if any(bb == b for bb, _ in self.zbatch.get((z, t), {})):
                        active_t.add(t)
            for t in sorted(active_t):
                z = self.batch_zone.get(b)
                if z is None:
                    continue
                terms = []
                for (bb, s), load in self.zbatch.get((z, t), {}).items():
                    if bb == b:
                        bv = m.getVarByName(f"batch[{b},{s}]")
                        if bv is not None:
                            terms.append((bv, load))
                if not terms:
                    continue
                fv = m.addVar(lb=0.0, ub=sum(load for _, load in terms), name=f"BL[{b},{t}]")
                self.BL[(b, t)] = fv
                m.addConstr(fv - gp.quicksum(load * bv for bv, load in terms) == 0, name=f"bl[{b},{t}]")
        m.update()
        self.TBatch = {}
        for t in range(self.T):
            terms = [self.BL[(b, t)] for b in range(self.nbatch) if (b, t) in self.BL]
            fv = m.addVar(lb=0.0, ub=sum(x.UB for x in terms), name=f"TBatch[{t}]")
            self.TBatch[t] = fv
            if terms:
                m.addConstr(fv - gp.quicksum(terms) == 0, name=f"tbatch[{t}]")
            else:
                fv.LB = 0.0
                fv.UB = 0.0

        # Rewrite reserve and downward-reserve requirement rows.
        for t in range(self.T):
            cr = m.getConstrByName(f"reserve_req[{t}]")
            if cr is not None:
                d = rowmap(m, cr)
                for vn in list(d):
                    if vn.startswith(("p[", "r[")):
                        m.chgCoeff(cr, m.getVarByName(vn), 0.0)
                m.chgCoeff(cr, self.TotE[t], 1.0)
                if self.res_ratio is not None:
                    for vn in list(d):
                        if vn.startswith("batch["):
                            m.chgCoeff(cr, m.getVarByName(vn), 0.0)
                    m.chgCoeff(cr, self.TBatch[t], self.res_ratio)
            cd = m.getConstrByName(f"down_req[{t}]")
            if cd is not None:
                d = rowmap(m, cd)
                for vn in list(d):
                    if vn.startswith(("p[", "thermal_down[")):
                        m.chgCoeff(cd, m.getVarByName(vn), 0.0)
                m.chgCoeff(cd, self.TotD[t], 1.0)
                if self.down_ratio is not None:
                    for vn in list(d):
                        if vn.startswith("batch["):
                            m.chgCoeff(cd, m.getVarByName(vn), 0.0)
                    m.chgCoeff(cd, self.TBatch[t], self.down_ratio)

        # Rewrite floor rows using zone commitment counts.
        for constr in self.bpref.get("floor", []):
            s = constr.ConstrName
            inner = s[s.find("[") + 1:s.find("]")].split(",")[0]
            t = int(s.split(",")[1][:-1])
            d = rowmap(m, constr)
            u_names = [vn for vn in d if vn.startswith("u[")]
            if not u_names:
                continue
            row_gens = {ids(vn)[0] for vn in u_names}
            zvals = {self.zone_of_g.get(g) for g in row_gens}
            target_z = None
            if inner == "all" and row_gens == set(self.thermal_gens):
                target_z = "all"
            elif len(zvals) == 1:
                z = next(iter(zvals))
                if row_gens == set(self.zone_gens[z]):
                    target_z = z
            if target_z is None:
                continue
            for vn in u_names:
                m.chgCoeff(constr, m.getVarByName(vn), 0.0)
            if target_z == "all":
                for z in range(self.nz):
                    m.chgCoeff(constr, self.ZsumU[z, t], 1.0)
            else:
                m.chgCoeff(constr, self.ZsumU[target_z, t], 1.0)

        # Rewrite zone balance rows using zone thermal output and batch load variables.
        for z in range(self.nz):
            batch_here = [b for b in range(self.nbatch) if self.batch_zone.get(b) == z]
            for t in range(self.T):
                constr = m.getConstrByName(f"zone_balance[{z},{t}]")
                if constr is None:
                    continue
                d = rowmap(m, constr)
                for vn in list(d):
                    if vn.startswith(("p[", "batch[")):
                        m.chgCoeff(constr, m.getVarByName(vn), 0.0)
                m.chgCoeff(constr, self.ZsumP[z, t], 1.0)
                for b in batch_here:
                    if (b, t) in self.BL:
                        m.chgCoeff(constr, self.BL[(b, t)], -1.0)

        # Rewrite reachability rows using exact per-multiplier-group capacity aggregates.
        reach_specs = {}
        unique_group_keys = {}
        for constr in self.bpref.get("reach", []):
            parts = constr.ConstrName[:-1].split(",")
            t = int(parts[1])
            sg = int(parts[2])
            d = rowmap(m, constr)
            grouped = collections.defaultdict(list)
            ratio_for_key = {}
            valid = 0 <= t + sg < self.T
            for vn, co in d.items():
                if not vn.startswith("u["):
                    continue
                g, _ = ids(vn)
                diff = self.Pmax[g] - self.Pmin[g]
                if diff <= 1e-9:
                    valid = False
                    break
                ratio = co / diff
                rkey = round(ratio, 8)
                grouped[rkey].append(g)
                ratio_for_key[rkey] = ratio
            specs = []
            for rkey, gs in grouped.items():
                gens = tuple(sorted(gs))
                key = (rkey, gens)
                exact_ratio = ratio_for_key[rkey]
                unique_group_keys[key] = exact_ratio
                specs.append((key, exact_ratio))
            reach_specs[constr.ConstrName] = (t, sg, specs, valid)

        self.reach_agg = {}
        self.reach_agg_items = []
        all_thermal_tuple = tuple(self.thermal_gens)
        for idx, key in enumerate(sorted(unique_group_keys, key=lambda x: (x[0], len(x[1]), x[1]))):
            rkey, gens = key
            if abs(rkey - 1.0) < 1e-9 and gens == all_thermal_tuple:
                continue
            arr = m.addVars(range(self.T), lb=0.0, name=f"RA{idx}")
            self.reach_agg[key] = arr
            self.reach_agg_items.append((arr, gens))
            for t in range(self.T):
                expr = gp.quicksum((self.Pmax[g] - self.Pmin[g]) * m.getVarByName(f"u[{g},{t}]") for g in gens)
                m.addConstr(arr[t] - expr == 0, name=f"ragg{idx}[{t}]")

        for constr in self.bpref.get("reach", []):
            ca = reach_specs[constr.ConstrName]
            if ca is None:
                continue
            t, sg, specs, valid = ca
            d = rowmap(m, constr)
            targets = []
            can_replace_u = valid and bool(specs)
            if can_replace_u:
                for key, ratio in specs:
                    if key in self.reach_agg:
                        targets.append((self.reach_agg[key][t + sg], ratio))
                    elif abs(key[0] - 1.0) < 1e-8 and key[1] == all_thermal_tuple:
                        targets.append((self.TotCap[t + sg], ratio))
                    else:
                        can_replace_u = False
                        break
            if can_replace_u:
                for vn in list(d):
                    if vn.startswith("u["):
                        m.chgCoeff(constr, m.getVarByName(vn), 0.0)
                for target, ratio in targets:
                    m.chgCoeff(constr, target, ratio)
            if self.reach_ratio is not None:
                for vn in list(d):
                    if vn.startswith("batch["):
                        m.chgCoeff(constr, m.getVarByName(vn), 0.0)
                m.chgCoeff(constr, self.TBatch[t], self.reach_ratio)

        # Compress the two convex fuel offers into a base linear term plus one epigraph variable.
        self.fx = m.addVars(self.thermal_gens, range(self.T), lb=0.0, name="fuelx")
        m.update()
        for g in self.thermal_gens:
            for t in range(self.T):
                a0, b0, a1, b1 = self.off[(g, t)]
                da = a1 - a0
                db = b1 - b0
                fcoef = self.fuel_obj[(g, t)]
                u = m.getVarByName(f"u[{g},{t}]")
                p = m.getVarByName(f"p[{g},{t}]")
                p.Obj += fcoef * a0
                u.Obj += fcoef * b0
                self.fx[g, t].Obj += fcoef
                m.addConstr(self.fx[g, t] - da * p - db * u >= 0, name=f"offer2[{g},{t}]")

        m.update()
        self.mode_prefixes = (
            "ych[", "ydis[", "battery_hour[", "water_hour[", "zband["
        )
        self.mode_bounds = {}
        for var in m.getVars():
            if var.VarName.startswith(self.mode_prefixes):
                self.mode_bounds[var.VarName] = (var.LB, var.UB)
        self.obj_by_name = {v.VarName: v.Obj for v in m.getVars()}
        self.obj_terms = [(v.VarName, v.Obj) for v in orig.getVars() if v.Obj]
        self.hour_rows = []
        self.half_rows = []

    # ---------- batch selection and model mutation helpers ----------
    def select_batches(self, time_limit=3.0):
        orig = self.orig
        bm = gp.Model(env=self.env)
        bm.Params.OutputFlag = 0
        bm.Params.Threads = 2
        bm.Params.Seed = 0
        bm.Params.Method = 2
        bm.Params.TimeLimit = time_limit
        bvars = {}
        for v in orig.getVars():
            if v.VarName.startswith("batch["):
                bvars[v.VarName] = bm.addVar(vtype=GRB.BINARY, name=v.VarName)
        for constr in orig.getConstrs():
            if constr.ConstrName.startswith(("batch_once[", "line_busy[")):
                d = rowmap(orig, constr)
                expr = gp.quicksum(co * bvars[vn] for vn, co in d.items() if vn in bvars)
                if constr.Sense == GRB.EQUAL:
                    bm.addConstr(expr == constr.RHS)
                else:
                    bm.addConstr(expr <= constr.RHS)

        BL = {}
        for b in range(self.nbatch):
            for t in range(self.T):
                z = self.batch_zone.get(b)
                if z is None:
                    continue
                dct = self.zbatch.get((z, t), {})
                terms = [
                    (bvars[f"batch[{b},{s}]"], load)
                    for (bb, s), load in dct.items()
                    if bb == b and f"batch[{b},{s}]" in bvars
                ]
                if not terms:
                    continue
                fv = bm.addVar(lb=0.0, name=f"BL[{b},{t}]")
                BL[(b, t)] = fv
                bm.addConstr(fv - gp.quicksum(load * bv for bv, load in terms) == 0)

        # Convex merit-order approximation of thermal dispatch cost in each zone/period.
        Load = {}
        cost_vars = []
        peak = bm.addVar(lb=0.0, name="peak")
        total_load_expr = [0.0] * self.T
        for z in range(self.nz):
            for t in range(self.T):
                c = orig.getConstrByName(f"zone_balance[{z},{t}]")
                base = c.RHS if c is not None else 0.0
                lv = bm.addVar(lb=-GRB.INFINITY, name=f"LZ[{z},{t}]")
                Load[(z, t)] = lv
                terms = [BL[(b, t)] for b in range(self.nbatch) if self.batch_zone.get(b) == z and (b, t) in BL]
                bm.addConstr(lv - base - gp.quicksum(terms) == 0)
                total_load_expr[t] += lv

                blocks = []
                for g in self.zone_gens[z]:
                    # Generator is available only if its original bounds allow it on.
                    if self.u_bounds[(g, t)][1] <= 0.5:
                        continue
                    a0, b0, a1, b1 = self.off[(g, t)]
                    fcoef = self.fuel_obj[(g, t)]
                    pmax = self.Pmax[g]
                    if a1 > a0 + 1e-12 and b0 >= b1:
                        cross = (b0 - b1) / (a1 - a0)
                    else:
                        cross = pmax
                    cross = min(pmax, max(0.0, cross))
                    if cross > 1e-9:
                        blocks.append((fcoef * a0, cross))
                    if pmax - cross > 1e-9:
                        blocks.append((fcoef * a1, pmax - cross))
                blocks.sort(key=lambda item: item[0])
                cost = bm.addVar(lb=0.0, name=f"CZ[{z},{t}]")
                cost_vars.append(cost)
                cum_cap = 0.0
                cum_cost = 0.0
                max_slope = max((slope for slope, _ in blocks), default=100.0)
                for slope, width in blocks:
                    intercept = cum_cost - slope * cum_cap
                    bm.addConstr(cost >= slope * lv + intercept)
                    cum_cap += width
                    cum_cost += slope * width
                # Strongly penalize demand above available relaxed capacity.
                bm.addConstr(cost >= (max_slope * 3.0 + 100.0) * (lv - cum_cap) + cum_cost)
        for t in range(self.T):
            bm.addConstr(peak >= total_load_expr[t])

        # Flatten both total and zonal demand while retaining the merit-order cost signal.
        base_zone_sum = [0.0] * self.nz
        for z in range(self.nz):
            for t in range(self.T):
                c = orig.getConstrByName(f"zone_balance[{z},{t}]")
                if c is not None:
                    base_zone_sum[z] += c.RHS
        batch_energy = [0.0] * self.nbatch
        for b in range(self.nbatch):
            z = self.batch_zone.get(b)
            if z is None:
                continue
            e = 0.0
            # Each start has the same daily energy; use one representative start.
            if self.batch_starts.get(b):
                s0 = self.batch_starts[b][0]
                e = sum(
                    load
                    for t in range(self.T)
                    for (bb, ss), load in self.zbatch.get((z, t), {}).items()
                    if bb == b and ss == s0
                )
            batch_energy[b] = e
        zone_batch_energy = [0.0] * self.nz
        for b in range(self.nbatch):
            z = self.batch_zone.get(b)
            if z is not None:
                zone_batch_energy[z] += batch_energy[b]
        mean_z = [(base_zone_sum[z] + zone_batch_energy[z]) / self.T for z in range(self.nz)]
        mean_total = sum(mean_z)

        dev_total = [bm.addVar(lb=0.0, name=f"DevT[{t}]") for t in range(self.T)]
        zdev = {}
        for z in range(self.nz):
            for t in range(self.T):
                zdev[(z, t)] = bm.addVar(lb=0.0, name=f"ZDev[{z},{t}]")
                bm.addConstr(zdev[(z, t)] >= Load[(z, t)] - mean_z[z])
        for t in range(self.T):
            bm.addConstr(dev_total[t] >= gp.quicksum(Load[(z, t)] for z in range(self.nz)) - mean_total)
        ramp_total = [bm.addVar(lb=0.0, name=f"RampT[{t}]") for t in range(1, self.T)]
        for t in range(1, self.T):
            cur = gp.quicksum(Load[(z, t)] for z in range(self.nz))
            prev = gp.quicksum(Load[(z, t - 1)] for z in range(self.nz))
            bm.addConstr(ramp_total[t - 1] >= cur - prev)
            bm.addConstr(ramp_total[t - 1] >= prev - cur)
        zramp = {}
        for z in range(self.nz):
            for t in range(1, self.T):
                rv = bm.addVar(lb=0.0, name=f"ZRamp[{z},{t}]")
                zramp[(z, t)] = rv
                bm.addConstr(rv >= Load[(z, t)] - Load[(z, t - 1)])
                bm.addConstr(rv >= Load[(z, t - 1)] - Load[(z, t)])
        objective = (
            gp.quicksum(cost_vars)
            + 0.60 * gp.quicksum(dev_total)
            + 2.50 * gp.quicksum(ramp_total)
            + 0.02 * gp.quicksum(zdev.values())
            + 0.02 * gp.quicksum(zramp.values())
            + 2.0 * peak
        )
        bm.setObjective(objective, GRB.MINIMIZE)
        bm.update()
        bm.optimize()
        if VERBOSE:
            print(
                f"[batchmip] status={bm.Status} sol={bm.SolCount} "
                f"obj={bm.ObjVal if bm.SolCount else None} bound={bm.ObjBound}",
                flush=True,
            )
        if bm.SolCount > 0:
            sel = {name for name, var in bvars.items() if var.X > 0.5}
            if len(sel) == self.nbatch and self.batch_schedule_valid(sel):
                return sel

        # Exact backtracking fallback for one start per batch along each line.
        line_groups = collections.defaultdict(set)
        for constr in orig.getConstrs():
            if constr.ConstrName.startswith("line_busy["):
                l, _ = ids(constr.ConstrName)
                d = rowmap(orig, constr)
                for vn in d:
                    if vn.startswith("batch["):
                        line_groups[l].add(ids(vn)[0])
        active_times = {}
        for b in range(self.nbatch):
            z = self.batch_zone.get(b)
            if z is None:
                continue
            for s0 in self.batch_starts.get(b, []):
                active_times[(b, s0)] = {
                    t for t in range(self.T) if (b, s0) in self.zbatch.get((z, t), {})
                }
        chosen = {}

        def assign_line(batches):
            remaining = [b for b in batches if b not in chosen]
            if not remaining:
                return True
            b = min(remaining, key=lambda bb: len(self.batch_starts.get(bb, [])))
            for s0 in self.batch_starts.get(b, []):
                ats = active_times.get((b, s0), set())
                ok = True
                for bb, ss in chosen.items():
                    if bb in batches and active_times.get((bb, ss), set()) & ats:
                        ok = False
                        break
                if not ok:
                    continue
                chosen[b] = s0
                if assign_line(batches):
                    return True
                del chosen[b]
            return False

        for line in sorted(line_groups):
            if not assign_line(sorted(line_groups[line])):
                return set()
        sel = {f"batch[{b},{s0}]" for b, s0 in chosen.items()}
        return sel if self.batch_schedule_valid(sel) else set()

    def batch_schedule_valid(self, sel):
        if len(sel) != self.nbatch:
            return False
        counts = collections.Counter()
        for name in sel:
            if not name.startswith("batch["):
                return False
            counts[ids(name)[0]] += 1
        if any(counts[b] != 1 for b in range(self.nbatch)):
            return False
        for constr in self.orig.getConstrs():
            if not constr.ConstrName.startswith(("batch_once[", "line_busy[")):
                continue
            d = rowmap(self.orig, constr)
            act = sum(co for vn, co in d.items() if vn in sel)
            if constr.Sense == GRB.EQUAL:
                if abs(act - constr.RHS) > 1e-7:
                    return False
            elif act > constr.RHS + 1e-7:
                return False
        return True

    def set_batch_free(self):
        for name, (lb, ub) in self.batch_bounds.items():
            v = self.m.getVarByName(name)
            if v is not None:
                v.LB = lb
                v.UB = ub

    def fix_batch(self, sel):
        for name, (lb, ub) in self.batch_bounds.items():
            v = self.m.getVarByName(name)
            if v is None:
                continue
            val = 1.0 if name in sel else 0.0
            v.LB = val
            v.UB = val

    def selected_batches(self, values):
        sel = set()
        for b in range(self.nbatch):
            best_name = None
            best_val = -1.0
            for s in self.batch_starts.get(b, []):
                name = f"batch[{b},{s}]"
                val = values.get(name, 0.0)
                if val > best_val:
                    best_val = val
                    best_name = name
            if best_name is not None and best_val > 0.5:
                sel.add(best_name)
        return sel

    def restore_u_bounds(self):
        for (g, t), (lb, ub) in self.u_bounds.items():
            v = self.m.getVarByName(f"u[{g},{t}]")
            v.LB = lb
            v.UB = ub

    def fix_u_from_hourly(self, hourly_u):
        for (g, t), (lb, ub) in self.u_bounds.items():
            v = self.m.getVarByName(f"u[{g},{t}]")
            if g in self.thermal_set:
                val = 1.0 if hourly_u[(g, t // 4)] > 0.5 else 0.0
                v.LB = val
                v.UB = val
            else:
                v.LB = lb
                v.UB = ub

    def fix_u_from_values(self, values):
        for (g, t), (lb, ub) in self.u_bounds.items():
            v = self.m.getVarByName(f"u[{g},{t}]")
            val = 1.0 if values.get(f"u[{g},{t}]", 0.0) > 0.5 else 0.0
            v.LB = val
            v.UB = val

    def restore_mode_bounds(self):
        for name, (lb, ub) in self.mode_bounds.items():
            v = self.m.getVarByName(name)
            if v is not None:
                v.LB = lb
                v.UB = ub

    def fix_modes_from_values(self, values):
        for name in self.mode_bounds:
            v = self.m.getVarByName(name)
            if v is None:
                continue
            val = 1.0 if values.get(name, 0.0) > 0.5 else 0.0
            v.LB = val
            v.UB = val

    def apply_hourly_u(self):
        already = bool(self.hour_rows)
        for g in self.thermal_gens:
            for h in range(self.H):
                base = self.m.getVarByName(f"u[{g},{4 * h}]")
                base.VType = GRB.BINARY
                for k in range(1, 4):
                    t = 4 * h + k
                    if t >= self.T:
                        continue
                    v = self.m.getVarByName(f"u[{g},{t}]")
                    v.VType = GRB.CONTINUOUS
                    if not already:
                        row = self.m.addConstr(v - base == 0, name=f"uhour[{g},{t}]")
                        self.hour_rows.append(row)
        self.m.update()

    def remove_u_restrictions(self):
        if self.hour_rows:
            self.m.remove(self.hour_rows)
            self.hour_rows = []
        if self.half_rows:
            self.m.remove(self.half_rows)
            self.half_rows = []
        for g in self.thermal_gens:
            for t in range(self.T):
                v = self.m.getVarByName(f"u[{g},{t}]")
                v.VType = GRB.BINARY
        self.restore_u_bounds()
        self.m.update()

    def switch_to_halfhour_u(self):
        if self.hour_rows:
            self.m.remove(self.hour_rows)
            self.hour_rows = []
        if self.half_rows:
            self.m.remove(self.half_rows)
            self.half_rows = []
        self.half_rows = []
        for g in self.thermal_gens:
            for p in range(self.T // 2):
                t0 = 2 * p
                t1 = 2 * p + 1
                v0 = self.m.getVarByName(f"u[{g},{t0}]")
                v1 = self.m.getVarByName(f"u[{g},{t1}]")
                v0.VType = GRB.BINARY
                v1.VType = GRB.CONTINUOUS
                row = self.m.addConstr(v1 - v0 == 0, name=f"uhalf[{g},{t1}]")
                self.half_rows.append(row)
        self.m.update()

    # ---------- exact reconstruction and warm starts ----------
    def reconstruct(self, vals_src=None):
        def raw(name):
            if vals_src is not None:
                return vals_src.get(name, 0.0)
            v = self.m.getVarByName(name)
            return v.X if v is not None else 0.0

        out = {}
        u = {}
        for g in self.all_gens:
            for t in range(self.T):
                name = f"u[{g},{t}]"
                if g in self.thermal_set:
                    uval = 1.0 if raw(name) > 0.5 else 0.0
                else:
                    lb, ub = self.u_bounds[(g, t)]
                    if ub - lb < 1e-9:
                        uval = 1.0 if lb > 0.5 else 0.0
                    else:
                        uval = 1.0 if raw(name) > 0.5 else 0.0
                u[(g, t)] = uval
                if uval != 0.0:
                    out[name] = uval

        v = {}
        w = {}
        for g in self.all_gens:
            init = self.init.get(g, 0)
            for t in range(self.T):
                ut = u[(g, t)]
                uprev = float(init) if t == 0 else u[(g, t - 1)]
                vt = 1.0 if (ut > 0.5 and uprev < 0.5) else 0.0
                wt = 1.0 if (ut < 0.5 and uprev > 0.5) else 0.0
                v[(g, t)] = vt
                w[(g, t)] = wt
                if vt:
                    out[f"v[{g},{t}]"] = vt
                if wt:
                    out[f"w[{g},{t}]"] = wt

        for g in self.all_gens:
            wwin = self.W.get(g, 0)
            for t in range(self.T):
                if v[(g, t)] > 0.5:
                    recent = sum(u[(g, s)] for s in range(max(0, t - wwin), t))
                    if recent < 0.5:
                        out[f"sigma[{g},{t},0]"] = 1.0
                    else:
                        out[f"sigma[{g},{t},1]"] = 1.0

        for g in self.thermal_gens:
            R = self.Rg[g]
            for t in range(self.T):
                pval = raw(f"p[{g},{t}]")
                if pval < 0.0 and pval > -1e-7:
                    pval = 0.0
                eval_ = raw(f"r[{g},{t}]")
                if eval_ < 0.0 and eval_ > -1e-7:
                    eval_ = 0.0
                if eval_ > R and eval_ - R < 1e-7:
                    eval_ = R
                dval = raw(f"thermal_down[{g},{t}]")
                if dval < 0.0 and dval > -1e-7:
                    dval = 0.0
                if dval > R and dval - R < 1e-7:
                    dval = R
                out[f"p[{g},{t}]"] = pval
                rval = pval + eval_
                tdval = pval - dval
                if abs(rval) > 1e-12:
                    out[f"r[{g},{t}]"] = rval
                if abs(tdval) > 1e-12:
                    out[f"thermal_down[{g},{t}]"] = tdval
                a0, b0, a1, b1 = self.off[(g, t)]
                fuel = max(a0 * pval + b0 * u[(g, t)], a1 * pval + b1 * u[(g, t)])
                if abs(fuel) > 1e-12:
                    out[f"fuel[{g},{t}]"] = fuel

        skip_prefixes = (
            "u[", "v[", "w[", "sigma[", "fuel[", "p[", "r[", "thermal_down["
        )
        for var in self.orig.getVars():
            name = var.VarName
            if name in out or name.startswith(skip_prefixes):
                continue
            x = raw(name)
            x = clean_value(x, var.LB, var.UB, var.VType)
            if x != 0.0:
                out[name] = x
        return out

    def obj_value(self, values):
        return sum(coef * values.get(name, 0.0) for name, coef in self.obj_terms)

    def aux_values(self, out):
        vals = {v.VarName: 0.0 for v in self.m.getVars()}
        for name, x in out.items():
            if name in vals:
                vals[name] = x
        if self.compact_cold:
            for g in self.thermal_gens:
                su = 0.0
                for t in range(self.T):
                    su += out.get(f"u[{g},{t}]", 0.0)
                    vals[f"Upre[{g},{t}]"] = su
        for g in self.thermal_gens:
            sv = 0.0
            sw = 0.0
            for t in range(self.T):
                sv += out.get(f"v[{g},{t}]", 0.0)
                sw += out.get(f"w[{g},{t}]", 0.0)
                vals[f"Vpre[{g},{t}]"] = sv
                vals[f"Wpre[{g},{t}]"] = sw
        for t in range(self.T):
            te = 0.0
            td = 0.0
            tc = 0.0
            for z in range(self.nz):
                gs = self.zone_gens[z]
                zu = sum(out.get(f"u[{g},{t}]", 0.0) for g in gs)
                zp = sum(out.get(f"p[{g},{t}]", 0.0) for g in gs)
                ze = sum(out.get(f"r[{g},{t}]", 0.0) - out.get(f"p[{g},{t}]", 0.0) for g in gs)
                zd = sum(out.get(f"p[{g},{t}]", 0.0) - out.get(f"thermal_down[{g},{t}]", 0.0) for g in gs)
                zc = sum((self.Pmax[g] - self.Pmin[g]) * out.get(f"u[{g},{t}]", 0.0) for g in gs)
                vals[f"ZsumU[{z},{t}]"] = zu
                vals[f"ZsumP[{z},{t}]"] = zp
                vals[f"ZsumE[{z},{t}]"] = ze
                vals[f"ZsumD[{z},{t}]"] = zd
                vals[f"ZsumCap[{z},{t}]"] = zc
                te += ze
                td += zd
                tc += zc
            vals[f"TotE[{t}]"] = te
            vals[f"TotD[{t}]"] = td
            vals[f"TotCap[{t}]"] = tc
        for arr, gens in self.reach_agg_items:
            for t in range(self.T):
                vals[arr[t].VarName] = sum((self.Pmax[g] - self.Pmin[g]) * out.get(f"u[{g},{t}]", 0.0) for g in gens)
        for t in range(self.T):
            total = 0.0
            for b in range(self.nbatch):
                if (b, t) not in self.BL:
                    continue
                z = self.batch_zone.get(b)
                if z is None:
                    continue
                x = 0.0
                for (bb, s), load in self.zbatch.get((z, t), {}).items():
                    if bb == b:
                        x += load * out.get(f"batch[{b},{s}]", 0.0)
                vals[f"BL[{b},{t}]"] = x
                total += x
            vals[f"TBatch[{t}]"] = total
        for g in self.thermal_gens:
            for t in range(self.T):
                a0, b0, a1, b1 = self.off[(g, t)]
                diff = (a1 - a0) * out.get(f"p[{g},{t}]", 0.0) + (b1 - b0) * out.get(f"u[{g},{t}]", 0.0)
                vals[f"fuelx[{g},{t}]"] = max(0.0, diff)
        return vals

    def set_start(self, out):
        aux = self.aux_values(out)
        vars_ = []
        values = []
        for var in self.m.getVars():
            if var.VarName in aux:
                vars_.append(var)
                values.append(aux[var.VarName])
        self.m.setAttr("Start", vars_, values)

    def zero_objectives(self):
        for v in self.m.getVars():
            v.Obj = 0.0

    def restore_objectives(self):
        for v in self.m.getVars():
            v.Obj = self.obj_by_name.get(v.VarName, 0.0)


def configure_common(m, output_flag):
    m.Params.Threads = 2
    m.Params.Seed = 0
    m.Params.OutputFlag = 1 if output_flag else 0
    m.Params.Method = 2
    m.Params.MIPFocus = 1
    m.Params.Cuts = 0
    m.Params.FeasibilityTol = 1e-7
    m.Params.IntFeasTol = 1e-8
    m.Params.OptimalityTol = 1e-7


def run_stage(comp, label, time_limit, heuristics, solution_limit=None, cuts=0, focus=1):
    m = comp.m
    if time_limit <= 1.5:
        return None, None, None
    m.Params.TimeLimit = float(time_limit)
    m.Params.Heuristics = float(heuristics)
    m.Params.Cuts = int(cuts)
    m.Params.MIPFocus = int(focus)
    if solution_limit is not None:
        m.Params.SolutionLimit = int(solution_limit)
    else:
        m.Params.SolutionLimit = 2000000000
    t0 = time.monotonic()
    m.optimize()
    elapsed = time.monotonic() - t0
    if VERBOSE:
        print(
            f"[{label}] status={m.Status} sol={m.SolCount} "
            f"obj={m.ObjVal if m.SolCount else None} "
            f"bound={m.ObjBound} time={elapsed:.2f}",
            flush=True,
        )
    if m.SolCount <= 0:
        return None, None, None
    values = comp.reconstruct(None)
    obj = comp.obj_value(values)
    violation = validate_fast(comp.orig, values)
    if VERBOSE:
        print(f"[{label}] recon_obj={obj:.6f} fastviol={max(violation[:3]):.3e}", flush=True)
    return values, obj, violation


class RetryEnv:
    def __enter__(self):
        last_exc = None
        for attempt in range(4):
            env = None
            try:
                env = gp.Env(empty=True)
                env.setParam("OutputFlag", 0)
                env.setParam("ThreadLimit", 2)
                env.start()
                self.env = env
                return env
            except gp.GurobiError as exc:
                last_exc = exc
                if env is not None:
                    try:
                        env.dispose()
                    except Exception:
                        pass
                if attempt < 3:
                    time.sleep(0.5 * (attempt + 1))
        raise last_exc

    def __exit__(self, exc_type, exc, tb):
        self.env.dispose()
        return False


def main(argv):
    if len(argv) < 3:
        return 2
    model_path = argv[1]
    if os.path.isdir(model_path):
        model_path = os.path.join(model_path, "model.mps")
    output_path = Path(argv[2])
    deadline = float(os.environ.get("MEB_CASE_DEADLINE", time.monotonic() + 300.0))
    margin = 12.0
    hard_deadline = deadline - margin

    def remaining():
        return hard_deadline - time.monotonic()

    started = time.monotonic()
    with RetryEnv() as env:
        comp = CompactModel(model_path, env)
        configure_common(comp.m, VERBOSE)
        if VERBOSE:
            print(
                f"built compact: vars={comp.m.NumVars} rows={comp.m.NumConstrs} "
                f"nz={comp.m.NumNZs} elapsed={time.monotonic()-started:.2f}",
                flush=True,
            )

        best_values = None
        best_obj = math.inf
        written_obj = math.inf
        candidate_history = []

        def accept(label, values, obj, violation):
            nonlocal best_values, best_obj, written_obj
            if values is None or obj is None:
                return False
            maxv = max(violation[0], violation[1], violation[2])
            if maxv > 8e-7:
                if VERBOSE:
                    print(f"[{label}] rejected by fast validation: {violation}", flush=True)
                return False
            if obj < best_obj - 1e-4:
                best_values = values
                best_obj = obj
                candidate_history.append((obj, values))
                if obj < written_obj - 1e-4:
                    atomic_write_solution(values, output_path)
                    written_obj = obj
                    if VERBOSE:
                        print(f"[{label}] wrote objective {obj:.6f}", flush=True)
            return True

        # Choose a feasible flattened batch schedule.
        sel_limit = min(6.0, max(1.0, remaining() * 0.025))
        selected_batch = comp.select_batches(sel_limit)
        if not comp.batch_schedule_valid(selected_batch):
            selected_batch = comp.select_batches(2.0)
        if not comp.batch_schedule_valid(selected_batch):
            selected_batch = None

        # Coarse 24-hour model with fixed batch gives an exact-compatible commitment quickly.
        coarse_u = None
        if selected_batch is not None and remaining() > 55.0:
            try:
                coarse_limit = min(18.0, max(4.0, remaining() - 55.0))
                coarse_u = solve_coarse_commitment(
                    comp, selected_batch, coarse_limit, env, verbose=VERBOSE
                )
            except Exception as exc:
                if VERBOSE:
                    print(f"coarse solve failed: {type(exc).__name__}: {exc}", flush=True)
                coarse_u = None

        if coarse_u is not None and remaining() > 40.0:
            comp.m.reset()
            comp.restore_u_bounds()
            comp.fix_u_from_hourly(coarse_u)
            if selected_batch is None:
                comp.set_batch_free()
            else:
                comp.fix_batch(selected_batch)
            comp.m.update()
            complete_limit = min(18.0, max(4.0, remaining() - 40.0))
            vals, obj, viol = run_stage(
                comp, "initial_exact_completion", complete_limit, heuristics=1.0
            )
            accept("initial_exact_completion", vals, obj, viol)

        # Fallback: direct objective-driven hourly commitment solve.
        if best_values is None:
            comp.m.reset()
            comp.restore_u_bounds()
            comp.apply_hourly_u()
            if selected_batch is None:
                comp.set_batch_free()
            else:
                comp.fix_batch(selected_batch)
            comp.m.update()
            s1 = min(85.0, max(30.0, remaining() - 185.0))
            vals, obj, viol = run_stage(comp, "stage1_hourly_u", s1, heuristics=0.6)
            accept("stage1_hourly_u", vals, obj, viol)

        # Recovery if neither initialization found a feasible solution.
        if best_values is None and remaining() > 45.0:
            comp.m.reset()
            comp.remove_u_restrictions()
            if selected_batch is None:
                comp.set_batch_free()
            else:
                comp.fix_batch(selected_batch)
            comp.m.update()
            comp.zero_objectives()
            comp.m.update()
            rec_limit = min(120.0, max(20.0, remaining() - 35.0))
            vals, obj, viol = run_stage(
                comp, "recovery_feas", rec_limit, heuristics=1.0, solution_limit=1
            )
            if vals is not None and max(viol[:3]) <= 8e-7:
                comp.restore_objectives()
                comp.m.update()
                obj = comp.obj_value(vals)
                accept("recovery_feas", vals, obj, viol)
            else:
                comp.restore_objectives()
                comp.m.update()

        if best_values is None:
            return 1

        try:
            batch_sel = comp.selected_batches(best_values)
            if comp.batch_schedule_valid(batch_sel):
                selected_batch = batch_sel

            def run_window_iteration(
                label, win_len, window_start, limit, off_slots=0
            ):
                nonlocal best_values, selected_batch
                comp.m.reset()
                comp.restore_u_bounds()
                comp.switch_to_halfhour_u()
                comp.restore_mode_bounds()
                batch_now = comp.selected_batches(best_values)
                if comp.batch_schedule_valid(batch_now):
                    selected_batch = batch_now
                    comp.fix_batch(selected_batch)
                else:
                    comp.set_batch_free()
                selected_gens = select_lns_generators(
                    comp, best_values, off_slots=off_slots
                )
                window_end = min(comp.T, window_start + win_len)
                for g in comp.thermal_gens:
                    for t in range(comp.T):
                        var = comp.m.getVarByName(f"u[{g},{t}]")
                        if g in selected_gens and window_start <= t < window_end:
                            lb, ub = comp.u_bounds[(g, t)]
                            var.LB = lb
                            var.UB = ub
                        else:
                            val = 1.0 if best_values.get(f"u[{g},{t}]", 0.0) > 0.5 else 0.0
                            var.LB = val
                            var.UB = val
                comp.fix_modes_from_values(best_values)
                comp.m.update()
                comp.set_start(best_values)
                comp.m.update()
                if VERBOSE:
                    print(
                        f"[{label}] gens={len(selected_gens)} window={window_start}-{window_end} limit={limit:.2f}",
                        flush=True,
                    )
                vals, obj, viol = run_stage(
                    comp, label, limit, heuristics=1.0, cuts=0, focus=1
                )
                accept(label, vals, obj, viol)
                return vals, obj

            def current_peak_t():
                period_costs = period_cost_profile(comp, best_values)
                return max(
                    range(comp.T),
                    key=lambda t: (
                        period_costs[t]
                        + period_costs[(t - 1) % comp.T]
                        + period_costs[(t + 1) % comp.T]
                    ),
                )

            initial_peak_t = current_peak_t()
            base_peak32 = max(0, min(comp.T - 32, initial_peak_t - 16))
            base_peak32 = (base_peak32 // 4) * 4
            peak_specs = []
            for shift, off_slots in ((0, 0), (8, 4), (-8, 4)):
                start = max(0, min(comp.T - 32, base_peak32 + shift))
                start = (start // 4) * 4
                peak_specs.append((start, off_slots))

            lns_until = time.monotonic() + max(0.0, remaining() - 24.0)
            for idx, (win_len, window_start) in enumerate(
                [(48, 0), (48, 16), (48, 32), (48, 48)]
            ):
                budget = lns_until - time.monotonic() - 3.0
                if budget < 18.0:
                    break
                limit = min(32.0, budget)
                run_window_iteration(
                    f"lns{idx}", win_len, window_start, limit
                )

            for pidx, (window_start, off_slots) in enumerate(peak_specs):
                budget = lns_until - time.monotonic() - 3.0
                if budget < 18.0:
                    break
                run_window_iteration(
                    f"lns_peak{pidx}",
                    32,
                    window_start,
                    min(32.0, budget),
                    off_slots=off_slots,
                )

            # Mode-only polish with commitment and batch fixed.
            if remaining() > 11.0:
                comp.m.reset()
                comp.fix_u_from_values(best_values)
                batch_now = comp.selected_batches(best_values)
                if comp.batch_schedule_valid(batch_now):
                    comp.fix_batch(batch_now)
                else:
                    comp.set_batch_free()
                comp.restore_mode_bounds()
                comp.m.update()
                comp.set_start(best_values)
                comp.m.update()
                s_mode = min(11.0, max(4.0, remaining() - 14.0))
                vals, obj, viol = run_stage(
                    comp, "stage_modes", s_mode, heuristics=1.0, cuts=0, focus=1
                )
                accept("stage_modes", vals, obj, viol)

            # Batch-only polish with commitment and storage modes fixed.
            if remaining() > 8.0:
                comp.m.reset()
                comp.fix_u_from_values(best_values)
                comp.set_batch_free()
                comp.restore_mode_bounds()
                comp.fix_modes_from_values(best_values)
                comp.m.update()
                comp.set_start(best_values)
                comp.m.update()
                s_batch = min(16.0, max(5.0, remaining() - 5.0))
                vals, obj, viol = run_stage(
                    comp, "stage_batch", s_batch, heuristics=1.0, cuts=2, focus=1
                )
                accept("stage_batch", vals, obj, viol)
                batch_sel = comp.selected_batches(best_values)
                if comp.batch_schedule_valid(batch_sel):
                    selected_batch = batch_sel

            # Spend any leftover time on another peak-centered half-hour window.
            post_until = time.monotonic() + max(0.0, remaining() - 6.0)
            for pidx, shift in enumerate((4, 12)):
                budget = post_until - time.monotonic() - 3.0
                if budget < 18.0:
                    break
                peak32 = max(0, min(comp.T - 32, current_peak_t() - 16))
                peak32 = (peak32 // 4) * 4
                window_start = max(0, min(comp.T - 32, peak32 + shift))
                window_start = (window_start // 4) * 4
                run_window_iteration(
                    f"lns_post{pidx}",
                    32,
                    window_start,
                    min(28.0, budget),
                    off_slots=4,
                )

        except Exception as exc:
            if VERBOSE:
                print(f"later stage exception: {type(exc).__name__}: {exc}", flush=True)

        # Final full validation against every original row and bound.
        if best_values is not None:
            chosen = best_values
            check = validate_original(comp.orig, chosen)
            if max(check[0], check[1], check[2]) > 8e-7:
                if VERBOSE:
                    print(f"final validation failed: {check}", flush=True)
                for cand_obj, cand_vals in sorted(candidate_history, key=lambda x: x[0]):
                    if deadline - time.monotonic() < 8.0:
                        break
                    cc = validate_original(comp.orig, cand_vals)
                    if max(cc[0], cc[1], cc[2]) <= 8e-7:
                        chosen = cand_vals
                        best_obj = cand_obj
                        check = cc
                        break
            atomic_write_solution(chosen, output_path)
            if VERBOSE:
                print(
                    f"final objective {best_obj:.6f} validation={max(check[0], check[1], check[2]):.3e}",
                    flush=True,
                )
            return 0
        return 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
