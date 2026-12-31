"""Hourly conservative coarse commitment model used to seed the exact SCUC model."""
import collections
import math
import re

import gurobipy as gp

GRB = gp.GRB


def _rowmap(model, constr):
    row = model.getRow(constr)
    return {row.getVar(i).VarName: row.getCoeff(i) for i in range(row.size())}


def solve_coarse_commitment(comp, selected_batch, time_limit, env, verbose=False, relax=False):
    orig = comp.orig
    T = comp.T
    H = comp.H
    nz = comp.nz
    nbat = comp.nbat
    ncurt = comp.ncurt
    nlines = comp.nlines
    thermal = comp.thermal_gens
    selected = set(selected_batch)

    # Fixed batch load by zone and quarter.
    batch_zone_t = [[0.0] * T for _ in range(nz)]
    batch_total_t = [0.0] * T
    for (z, t), dct in comp.zbatch.items():
        total = 0.0
        for (b, s), load in dct.items():
            if f"batch[{b},{s}]" in selected:
                total += load
        batch_zone_t[z][t] = total
        batch_total_t[t] += total

    # Conservative per-hour zonal demand envelope.
    demand = {}
    for z in range(nz):
        for h in range(H):
            demand[(z, h)] = max(
                orig.getConstrByName(f"zone_balance[{z},{t}]").RHS + batch_zone_t[z][t]
                for t in range(4 * h, min(T, 4 * h + 4))
            )

    # Exact hourly reserve and down requirement envelopes for the fixed batch.
    req_res = [0.0] * H
    req_down = [0.0] * H
    for h in range(H):
        rvals = []
        dvals = []
        for t in range(4 * h, min(T, 4 * h + 4)):
            cr = orig.getConstrByName(f"reserve_req[{t}]")
            dd = _rowmap(orig, cr)
            extra_r = sum(co for vn, co in dd.items() if vn in selected)
            rvals.append(cr.RHS - extra_r)
            cd = orig.getConstrByName(f"down_req[{t}]")
            dd2 = _rowmap(orig, cd)
            extra_d = sum(co for vn, co in dd2.items() if vn in selected)
            dvals.append(cd.RHS - extra_d)
        req_res[h] = max(rvals)
        req_down[h] = max(dvals)

    cm = gp.Model(env=env)
    cm.Params.OutputFlag = 1 if verbose else 0
    cm.Params.Threads = 2
    cm.Params.Seed = 0
    cm.Params.Method = 2
    cm.Params.MIPFocus = 1
    cm.Params.Cuts = 0
    cm.Params.Heuristics = 0.6
    cm.Params.FeasibilityTol = 1e-7
    cm.Params.IntFeasTol = 1e-8
    cm.Params.OptimalityTol = 1e-7
    cm.Params.TimeLimit = max(1.0, time_limit)
    cm.Params.MIPGap = 0.003

    # ---------------- thermal variables ----------------
    cu = cm.addVars(thermal, range(H), vtype=GRB.BINARY, name="cu")
    cv = cm.addVars(thermal, range(H), lb=0.0, ub=1.0, name="cv")
    cw = cm.addVars(thermal, range(H), lb=0.0, ub=1.0, name="cw")
    cc = cm.addVars(thermal, range(H), lb=0.0, ub=1.0, name="cc")
    cp = cm.addVars(thermal, range(H), lb=0.0, name="cp")
    ce = cm.addVars(thermal, range(H), lb=0.0, name="ce")
    cd = cm.addVars(thermal, range(H), lb=0.0, name="cd")
    cx = cm.addVars(thermal, range(H), lb=0.0, name="cx")
    cm.update()

    for g in thermal:
        pmn = comp.Pmin[g]
        pmx = comp.Pmax[g]
        delta = pmx - pmn
        Rg = comp.Rg[g]
        Uh = max(1, (comp.U[g] + 3) // 4)
        Dh = max(1, (comp.D[g] + 3) // 4)
        Wh = max(1, (comp.W[g] + 3) // 4)
        init = comp.init[g]
        C0 = comp.C0[(g, 0)]
        C1 = comp.C1[(g, 0)]
        wcost = orig.getVarByName(f"w[{g},0]").Obj
        ramp_up0 = orig.getConstrByName(f"ramp_up[{g},0]").RHS
        dt0_rhs = orig.getConstrByName(f"ramp_dn[{g},0]").RHS
        cannot_shut_t0 = init == 1 and (-pmn > dt0_rhs + 1e-9)

        for h in range(H):
            ts = list(range(4 * h, min(T, 4 * h + 4)))
            lbh = max(comp.u_bounds[(g, t)][0] for t in ts)
            ubh = min(comp.u_bounds[(g, t)][1] for t in ts)
            if lbh > ubh:
                lbh, ubh = 0.0, 0.0
            if h == 0 and cannot_shut_t0:
                lbh = 1.0
            cu[g, h].LB = lbh
            cu[g, h].UB = ubh

            tq = 4 * h
            a0, b0, a1, b1 = comp.off[(g, tq)]
            da = a1 - a0
            db = b1 - b0
            fscale = 4.0 * comp.fuel_obj[(g, tq)]

            if h == 0:
                cm.addConstr(cu[g, h] - cv[g, h] + cw[g, h] == init)
            else:
                cm.addConstr(cu[g, h] - cu[g, h - 1] - cv[g, h] + cw[g, h] == 0)
            cm.addConstr(cv[g, h] + cw[g, h] <= 1)
            cm.addConstr(gp.quicksum(cv[g, s] for s in range(max(0, h - Uh + 1), h + 1)) <= cu[g, h])
            cm.addConstr(cu[g, h] + gp.quicksum(cw[g, s] for s in range(max(0, h - Dh + 1), h + 1)) <= 1)
            cm.addConstr(cc[g, h] - cv[g, h] + gp.quicksum(cu[g, s] for s in range(max(0, h - Wh), h)) >= 0)

            cm.addConstr(cp[g, h] >= pmn * cu[g, h])
            cm.addConstr(cp[g, h] - pmx * cu[g, h] + delta * cv[g, h] <= 0)
            cm.addConstr(cp[g, h] + ce[g, h] - pmx * cu[g, h] + delta * cv[g, h] <= 0)
            if h < H - 1:
                cm.addConstr(cp[g, h] + ce[g, h] - pmx * cu[g, h] + delta * cw[g, h + 1] <= 0)
            cm.addConstr(ce[g, h] <= Rg)
            cm.addConstr(cd[g, h] <= Rg)
            cm.addConstr(cd[g, h] + pmn * cu[g, h] - cp[g, h] <= 0)

            if h == 0:
                if init == 1:
                    cm.addConstr(cp[g, h] >= delta * cu[g, h])
                cm.addConstr(cp[g, h] <= ramp_up0 + pmn * cv[g, h])
            else:
                cm.addConstr(cp[g, h] - cp[g, h - 1] <= 4.0 * comp.RU[g] + pmn * cv[g, h])
                cm.addConstr(cp[g, h - 1] - cp[g, h] <= 4.0 * comp.RD[g] + pmn * cw[g, h])

            cm.addConstr(cx[g, h] - da * cp[g, h] - db * cu[g, h] >= 0)
            cu[g, h].Obj += fscale * b0
            cp[g, h].Obj += fscale * a0
            cx[g, h].Obj += fscale
            cv[g, h].Obj += C1
            cc[g, h].Obj += C0 - C1
            cw[g, h].Obj += wcost

    # ---------------- battery coarse model ----------------
    nbat_dev = comp.nbat
    bat_zone = {b: b for b in range(nbat_dev)}
    for z in range(nz):
        d = _rowmap(orig, orig.getConstrByName(f"zone_balance[{z},0]"))
        for vn in d:
            if vn.startswith("ch["):
                bat_zone[int(vn.split(",")[0][3:])] = z

    bch = cm.addVars(range(nbat_dev), range(H), lb=0.0, name="bch")
    bdis = cm.addVars(range(nbat_dev), range(H), lb=0.0, name="bdis")
    bdr = cm.addVars(range(nbat_dev), range(H), lb=0.0, name="bdr")
    bcr = cm.addVars(range(nbat_dev), range(H), lb=0.0, name="bcr")
    bcm = cm.addVars(range(nbat_dev), range(H), lb=0.0, name="bcm")
    bdl = cm.addVars(range(nbat_dev), range(H), lb=0.0, name="bdl")
    bsoc = cm.addVars(range(nbat_dev), range(H), lb=0.0, name="bsoc")
    bhv = cm.addVars(range(nbat_dev), range(H), vtype=GRB.BINARY, name="bhv")
    ydv = cm.addVars(range(nbat_dev), range(H), vtype=GRB.BINARY, name="ydv")
    cm.update()

    ch_obj = orig.getVarByName("ch[0,0]").Obj * 4.0
    dis_obj = orig.getVarByName("dis[0,0]").Obj * 4.0
    for b in range(nbat_dev):
        cap = -_rowmap(orig, orig.getConstrByName(f"ch_lim[{b},0]"))[f"ych[{b},0]"]
        d = _rowmap(orig, orig.getConstrByName(f"soc_bal[{b},1]"))
        aa = -d[f"ch[{b},1]"]
        dd = d[f"dis[{b},1]"]
        smax = orig.getVarByName(f"soc[{b},0]").UB
        s0 = orig.getConstrByName(f"soc_bal[{b},0]").RHS
        send = orig.getConstrByName(f"soc_lim[{b}]").RHS
        for h in range(H):
            cm.addConstr(bch[b, h] <= cap * bhv[b, h])
            cm.addConstr(bdis[b, h] + bdr[b, h] <= cap * ydv[b, h])
            cm.addConstr(bhv[b, h] + ydv[b, h] <= 1)
            cm.addConstr(bcr[b, h] <= bch[b, h])
            cm.addConstr(bdl[b, h] <= bdis[b, h])
            cm.addConstr(bch[b, h] + bcm[b, h] <= cap * (1.0 - ydv[b, h]))
            if h == 0:
                cm.addConstr(bsoc[b, h] - 4.0 * aa * bch[b, h] + 4.0 * dd * bdis[b, h] == s0)
            else:
                cm.addConstr(bsoc[b, h] - bsoc[b, h - 1] - 4.0 * aa * bch[b, h] + 4.0 * dd * bdis[b, h] == 0)
            bsoc[b, h].UB = smax
            cm.addConstr(bsoc[b, h] >= aa * bcr[b, h] + dd * bdr[b, h])
            cm.addConstr(bsoc[b, h] + aa * bcm[b, h] + dd * bdl[b, h] <= smax)
            bch[b, h].Obj += ch_obj
            bdis[b, h].Obj += dis_obj
        cm.addConstr(bsoc[b, H - 1] >= send)

    # ---------------- curtailment ----------------
    curt_zone = {}
    for z in range(nz):
        d = _rowmap(orig, orig.getConstrByName(f"zone_balance[{z},0]"))
        for vn in d:
            if vn.startswith("curt["):
                curt_zone[int(vn.split(",")[0][5:])] = z
    ccurt = cm.addVars(range(ncurt), range(H), lb=0.0, name="ccurt")
    cm.update()
    curt_obj = orig.getVarByName("curt[0,0]").Obj * 4.0
    for cidx in range(ncurt):
        for h in range(H):
            cap = min(orig.getConstrByName(f"curt_lim[{cidx},{t}]").RHS for t in range(4 * h, 4 * h + 4))
            ccurt[cidx, h].UB = cap
            ccurt[cidx, h].Obj += curt_obj

    # ---------------- floor requirements ----------------
    floor_groups = collections.defaultdict(float)
    for constr in orig.getConstrs():
        if not constr.ConstrName.startswith("floor["):
            continue
        s = constr.ConstrName
        t = int(s.split(",")[1][:-1])
        h = t // 4
        d = _rowmap(orig, constr)
        gs = tuple(sorted(int(vn.split(",")[0][2:]) for vn in d if vn.startswith("u[")))
        if not gs:
            continue
        key = (gs, h)
        floor_groups[key] = max(floor_groups[key], constr.RHS)
    for (gs, h), rhs in floor_groups.items():
        cm.addConstr(gp.quicksum(cu[g, h] for g in gs) >= rhs)

    # ---------------- exact reachability at hourly commitment ----------------
    cap_groups = {}

    def capacity_group(gs):
        gs = tuple(sorted(gs))
        if gs not in cap_groups:
            arr = cm.addVars(range(H), lb=0.0, name=f"CCap{len(cap_groups)}")
            for h in range(H):
                cm.addConstr(
                    arr[h] - gp.quicksum((comp.Pmax[g] - comp.Pmin[g]) * cu[g, h] for g in gs) == 0
                )
            cap_groups[gs] = arr
        return cap_groups[gs]

    all_gs = tuple(thermal)
    capacity_group(all_gs)
    for constr in orig.getConstrs():
        if not constr.ConstrName.startswith("reach["):
            continue
        parts = constr.ConstrName[:-1].split(",")
        t = int(parts[1])
        sg = int(parts[2])
        if not (0 <= t + sg < T):
            continue
        hcap = (t + sg) // 4
        d = _rowmap(orig, constr)
        grouped = collections.defaultdict(list)
        ratios = {}
        for vn, co in d.items():
            if not vn.startswith("u["):
                continue
            g = int(vn.split(",")[0][2:])
            diff = comp.Pmax[g] - comp.Pmin[g]
            ratio = co / diff
            rkey = round(ratio, 8)
            grouped[rkey].append(g)
            ratios[rkey] = ratio
        expr = 0
        for rkey, gs in grouped.items():
            expr += ratios[rkey] * capacity_group(gs)[hcap]
        batch_lhs = sum(co for vn, co in d.items() if vn in selected)
        cm.addConstr(expr >= constr.RHS - batch_lhs)

    # ---------------- network and zonal balance ----------------
    flow_inc = {(z, l): 0.0 for z in range(nz) for l in range(nlines)}
    for z in range(nz):
        d = _rowmap(orig, orig.getConstrByName(f"zone_balance[{z},0]"))
        for l in range(nlines):
            flow_inc[(z, l)] = d.get(f"flow[{l},0]", 0.0)

    flow_defs = []
    for l in range(nlines):
        d = _rowmap(orig, orig.getConstrByName(f"flow_def[{l},0]"))
        fc = d[f"flow[{l},0]"]
        tc = {}
        for vn, co in d.items():
            if vn.startswith("theta["):
                tc[int(vn.split(",")[0][6:])] = co
        flow_defs.append((fc, tc))

    flow_caps = {}
    for l in range(nlines):
        lo = min(orig.getConstrByName(f"flow_lim_lo[{l},{t}]").RHS for t in range(T))
        hi = min(orig.getConstrByName(f"flow_lim[{l},{t}]").RHS for t in range(T))
        flow_caps[l] = (lo, hi)

    security = []
    sec_pat = re.compile(r"(\d+)")
    for constr in orig.getConstrs():
        if not constr.ConstrName.startswith(("security_hi[", "security_lo[")):
            continue
        nums = [int(x) for x in sec_pat.findall(constr.ConstrName)]
        l, k, tt = nums
        if tt != 0:
            continue
        is_hi = constr.ConstrName.startswith("security_hi[")
        d = _rowmap(orig, constr)
        terms = [(int(vn.split(",")[0][5:]), co) for vn, co in d.items() if vn.startswith("flow[")]
        fam = "security_hi" if is_hi else "security_lo"
        rhs = min(orig.getConstrByName(f"{fam}[{l},{k},{t}]").RHS for t in range(T))
        security.append((terms, rhs))

    fl = cm.addVars(range(nlines), range(H), lb=-GRB.INFINITY, name="cflow")
    th = cm.addVars(range(nz), range(H), lb=-3.141592653589793, ub=3.141592653589793, name="ctheta")
    cm.update()

    for h in range(H):
        cm.addConstr(th[0, h] == 0)
        for l in range(nlines):
            fc, tc = flow_defs[l]
            lo, hi = flow_caps[l]
            cm.addConstr(fc * fl[l, h] + gp.quicksum(co * th[b, h] for b, co in tc.items()) == 0)
            cm.addConstr(fl[l, h] <= hi)
            cm.addConstr(-fl[l, h] <= lo)
        for terms, rhs in security:
            cm.addConstr(gp.quicksum(co * fl[ll, h] for ll, co in terms) <= rhs)
        for z in range(nz):
            expr = gp.quicksum(cp[g, h] for g in comp.zone_gens[z])
            expr -= gp.quicksum(ccurt[cidx, h] for cidx in range(ncurt) if curt_zone.get(cidx) == z)
            for b in range(nbat_dev):
                if bat_zone.get(b) == z:
                    expr -= bch[b, h]
                    expr += bdis[b, h]
            for l in range(nlines):
                if flow_inc[(z, l)]:
                    expr += flow_inc[(z, l)] * fl[l, h]
            cm.addConstr(expr == demand[(z, h)])

    # ---------------- reserve requirements ----------------
    for h in range(H):
        cm.addConstr(
            gp.quicksum(ce[g, h] for g in thermal)
            + gp.quicksum(bdr[b, h] + bcr[b, h] for b in range(nbat_dev))
            >= req_res[h]
        )
        cm.addConstr(
            gp.quicksum(cd[g, h] for g in thermal)
            + gp.quicksum(bcm[b, h] + bdl[b, h] for b in range(nbat_dev))
            >= req_down[h]
        )

    if relax:
        for v in cm.getVars():
            v.VType = GRB.CONTINUOUS
    cm.update()
    if verbose:
        print(
            f"[coarse] vars={cm.NumVars} rows={cm.NumConstrs} nz={cm.NumNZs}",
            flush=True,
        )
    cm.optimize()
    if verbose:
        print(
            f"[coarse] status={cm.Status} sol={cm.SolCount} "
            f"obj={cm.ObjVal if cm.SolCount else None} bound={cm.ObjBound}",
            flush=True,
        )
    result = None
    if relax:
        result = float(cm.ObjVal) if cm.SolCount > 0 else None
    elif cm.SolCount > 0:
        result = {(g, h): float(cu[g, h].X) for g in thermal for h in range(H)}
    cm.dispose()
    return result
