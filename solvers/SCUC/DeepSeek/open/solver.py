#!/usr/local/optdev/python/bin/python3
import sys, os, re, json, math, time, tempfile
from pathlib import Path
from collections import defaultdict

import numpy as np
import highspy
from highspy import Highs, HighsVarType

START_TIME = time.monotonic()
DEADLINE = float(os.environ.get('MEB_CASE_DEADLINE', START_TIME + 288.0))


class MPSModel:
    pass


def parse_mps(path):
    t0 = time.monotonic()
    row_names = []
    row_ids = {}
    row_type = []
    row_rhs = []
    rows = []
    col_names = []
    col_ids = {}
    obj = []
    marker_int = set()
    curint = False
    bnds = defaultdict(list)
    sec = None
    with open(path) as fh:
        for line in fh:
            if not line or line[0] == '*' or line.isspace():
                continue
            if line[0] != ' ':
                key = line.split(None, 1)[0]
                if key == 'NAME':
                    sec = 'NAME'
                    continue
                if key == 'ROWS':
                    sec = 'ROWS'
                    continue
                if key == 'COLUMNS':
                    sec = 'COLUMNS'
                    continue
                if key == 'RHS':
                    sec = 'RHS'
                    continue
                if key == 'BOUNDS':
                    sec = 'BOUNDS'
                    continue
                if key == 'ENDATA':
                    break
                if key == 'RANGES':
                    raise RuntimeError('RANGES section is not supported')
            p = line.split()
            if sec == 'ROWS':
                typ = p[0]
                name = p[1]
                rid = len(row_names)
                row_names.append(name)
                row_ids[name] = rid
                row_type.append(typ)
                row_rhs.append(0.0)
                rows.append([])
            elif sec == 'COLUMNS':
                if "'MARKER'" in line:
                    curint = 'INTORG' in line
                    continue
                cname = p[0]
                cid = col_ids.get(cname)
                if cid is None:
                    cid = len(col_names)
                    col_ids[cname] = cid
                    col_names.append(cname)
                    obj.append(0.0)
                    if curint:
                        marker_int.add(cid)
                elif curint:
                    marker_int.add(cid)
                for i in range(1, len(p), 2):
                    rname = p[i]
                    val = float(p[i + 1])
                    if rname == 'OBJ':
                        obj[cid] += val
                    else:
                        rows[row_ids[rname]].append((cid, val))
            elif sec == 'RHS':
                start = 0 if p[0] in row_ids else 1
                for i in range(start, len(p) - 1, 2):
                    rname = p[i]
                    val = float(p[i + 1])
                    row_rhs[row_ids[rname]] = val
            elif sec == 'BOUNDS':
                typ = p[0]
                cname = p[2]
                val = float(p[3]) if len(p) > 3 else None
                bnds[cname].append((typ, val))

    n = len(col_names)
    lb = [0.0] * n
    ub = [math.inf] * n
    isint = [False] * n
    for cname, bs in bnds.items():
        cid = col_ids.get(cname)
        if cid is None:
            continue
        fixed = None
        lo = None
        hi = None
        bv = False
        for typ, val in bs:
            if typ == 'BV':
                bv = True
            elif typ == 'FX':
                fixed = val
            elif typ == 'UP':
                hi = val
            elif typ == 'LO':
                lo = val
            elif typ == 'FR':
                lo = -math.inf
                hi = math.inf
            elif typ == 'MI':
                lo = -math.inf
            elif typ == 'PL':
                hi = math.inf
            elif typ == 'LI':
                isint[cid] = True
                lo = val
            elif typ == 'UI':
                isint[cid] = True
                hi = val
            else:
                raise RuntimeError('Unknown MPS bound type ' + typ)
        if bv:
            isint[cid] = True
            if fixed is None:
                lb[cid] = max(0.0, lo) if lo is not None else 0.0
                ub[cid] = min(1.0, hi) if hi is not None else 1.0
        else:
            if lo is not None:
                lb[cid] = lo
            if hi is not None:
                ub[cid] = hi
        if fixed is not None:
            lb[cid] = ub[cid] = fixed
    for cid in marker_int:
        isint[cid] = True

    m = MPSModel()
    m.row_names = row_names
    m.row_ids = row_ids
    m.row_type = row_type
    m.row_rhs = row_rhs
    m.rows = rows
    m.col_names = col_names
    m.col_ids = col_ids
    m.obj = obj
    m.lb = lb
    m.ub = ub
    m.isint = isint
    m.parse_sec = time.monotonic() - t0
    return m


def write_mps(path, names, lb, ub, isint, obj, rows):
    colents = [[] for _ in names]
    for ri, (typ, rhs, terms) in enumerate(rows):
        for cid, val in terms:
            if val != 0.0:
                colents[cid].append((ri, val))
    with open(path, 'w') as f:
        f.write('NAME reduced\nROWS\n N OBJ\n')
        for ri, (typ, rhs, terms) in enumerate(rows):
            f.write(f' {typ} R{ri}\n')
        f.write('COLUMNS\n')

        def write_cols(ids, inte):
            if not ids:
                return
            if inte:
                f.write("    MARKER    'MARKER'                 'INTORG'\n")
            for cid in ids:
                name = names[cid]
                es = []
                if obj[cid] != 0.0:
                    es.append(('OBJ', obj[cid]))
                es.extend((f'R{ri}', v) for ri, v in colents[cid])
                for i in range(0, len(es), 2):
                    a = es[i]
                    b = es[i + 1] if i + 1 < len(es) else None
                    if b is None:
                        f.write(f' {name} {a[0]} {a[1]:.17g}\n')
                    else:
                        f.write(f' {name} {a[0]} {a[1]:.17g} {b[0]} {b[1]:.17g}\n')
            if inte:
                f.write("    MARKER    'MARKER'                 'INTEND'\n")

        int_ids = [i for i in range(len(names)) if isint[i]]
        cont_ids = [i for i in range(len(names)) if not isint[i]]
        write_cols(int_ids, True)
        write_cols(cont_ids, False)
        f.write('RHS\n')
        for ri, (typ, rhs, terms) in enumerate(rows):
            if rhs != 0.0:
                f.write(f' RHS1 R{ri} {rhs:.17g}\n')
        f.write('BOUNDS\n')
        for i, name in enumerate(names):
            l = lb[i]
            u = ub[i]
            if isint[i]:
                if l == u:
                    f.write(f' FX BND1 {name} {l:.17g}\n')
                elif l == 0.0 and u == 1.0:
                    f.write(f' BV BND1 {name}\n')
                else:
                    if math.isfinite(l):
                        f.write(f' LO BND1 {name} {l:.17g}\n')
                    if math.isfinite(u):
                        f.write(f' UP BND1 {name} {u:.17g}\n')
            else:
                if l == u:
                    f.write(f' FX BND1 {name} {u:.17g}\n')
                elif l == -math.inf and u == math.inf:
                    f.write(f' FR BND1 {name}\n')
                elif l == -math.inf:
                    f.write(f' MI BND1 {name}\n')
                    if math.isfinite(u):
                        f.write(f' UP BND1 {name} {u:.17g}\n')
                else:
                    if l != 0.0:
                        f.write(f' LO BND1 {name} {l:.17g}\n')
                    if math.isfinite(u):
                        f.write(f' UP BND1 {name} {u:.17g}\n')
        f.write('ENDATA\n')


def col_fam_idx(name):
    if '[' not in name:
        return name, ()
    p = name.find('[')
    i0 = name.find(']', p)
    if i0 < 0:
        i0 = len(name)
    fam = name[:p]
    inside = name[p + 1:i0]
    parts = inside.split(',')
    if all(x.lstrip('-').isdigit() for x in parts):
        return fam, tuple(int(x) for x in parts)
    return fam, ()


def prepare_structure(m):
    st = MPSModel()
    st.T = 96
    for nm in m.col_names:
        if nm.startswith('u['):
            _, idx = col_fam_idx(nm)
            if len(idx) >= 2:
                st.T = max(st.T, idx[1] + 1)
    # infer T more accurately if needed
    tmax = 0
    for nm in m.col_names:
        if nm.startswith('u[') or nm.startswith('zone_balance['):
            _, idx = col_fam_idx(nm)
            if len(idx) >= 2:
                tmax = max(tmax, idx[1] + 1)
    if tmax:
        st.T = tmax
    T = st.T

    real = set()
    all_u = set()
    for nm in m.col_names:
        fam, idx = col_fam_idx(nm)
        if fam == 'fuel' and len(idx) >= 1:
            real.add(idx[0])
        elif fam == 'u' and len(idx) >= 1:
            all_u.add(idx[0])
    st.real_gens = sorted(real)
    st.dummy_gens = sorted(all_u - real)
    st.G = len(st.real_gens)
    st.gpos = {g: i for i, g in enumerate(st.real_gens)}

    st.zvals = sorted({col_fam_idx(n)[1][0] for n in m.row_names if n.startswith('zone_balance[')})
    st.zpos = {z: i for i, z in enumerate(st.zvals)}
    st.Z = len(st.zvals)
    st.lvals = sorted({col_fam_idx(n)[1][0] for n in m.col_names if n.startswith('flow[')})
    st.lpos = {x: i for i, x in enumerate(st.lvals)}
    st.busvals = sorted({col_fam_idx(n)[1][0] for n in m.col_names if n.startswith('theta[')})
    st.buspos = {x: i for i, x in enumerate(st.busvals)}
    st.curtvals = sorted({col_fam_idx(n)[1][0] for n in m.col_names if n.startswith('curt[')})
    st.curtpos = {x: i for i, x in enumerate(st.curtvals)}
    st.batch_ids = sorted({col_fam_idx(n)[1][0] for n in m.col_names if n.startswith('batch[')})
    st.batchpos = {b: i for i, b in enumerate(st.batch_ids)}
    st.hydro_ids = sorted({col_fam_idx(n)[1][0] for n in m.col_names if n.startswith('pg[')})
    st.hydpos = {h: i for i, h in enumerate(st.hydro_ids)}
    st.storage_ids = sorted({col_fam_idx(n)[1][0] for n in m.col_names if n.startswith('ch[')})
    st.storpos = {s: i for i, s in enumerate(st.storage_ids)}

    def rdict(ridx):
        return {m.col_names[c]: v for c, v in m.rows[ridx]}

    rid = m.row_ids
    cid = m.col_ids

    # Thermal parameters
    G = st.G
    st.pmin = [0.0] * G
    st.pmax = [0.0] * G
    st.s_init = [0.0] * G
    st.U = [4] * G
    st.D = [4] * G
    st.u_lb = [[0.0] * T for _ in range(G)]
    st.u_ub = [[1.0] * T for _ in range(G)]
    st.cw = [[0.0] * T for _ in range(G)]
    st.c0 = [[0.0] * T for _ in range(G)]
    st.c1 = [[0.0] * T for _ in range(G)]
    st.cf = [[0.0] * T for _ in range(G)]
    st.au0 = [[0.0] * T for _ in range(G)]
    st.ap0 = [[0.0] * T for _ in range(G)]
    st.ar0 = [[0.0] * T for _ in range(G)]
    st.au1 = [[0.0] * T for _ in range(G)]
    st.ap1 = [[0.0] * T for _ in range(G)]
    st.ar1 = [[0.0] * T for _ in range(G)]

    for gi, g in enumerate(st.real_gens):
        glo = rdict(rid[f'gen_lo[{g},0]'])
        st.pmin[gi] = -glo.get(f'u[{g},0]', 0.0)
        ghs = rdict(rid[f'gen_hi_start[{g},0]'])
        st.pmax[gi] = -ghs.get(f'u[{g},0]', 0.0)
        st.s_init[gi] = m.row_rhs[rid[f'startup_logic[{g},0]']]
        for t in range(T):
            un = f'u[{g},{t}]'
            st.u_lb[gi][t] = max(0.0, m.lb[cid[un]])
            st.u_ub[gi][t] = min(1.0, m.ub[cid[un]])
            st.cw[gi][t] = m.obj[cid[f'w[{g},{t}]']]
            st.c0[gi][t] = m.obj[cid[f'sigma[{g},{t},0]']]
            st.c1[gi][t] = m.obj[cid[f'sigma[{g},{t},1]']]
            st.cf[gi][t] = m.obj[cid[f'fuel[{g},{t}]']]
            o0 = rdict(rid[f'offer[{g},{t},0]'])
            o1 = rdict(rid[f'offer[{g},{t},1]'])
            r0 = m.row_rhs[rid[f'offer[{g},{t},0]']]
            r1 = m.row_rhs[rid[f'offer[{g},{t},1]']]
            cf0 = o0.get(f'fuel[{g},{t}]', 1.0)
            cf1 = o1.get(f'fuel[{g},{t}]', 1.0)
            # fuel >= rhs/cf - au/cf*u - ap/cf*p
            st.au0[gi][t] = -o0.get(f'u[{g},{t}]', 0.0) / cf0
            st.ap0[gi][t] = -o0.get(f'p[{g},{t}]', 0.0) / cf0
            st.ar0[gi][t] = r0 / cf0
            st.au1[gi][t] = -o1.get(f'u[{g},{t}]', 0.0) / cf1
            st.ap1[gi][t] = -o1.get(f'p[{g},{t}]', 0.0) / cf1
            st.ar1[gi][t] = r1 / cf1

    # Windows U, D from min_up/min_down row lengths
    umax = [1] * G
    dmax = [1] * G
    for rname, ri in rid.items():
        fam = rname.split('[')[0]
        if fam not in ('min_up_agg', 'min_down_agg'):
            continue
        idx = col_fam_idx(rname)[1]
        if len(idx) != 2:
            continue
        g, t = idx
        if g not in st.gpos:
            continue
        gi = st.gpos[g]
        if fam == 'min_up_agg':
            cnt = sum(1 for c, v in m.rows[ri] if m.col_names[c].startswith(f'v[{g},'))
            umax[gi] = max(umax[gi], cnt)
        else:
            cnt = sum(1 for c, v in m.rows[ri] if m.col_names[c].startswith(f'w[{g},'))
            dmax[gi] = max(dmax[gi], cnt)
    st.U = umax
    st.D = dmax

    # Reserve/down aux bounds
    st.s_lb = {}
    st.s_ub = {}
    st.d_lb = {}
    st.d_ub = {}
    for ri, rname in enumerate(m.row_names):
        fam = rname.split('[')[0]
        if fam not in ('reserve_lb', 'reserve_ru', 'reserve_ub'):
            continue
        terms = [(m.col_names[c], v) for c, v in m.rows[ri]]
        typ = m.row_type[ri]
        rv = m.row_rhs[ri]
        if fam == 'reserve_ru':
            idx = col_fam_idx(rname)[1]
            if len(idx) == 2 and idx[0] in st.gpos:
                gi = st.gpos[idx[0]]
                t = idx[1]
                d = dict(terms)
                cp = d.get(f'p[{idx[0]},{t}]', 0.0)
                cr = d.get(f'r[{idx[0]},{t}]', 0.0)
                cs = cr
                if abs(cs) > 1e-12:
                    val = rv / cs
                    if typ == 'L':
                        st.s_ub[gi, t] = min(st.s_ub.get((gi, t), math.inf), val)
                    elif typ == 'G':
                        st.s_lb[gi, t] = max(st.s_lb.get((gi, t), -math.inf), val)
                    else:
                        st.s_lb[gi, t] = max(st.s_lb.get((gi, t), -math.inf), val)
                        st.s_ub[gi, t] = min(st.s_ub.get((gi, t), math.inf), val)
        elif fam == 'reserve_ub':
            if len(terms) == 2:
                d = dict(terms)
                pn = next((k for k in d if k.startswith('p[')), None)
                tn = next((k for k in d if k.startswith('thermal_down[')), None)
                if pn and tn:
                    g, t = col_fam_idx(pn)[1]
                    if g in st.gpos:
                        gi = st.gpos[g]
                        cs = -d[tn]  # d coefficient: td = p - d
                        if abs(cs) > 1e-12:
                            val = rv / cs
                            if typ == 'L':
                                st.d_ub[gi, t] = min(st.d_ub.get((gi, t), math.inf), val)
                            elif typ == 'G':
                                st.d_lb[gi, t] = max(st.d_lb.get((gi, t), -math.inf), val)
        elif fam == 'reserve_lb' and len(terms) == 2:
            d = dict(terms)
            pn = next((k for k in d if k.startswith('p[')), None)
            rn = next((k for k in d if k.startswith('r[')), None)
            tn = next((k for k in d if k.startswith('thermal_down[')), None)
            if pn and rn:
                g, t = col_fam_idx(rn)[1]
                if g in st.gpos:
                    gi = st.gpos[g]
                    cp = d[pn]
                    if abs(cp + d[rn]) < 1e-9 and abs(d[rn]) > 1e-12:
                        val = rv / d[rn]
                        if typ == 'G':
                            st.s_lb[gi, t] = max(st.s_lb.get((gi, t), -math.inf), val)
                        elif typ == 'L':
                            st.s_ub[gi, t] = min(st.s_ub.get((gi, t), math.inf), val)
            elif pn and tn:
                g, t = col_fam_idx(tn)[1]
                if g in st.gpos:
                    gi = st.gpos[g]
                    cp = d[pn]
                    if abs(cp + d[tn]) < 1e-9 and abs(-d[tn]) > 1e-12:
                        val = rv / (-d[tn])
                        if typ == 'G':
                            st.d_lb[gi, t] = max(st.d_lb.get((gi, t), -math.inf), val)
                        elif typ == 'L':
                            st.d_ub[gi, t] = min(st.d_ub.get((gi, t), math.inf), val)
    for gi in range(G):
        for t in range(T):
            st.s_lb.setdefault((gi, t), 0.0)
            st.s_ub.setdefault((gi, t), math.inf)
            st.d_lb.setdefault((gi, t), 0.0)
            st.d_ub.setdefault((gi, t), math.inf)

    # Thermal row templates
    st.therm_defs = {f: defaultdict(list) for f in ('ramp_up', 'ramp_dn', 'head_start', 'head_stop', 'down_min')}
    allowed_tvars = {'u', 'v', 'p', 'r', 'thermal_down', 'w'}
    for ri, rname in enumerate(m.row_names):
        fam = rname.split('[')[0]
        if fam not in st.therm_defs:
            continue
        idx = col_fam_idx(rname)[1]
        if len(idx) != 2:
            continue
        g, t = idx
        if g not in st.gpos:
            continue
        gi = st.gpos[g]
        es = []
        ok = True
        for c, val in m.rows[ri]:
            cfam, cidx = col_fam_idx(m.col_names[c])
            if cfam in allowed_tvars and len(cidx) == 2 and cidx[0] == g:
                es.append((cfam, cidx[1], val))
            elif cfam in allowed_tvars and len(cidx) == 2 and cidx[0] != g:
                ok = False
        if ok:
            st.therm_defs[fam][(gi, t)] = (m.row_type[ri], m.row_rhs[ri], es)

    # Network definitions
    netfams = {'flow_def', 'flow_lim', 'flow_lim_lo', 'security_hi', 'security_lo', 'angle_ref'}
    st.net_defs = [[] for _ in range(T)]
    for ri, rname in enumerate(m.row_names):
        fam = rname.split('[')[0]
        if fam not in netfams:
            continue
        terms = []
        tt = None
        for c, val in m.rows[ri]:
            cfam, cidx = col_fam_idx(m.col_names[c])
            if cfam in ('flow', 'theta') and len(cidx) == 2 and cidx[1] < T:
                tt = cidx[1]
                if cfam == 'flow':
                    terms.append(('f', st.lpos[cidx[0]], val))
                else:
                    terms.append(('t', st.buspos[cidx[0]], val))
        if tt is not None and terms:
            st.net_defs[tt].append((m.row_type[ri], m.row_rhs[ri], terms))

    # Curtailment bounds and costs
    st.curt_lb = {}
    st.curt_ub = {}
    st.curt_obj = {}
    for k in st.curtvals:
        for t in range(T):
            nm = f'curt[{k},{t}]'
            if nm not in cid:
                continue
            lo = m.lb[cid[nm]]
            hi = m.ub[cid[nm]]
            limn = f'curt_lim[{k},{t}]'
            if limn in rid:
                d = rdict(rid[limn])
                cc = d.get(nm, 0.0)
                if abs(cc) > 1e-12:
                    val = m.row_rhs[rid[limn]] / cc
                    if m.row_type[rid[limn]] == 'L':
                        hi = min(hi, val)
                    elif m.row_type[rid[limn]] == 'G':
                        lo = max(lo, val)
            st.curt_lb[k, t] = lo
            st.curt_ub[k, t] = hi
            st.curt_obj[k, t] = m.obj[cid[nm]]

    # Fixed external values for hydro/storage used by grid/reserve definitions
    st.ext_vals = {}
    st.default_hydro_bins = {}
    # choose middle head band per hydro unit
    st.mid_band = {}
    for h in st.hydro_ids:
        vols = []
        try:
            d = rdict(rid[f'hydro_head_level[{h},0]'])
            for k in range(10):
                nm = f'lamv[{h},0,{k}]'
                if nm in d:
                    vols.append((k, -d[nm]))
        except Exception:
            pass
        if vols:
            vols.sort(key=lambda x: x[1])
            st.mid_band[h] = vols[len(vols) // 2][0]
        else:
            bands = sorted({col_fam_idx(n)[1][2] for n in m.col_names if n.startswith(f'zband[{h},') and len(col_fam_idx(n)[1]) == 3})
            st.mid_band[h] = bands[len(bands) // 2] if bands else 0
        for t in range(T):
            for k in range(10):
                nm = f'zband[{h},{t},{k}]'
                if nm in cid:
                    st.default_hydro_bins[nm] = 1.0 if k == st.mid_band[h] else 0.0
        for hh in range(24):
            nm = f'water_hour[{h},{hh}]'
            if nm in cid:
                st.default_hydro_bins[nm] = 1.0

    # Batch row coefficient maps
    st.batch_starts = {b: [] for b in st.batch_ids}
    for nm in m.col_names:
        fam, idx = col_fam_idx(nm)
        if fam == 'batch' and len(idx) == 2 and idx[0] in st.batch_starts:
            st.batch_starts[idx[0]].append(idx[1])
    for b in st.batch_starts:
        st.batch_starts[b].sort()

    st.batch_zone = {}
    # (b, s, zpos, t) -> raw coefficient in zone_balance
    st.batch_grid_coeff = defaultdict(float)
    # (b, s, t) -> raw coefficient in reserve_req
    st.batch_res_coeff = defaultdict(float)
    st.line_busy_defs = defaultdict(list)
    st.batch_once_defs = defaultdict(list)
    st.base_z_rhs = [[0.0] * T for _ in range(st.Z)]

    for zi, z in enumerate(st.zvals):
        for t in range(T):
            rn = f'zone_balance[{z},{t}]'
            if rn not in rid:
                continue
            st.base_z_rhs[zi][t] = m.row_rhs[rid[rn]]
            for c, val in m.rows[rid[rn]]:
                cfam, cidx = col_fam_idx(m.col_names[c])
                if cfam == 'batch' and len(cidx) == 2:
                    b, ss = cidx
                    st.batch_zone[b] = zi
                    st.batch_grid_coeff[b, ss, zi, t] += val
    for t in range(T):
        rn = f'reserve_req[{t}]'
        if rn not in rid:
            continue
        for c, val in m.rows[rid[rn]]:
            cfam, cidx = col_fam_idx(m.col_names[c])
            if cfam == 'batch' and len(cidx) == 2:
                st.batch_res_coeff[cidx[0], cidx[1], t] += val
    for ri, rname in enumerate(m.row_names):
        if rname.startswith('line_busy['):
            idx = col_fam_idx(rname)[1]
            if len(idx) != 2:
                continue
            z, t = idx
            if z not in st.zpos:
                continue
            lst = []
            for c, val in m.rows[ri]:
                cfam, cidx = col_fam_idx(m.col_names[c])
                if cfam == 'batch' and len(cidx) == 2:
                    lst.append((cidx[0], cidx[1], val))
            st.line_busy_defs[st.zpos[z], t] = (m.row_type[ri], m.row_rhs[ri], lst)
        elif rname.startswith('batch_once['):
            idx = col_fam_idx(rname)[1]
            if len(idx) != 1:
                continue
            b = idx[0]
            lst = []
            for c, val in m.rows[ri]:
                cfam, cidx = col_fam_idx(m.col_names[c])
                if cfam == 'batch' and len(cidx) == 2:
                    lst.append((cidx[0], cidx[1], val))
            st.batch_once_defs[b] = (m.row_type[ri], m.row_rhs[ri], lst)

    # Floor / reach definitions
    st.floor_defs = []
    st.reach_defs = []
    for ri, rname in enumerate(m.row_names):
        fam = rname.split('[')[0]
        if fam not in ('floor', 'reach'):
            continue
        terms = []
        const = 0.0
        for c, val in m.rows[ri]:
            cfam, cidx = col_fam_idx(m.col_names[c])
            if cfam == 'u' and len(cidx) == 2 and cidx[0] in st.gpos:
                terms.append((st.gpos[cidx[0]], cidx[1], val))
            elif cfam == 'batch' and len(cidx) == 2:
                # evaluated later once batch schedule is known
                terms.append(('batch', cidx[0], cidx[1], val))
            elif cfam == 'p' and len(cidx) == 2 and cidx[0] not in st.gpos:
                pass
        item = [rname, m.row_type[ri], m.row_rhs[ri], terms]
        if fam == 'floor':
            st.floor_defs.append(item)
        else:
            st.reach_defs.append(item)

    # Hydro/storage pure row helpers (used by optional price optimization)
    st.hydro_fams = {'vol', 'releas', 'pg', 'pump', 'spill', 'yhyd', 'ypump', 'qband', 'lamv', 'zband', 'water_hour'}
    st.storage_fams = {'soc', 'ch', 'dis', 'ych', 'ydis', 'battery_hour', 'charge_relief', 'charge_more', 'dis_res', 'discharge_less'}
    return st


def add_coeff(d, k, v):
    if v != 0.0:
        d[k] = d.get(k, 0.0) + v


def build_batch_schedule(m, st, tmpdir, time_limit):
    T = st.T
    # merit curve
    mcs = []
    caps = []
    for gi, g in enumerate(st.real_gens):
        pmin = st.pmin[gi]
        pmax = st.pmax[gi]
        def fv(p):
            return max(st.ar0[gi][0] + st.au0[gi][0] * p, st.ar1[gi][0] + st.au1[gi][0] * p)
        f0 = fv(pmin)
        f1 = fv(pmax)
        slope = 0.25 * (f1 - f0) / max(1e-9, pmax - pmin)
        mcs.append(max(0.01, slope))
        caps.append(max(1e-6, pmax))
    order = sorted(range(st.G), key=lambda i: mcs[i])
    total_cap = sum(caps)
    base_total = [sum(st.base_z_rhs[zi][t] for zi in range(st.Z)) for t in range(T)]
    res_rhs = [m.row_rhs[m.row_ids[f'reserve_req[{t}]']] for t in range(T)]

    def merit(x):
        rem = x
        cost = 0.0
        for gi in order:
            take = min(rem, caps[gi])
            cost += take * mcs[gi]
            rem -= take
            if rem <= 1e-9:
                break
        if rem > 1e-6:
            cost += rem * (mcs[order[-1]] + 5.0)
        return cost

    # exact batch effective coefficients
    eff = defaultdict(float)  # (b,s,t) = -grid - res
    en = defaultdict(float)   # (b,s,t) = -grid
    for (b, ss, zi, t), val in st.batch_grid_coeff.items():
        en[b, ss, t] += -val
        eff[b, ss, t] += -val
    for (b, ss, t), val in st.batch_res_coeff.items():
        eff[b, ss, t] += -val

    max_eff = 0.0
    for t in range(T):
        v = base_total[t] + res_rhs[t]
        for b in st.batch_ids:
            mx = 0.0
            for ss in st.batch_starts[b]:
                mx = max(mx, eff.get((b, ss, t), 0.0))
            v += mx
        max_eff = max(max_eff, v)
    top = max(total_cap, max_eff * 1.05, 1.0)
    nb = 10
    bps = [top * i / nb for i in range(nb + 1)]
    slopes = [(merit(bps[i + 1]) - merit(bps[i])) / max(1e-9, bps[i + 1] - bps[i]) for i in range(nb)]
    avg_slope = sum(slopes) / max(1, len(slopes))
    ramp_w = max(0.5, 0.12 * avg_slope)

    names = []
    nlb = []
    nub = []
    nint = []
    nobj = []

    def nv(name, l=0.0, u=math.inf, integer=False, o=0.0):
        k = len(names)
        names.append(name)
        nlb.append(l)
        nub.append(u)
        nint.append(integer)
        nobj.append(o)
        return k

    xv = {}
    for b in st.batch_ids:
        for ss in st.batch_starts[b]:
            xv[b, ss] = nv(f'X_{b}_{ss}', 0.0, 1.0, True, 0.0)
    seg = {}
    for t in range(T):
        for k in range(nb):
            seg[t, k] = nv(f'SG_{t}_{k}', 0.0, bps[k + 1] - bps[k], False, slopes[k])
    up = {}
    dn = {}
    for t in range(1, T):
        up[t] = nv(f'UP_{t}', 0.0, math.inf, False, ramp_w)
        dn[t] = nv(f'DN_{t}', 0.0, math.inf, False, ramp_w)

    rowsout = []

    def addrow(typ, rhs, terms):
        d = {}
        for c, v in terms:
            add_coeff(d, c, v)
        terms2 = [(c, v) for c, v in d.items() if abs(v) > 1e-11]
        if not terms2:
            return
        rowsout.append((typ, rhs, terms2))

    for b in st.batch_ids:
        if b in st.batch_once_defs:
            typ, rhs, lst = st.batch_once_defs[b]
            ts = [(xv[bb, ss], val) for bb, ss, val in lst if (bb, ss) in xv]
            if ts:
                addrow(typ, rhs, ts)
        else:
            ts = [(xv[b, ss], 1.0) for ss in st.batch_starts[b]]
            addrow('E', 1.0, ts)

    for (zi, t), (typ, rhs, lst) in st.line_busy_defs.items():
        ts = [(xv[b, ss], val) for b, ss, val in lst if (b, ss) in xv]
        if ts:
            addrow(typ, rhs, ts)

    # effective demand segments
    for t in range(T):
        ts = [(seg[t, k], 1.0) for k in range(nb)]
        for (b, ss, tt), coef in eff.items():
            if tt == t:
                ts.append((xv[b, ss], -coef))
        addrow('E', base_total[t] + res_rhs[t], ts)

    # ramp regularization on physical load
    for t in range(1, T):
        ts = [(up[t], 1.0), (dn[t], -1.0)]
        for (b, ss, tt), coef in en.items():
            if tt == t:
                ts.append((xv[b, ss], -coef))
            elif tt == t - 1:
                ts.append((xv[b, ss], coef))
        addrow('E', base_total[t] - base_total[t - 1], ts)

    mps = os.path.join(tmpdir, 'batch.mps')
    write_mps(mps, names, nlb, nub, nint, nobj, rowsout)
    h = Highs()
    h.setOptionValue('output_flag', False)
    h.setOptionValue('threads', 1)
    h.setOptionValue('time_limit', max(1.0, time_limit))
    h.setOptionValue('mip_rel_gap', 0.002)
    h.readModel(mps)
    h.run()
    info = h.getInfo()
    if info.primal_solution_status == highspy.kSolutionStatusFeasible:
        lp = h.getLp()
        cnames = list(lp.col_names_)
        idx = {nm: i for i, nm in enumerate(cnames)}
        sol = h.getSolution()
        cv = sol.col_value
        starts = {}
        for b in st.batch_ids:
            best = None
            for ss in st.batch_starts[b]:
                val = cv[idx[f'X_{b}_{ss}']]
                if best is None or val > best[0]:
                    best = (val, ss)
            starts[b] = best[1]
        return starts

    # Fallback: earliest feasible schedule with simple backtracking over batch_once groups
    starts = {}
    # group by scheduling constraint components using batch zone
    groups = defaultdict(list)
    for b in st.batch_ids:
        groups[st.batch_zone.get(b, 0)].append(b)
    # Determine conflict relation from line_busy rows
    conflict = defaultdict(set)
    for (zi, t), (typ, rhs, lst) in st.line_busy_defs.items():
        bs = sorted({b for b, ss, val in lst})
        for b1 in bs:
            for b2 in bs:
                if b1 != b2:
                    conflict[b1].add(b2)
    # Build component lists
    seen = set()
    comps = []
    for b in st.batch_ids:
        if b in seen:
            continue
        stack = [b]
        comp = []
        seen.add(b)
        while stack:
            u = stack.pop()
            comp.append(u)
            for v in conflict[u]:
                if v not in seen:
                    seen.add(v)
                    stack.append(v)
        comps.append(comp)

    def conflicts(b, ss, assigned):
        for (zi, t), (typ, rhs, lst) in st.line_busy_defs.items():
            d = defaultdict(float)
            for bb, s2, val in lst:
                if bb == b and s2 == ss:
                    d[bb] += val
                elif bb in assigned and assigned[bb] == s2:
                    d[bb] += val
            lhs = sum(d.values())
            if typ == 'L' and lhs > rhs + 1e-9:
                return True
            if typ == 'E' and abs(lhs - rhs) > 1e-9:
                return True
        return False

    ok_all = True
    for comp in comps:
        comp = sorted(comp, key=lambda b: len(st.batch_starts[b]))
        best_assign = {}

        def bt(k, assigned):
            if k == len(comp):
                return dict(assigned)
            b = comp[k]
            for ss in st.batch_starts[b]:
                if conflicts(b, ss, assigned):
                    continue
                assigned[b] = ss
                res = bt(k + 1, assigned)
                if res is not None:
                    return res
                del assigned[b]
            return None

        res = bt(0, {})
        if res is None:
            # fall back to first starts greedily
            ok_all = False
            for b in comp:
                starts[b] = st.batch_starts[b][0]
        else:
            starts.update(res)
    return starts


def make_grid_defs(m, st, starts, ext_vals=None):
    T = st.T
    if ext_vals is None:
        ext_vals = {}
    zb_defs = [[None] * T for _ in range(st.Z)]
    for zi, z in enumerate(st.zvals):
        for t in range(T):
            ridx = m.row_ids[f'zone_balance[{z},{t}]']
            terms = []
            const = 0.0
            for c, val in m.rows[ridx]:
                nm = m.col_names[c]
                cfam, cidx = col_fam_idx(nm)
                if cfam == 'p':
                    g = cidx[0]
                    if g in st.gpos:
                        terms.append(('p', st.gpos[g], val))
                elif cfam == 'flow':
                    terms.append(('flow', st.lpos[cidx[0]], val))
                elif cfam == 'curt':
                    terms.append(('curt', st.curtpos[cidx[0]], val))
                elif cfam == 'batch':
                    b, ss = cidx
                    if starts.get(b) == ss:
                        const += val
                else:
                    const += val * ext_vals.get(nm, 0.0)
            zb_defs[zi][t] = (m.row_rhs[ridx] - const, terms)
    res_defs = [None] * T
    down_defs = [None] * T
    for t in range(T):
        for fam in ('reserve_req', 'down_req'):
            rn = f'{fam}[{t}]'
            ridx = m.row_ids[rn]
            const = 0.0
            pcoef = defaultdict(float)
            scoeff = defaultdict(float)
            dcoeff = defaultdict(float)
            for c, val in m.rows[ridx]:
                nm = m.col_names[c]
                cfam, cidx = col_fam_idx(nm)
                if cfam == 'p' and cidx[0] in st.gpos:
                    pcoef[st.gpos[cidx[0]]] += val
                elif cfam == 'r' and cidx[0] in st.gpos:
                    gi = st.gpos[cidx[0]]
                    pcoef[gi] += val
                    scoeff[gi] += val
                elif cfam == 'thermal_down' and cidx[0] in st.gpos:
                    gi = st.gpos[cidx[0]]
                    pcoef[gi] += val
                    dcoeff[gi] -= val
                elif cfam == 'batch':
                    b, ss = cidx
                    if starts.get(b) == ss:
                        const += val
                else:
                    const += val * ext_vals.get(nm, 0.0)
            terms = []
            for gi, val in pcoef.items():
                if abs(val) > 1e-10:
                    terms.append(('p', gi, val))
            if fam == 'reserve_req':
                for gi, val in scoeff.items():
                    if abs(val) > 1e-10:
                        terms.append(('s', gi, val))
                res_defs[t] = (m.row_rhs[ridx] - const, terms)
            else:
                for gi, val in dcoeff.items():
                    if abs(val) > 1e-10:
                        terms.append(('d', gi, val))
                down_defs[t] = (m.row_rhs[ridx] - const, terms)
    return zb_defs, res_defs, down_defs


def make_floor_reach(m, st, starts, defs):
    out = []
    for rname, typ, rhs, terms in defs:
        ts = []
        const = 0.0
        for item in terms:
            if item[0] == 'batch':
                _, b, ss, val = item
                if starts.get(b) == ss:
                    const += val
            else:
                gi, t, val = item
                ts.append((gi, t, val))
        out.append((rname, typ, rhs - const, ts))
    return out


def solve_rolling(m, st, starts, tmpdir, cost_mode='hot', seed_u=None, roll_deadline=None, kstep_init=4,
                  reserve_final=18.0, gap_override=None, zero_objective=False, win_cap=7.0,
                  h_init=16, max_rollbacks=4, retry_cap=10.0, start_only=False):
    T = st.T
    DL = DEADLINE if roll_deadline is None else min(DEADLINE, roll_deadline)
    G = st.G
    zb_defs, res_defs, down_defs = make_grid_defs(m, st, starts, {})
    floor_rows = make_floor_reach(m, st, starts, st.floor_defs)
    reach_rows = make_floor_reach(m, st, starts, st.reach_defs)

    # histories
    u_hist = [[None] * T for _ in range(G)]
    p_hist = [[None] * T for _ in range(G)]
    initial_p = [0.0] * G

    def get_u(gi, t):
        if t < 0:
            return st.s_init[gi]
        if t < T:
            return u_hist[gi][t]
        return None

    def get_v(gi, t):
        if t < 0:
            return 0.0
        u = get_u(gi, t)
        up = get_u(gi, t - 1)
        if u is None or up is None:
            return None
        return max(0.0, u - up)

    def get_p(gi, t):
        if t < 0:
            return initial_p[gi]
        if t < T:
            return p_hist[gi][t]
        return None

    def build_window(t0, t1):
        names = []
        nlb = []
        nub = []
        nint = []
        nobj = []

        def nv(name, l=0.0, u=math.inf, integer=False, o=0.0):
            k = len(names)
            names.append(name)
            nlb.append(l)
            nub.append(u)
            nint.append(integer)
            nobj.append(o)
            return k

        uvar = {}
        vvar = {}
        pvar = {}
        svar = {}
        dvar = {}
        zv = {}
        coldvar = {}
        effective_mode = cost_mode
        for gi in range(G):
            for t in range(t0, t1):
                ulo = st.u_lb[gi][t]
                uhi = st.u_ub[gi][t]
                uvar[gi, t] = nv(f'U_{gi}_{t}', ulo, uhi, True)
                vvar[gi, t] = nv(f'V_{gi}_{t}', 0.0, 1.0)
                pvar[gi, t] = nv(f'P_{gi}_{t}', 0.0, st.pmax[gi])
                svar[gi, t] = nv(f'S_{gi}_{t}', st.s_lb[gi, t], st.s_ub[gi, t])
                dvar[gi, t] = nv(f'D_{gi}_{t}', st.d_lb[gi, t], st.d_ub[gi, t])
                zv[gi, t] = nv(f'Z_{gi}_{t}', 0.0, math.inf)
                if effective_mode == 'exact':
                    coldvar[gi, t] = nv(f'CO_{gi}_{t}', 0.0, 1.0)

        flowv = {}
        for li in range(len(st.lvals)):
            for t in range(t0, t1):
                flowv[li, t] = nv(f'F_{li}_{t}', -math.inf, math.inf)
        thetav = {}
        for bi, b in enumerate(st.busvals):
            for t in range(t0, t1):
                nm = f'theta[{b},{t}]'
                lo = m.lb[m.col_ids[nm]] if nm in m.col_ids else -math.pi
                hi = m.ub[m.col_ids[nm]] if nm in m.col_ids else math.pi
                thetav[bi, t] = nv(f'H_{bi}_{t}', lo, hi)
        curtv = {}
        for ki, k in enumerate(st.curtvals):
            for t in range(t0, t1):
                curtv[ki, t] = nv(f'C_{ki}_{t}', st.curt_lb[k, t], st.curt_ub[k, t], False, st.curt_obj[k, t])

        # Objective: exact fuel epigraph + startup/shutdown
        for gi in range(G):
            for t in range(t0, t1):
                u = uvar[gi, t]
                v = vvar[gi, t]
                p = pvar[gi, t]
                z = zv[gi, t]
                cf = st.cf[gi][t]
                a0 = st.au0[gi][t]
                b0 = st.ap0[gi][t]
                c0 = st.c0[gi][t]
                c1 = st.c1[gi][t]
                cw = st.cw[gi][t]
                # fuel cost
                nobj[u] += cf * a0
                nobj[p] += cf * b0
                nobj[z] += cf
                if effective_mode == 'exact':
                    nobj[v] += c1 + cw
                    nobj[coldvar[gi, t]] += c0 - c1
                else:
                    if effective_mode == 'avg':
                        sc = 0.5 * (c0 + c1)
                    elif effective_mode == 'heur':
                        recent = any(get_u(gi, j) == 1 for j in range(max(0, t - 32), min(t, t0)))
                        sc = c1 if recent else c0
                    elif effective_mode == 'cold':
                        sc = c0
                    else:
                        sc = c1
                    nobj[v] += sc + cw
                # shutdown cost (w_t = v_t + u_{t-1} - u_t)
                nobj[u] -= cw
                if t > t0:
                    nobj[uvar[gi, t - 1]] += cw

        rowsout = []

        def addrow(typ, rhs, terms):
            d = {}
            for c, v in terms:
                add_coeff(d, c, v)
            terms2 = [(c, v) for c, v in d.items() if abs(v) > 1e-11]
            if not terms2:
                tol = 1e-7
                ok = (typ == 'L' and rhs >= -tol) or (typ == 'G' and rhs <= tol) or (typ == 'E' and abs(rhs) <= tol)
                if not ok:
                    raise RuntimeError(f'empty violated row {typ} {rhs}')
                return
            rowsout.append((typ, rhs, terms2))

        for gi in range(G):
            for t in range(t0, t1):
                u = uvar[gi, t]
                v = vvar[gi, t]
                p = pvar[gi, t]
                z = zv[gi, t]
                up_const = None
                up_var = None
                if t - 1 >= t0:
                    up_var = uvar[gi, t - 1]
                else:
                    up_const = get_u(gi, t - 1)
                # v exact relation
                if up_var is not None:
                    addrow('G', 0.0, [(v, 1.0), (u, -1.0), (up_var, 1.0)])
                    addrow('L', 1.0, [(v, 1.0), (up_var, 1.0)])
                else:
                    addrow('G', -up_const, [(v, 1.0), (u, -1.0)])
                    addrow('L', 1.0 - up_const, [(v, 1.0)])
                addrow('L', 0.0, [(v, 1.0), (u, -1.0)])
                # min up
                a = max(0, t - st.U[gi] + 1)
                terms = []
                fixed = 0.0
                for j in range(a, t + 1):
                    if j < t0:
                        fixed += get_v(gi, j)
                    else:
                        terms.append((vvar[gi, j], 1.0))
                addrow('L', -fixed, terms + [(u, -1.0)])
                # min down
                a = max(0, t - st.D[gi] + 1)
                terms = []
                fixed = 0.0
                for j in range(a, t + 1):
                    if j < t0:
                        fixed += get_v(gi, j)
                    else:
                        terms.append((vvar[gi, j], 1.0))
                if a - 1 < t0:
                    fixed += get_u(gi, a - 1)
                else:
                    terms.append((uvar[gi, a - 1], 1.0))
                addrow('L', 1.0 - fixed, terms)
                # exact fuel epigraph
                addrow('G', st.ar1[gi][t] - st.ar0[gi][t],
                       [(z, 1.0),
                        (u, st.au0[gi][t] - st.au1[gi][t]),
                        (p, st.ap0[gi][t] - st.ap1[gi][t])])
                if effective_mode == 'exact':
                    co = coldvar[gi, t]
                    recent = []
                    hist_on = 0.0
                    for j in range(max(0, t - 32), t):
                        if j < t0:
                            hist_on += float(get_u(gi, j) > 0.5)
                        else:
                            recent.append((uvar[gi, j], 1.0))
                    # CO = v exactly when no on-period occurs in the previous 32 periods.
                    addrow('G', -hist_on, [(co, 1.0), (v, -1.0)] + recent)
                    if st.c0[gi][t] < st.c1[gi][t]:
                        addrow('L', 0.0, [(co, 1.0), (v, -1.0)])
                        if hist_on > 0.5:
                            addrow('L', 0.0, [(co, 1.0)])
                        for uv, _ in recent:
                            addrow('L', 1.0, [(co, 1.0), (uv, 1.0)])

            # thermal rows from original templates
            for fam, tdict in st.therm_defs.items():
                for t in range(t0, t1):
                    if (gi, t) not in tdict:
                        continue
                    typ, rhs, entries = tdict[gi, t]
                    d = {}
                    const = 0.0
                    bad = False

                    def add_v(k, val):
                        add_coeff(d, k, val)

                    for fx, j, val in entries:
                        if fx == 'u':
                            if t0 <= j < t1:
                                add_v(uvar[gi, j], val)
                            elif j < t0:
                                const += val * get_u(gi, j)
                            else:
                                bad = True
                                break
                        elif fx == 'v':
                            if t0 <= j < t1:
                                add_v(vvar[gi, j], val)
                            elif j < t0:
                                const += val * get_v(gi, j)
                            else:
                                bad = True
                                break
                        elif fx == 'p':
                            if t0 <= j < t1:
                                add_v(pvar[gi, j], val)
                            elif j < t0:
                                const += val * get_p(gi, j)
                            else:
                                bad = True
                                break
                        elif fx == 'r':
                            if t0 <= j < t1:
                                add_v(pvar[gi, j], val)
                                add_v(svar[gi, j], val)
                            else:
                                bad = True
                                break
                        elif fx == 'thermal_down':
                            if t0 <= j < t1:
                                add_v(pvar[gi, j], val)
                                add_v(dvar[gi, j], -val)
                            else:
                                bad = True
                                break
                        elif fx == 'w':
                            if t0 <= j < t1:
                                add_v(vvar[gi, j], val)
                                add_v(uvar[gi, j], -val)
                                if j - 1 >= t0:
                                    add_v(uvar[gi, j - 1], val)
                                else:
                                    const += val * get_u(gi, j - 1)
                            elif j < t0:
                                const += val * (get_v(gi, j) + get_u(gi, j - 1) - get_u(gi, j))
                            else:
                                bad = True
                                break
                    if not bad:
                        addrow(typ, rhs - const, list(d.items()))

        # grid / reserve / down rows
        for t in range(t0, t1):
            for zi in range(st.Z):
                rhs, terms = zb_defs[zi][t]
                ts = []
                for kind, idx, val in terms:
                    if kind == 'p':
                        ts.append((pvar[idx, t], val))
                    elif kind == 'flow':
                        ts.append((flowv[idx, t], val))
                    elif kind == 'curt':
                        ts.append((curtv[idx, t], val))
                addrow('E', rhs, ts)
            rhs, terms = res_defs[t]
            ts = []
            for kind, gi, val in terms:
                if kind == 'p':
                    ts.append((pvar[gi, t], val))
                elif kind == 's':
                    ts.append((svar[gi, t], val))
            addrow('G', rhs, ts)
            rhs, terms = down_defs[t]
            ts = []
            for kind, gi, val in terms:
                if kind == 'p':
                    ts.append((pvar[gi, t], val))
                elif kind == 'd':
                    ts.append((dvar[gi, t], val))
            addrow('G', rhs, ts)

        # network rows
        for t in range(t0, t1):
            for typ, rhs, terms in st.net_defs[t]:
                ts = []
                for kind, idx, val in terms:
                    if kind == 'f':
                        ts.append((flowv[idx, t], val))
                    else:
                        ts.append((thetav[idx, t], val))
                addrow(typ, rhs, ts)

        # floor and reach rows
        def add_fixed_rows(defs):
            for rname, typ, rhs, terms in defs:
                if not terms:
                    continue
                # all u terms in these rows share a single reference time
                ts = []
                const = 0.0
                bad = False
                for gi, t, val in terms:
                    if t0 <= t < t1:
                        ts.append((uvar[gi, t], val))
                    elif t < t0:
                        const += val * get_u(gi, t)
                    else:
                        bad = True
                        break
                if not bad:
                    addrow(typ, rhs - const, ts)

        add_fixed_rows(floor_rows)
        add_fixed_rows(reach_rows)
        return names, nlb, nub, nint, nobj, rowsout

    def solve_window_model(t0, t1, use_start, gap, tlim, prev_win_u, prev_t1, tag):
        names, nlb, nub, nint, nobj, rows = build_window(t0, t1)
        if zero_objective:
            nobj = [0.0] * len(nobj)
        mps = os.path.join(tmpdir, f'win_{tag}.mps')
        write_mps(mps, names, nlb, nub, nint, nobj, rows)
        h = Highs()
        h.setOptionValue('output_flag', False)
        h.setOptionValue('threads', 1)
        h.setOptionValue('time_limit', max(0.5, tlim))
        h.setOptionValue('mip_rel_gap', gap)
        h.readModel(mps)
        lp = h.getLp()
        cnames = list(lp.col_names_)
        cidx = {nm: i for i, nm in enumerate(cnames)}
        u_index = {}
        for nm, ci in cidx.items():
            if nm.startswith('U_'):
                _, gs, ts = nm.split('_')
                u_index[int(gs), int(ts)] = ci

        best_start = None
        best_start_obj = math.inf
        best_start_source = None
        if True:
            start_h = Highs()
            start_h.setOptionValue('output_flag', False)
            start_h.setOptionValue('threads', 1)
            start_h.readModel(mps)
            u_orig_bounds = {}
            start_lp = start_h.getLp()
            for key, ci in u_index.items():
                u_orig_bounds[key] = (float(start_lp.col_lower_[ci]), float(start_lp.col_upper_[ci]))

            def try_u_candidate(cand_u, source):
                nonlocal best_start, best_start_obj, best_start_source
                iu = []
                vu = []
                for key, ci in u_index.items():
                    gi, t = key
                    val = cand_u.get(key, get_u(gi, t0 - 1))
                    if st.u_ub[gi][t] < 0.5:
                        val = 0.0
                    elif st.u_lb[gi][t] > 0.5:
                        val = 1.0
                    iu.append(ci)
                    vu.append(float(1 if val > 0.5 else 0))
                if not iu:
                    return
                ia = np.array(iu, dtype=np.int32)
                va = np.array(vu, dtype=np.float64)
                start_h.changeColsBounds(len(iu), ia, va, va)
                start_h.changeColsIntegrality(len(iu), ia, np.full(len(iu), HighsVarType.kContinuous))
                start_h.setOptionValue('time_limit', start_h.getRunTime() + 2.5)
                start_h.run()
                sinfo = start_h.getInfo()
                if sinfo.primal_solution_status != highspy.kSolutionStatusFeasible:
                    return
                sv = start_h.getSolution().col_value
                if len(sv) != len(cnames):
                    return
                sobj = float(sinfo.objective_function_value)
                if best_start is None or sobj < best_start_obj - 1e-5:
                    best_start = [float(v) for v in sv]
                    best_start_obj = sobj
                    best_start_source = source

            def state_at(gi, t):
                if t < t0:
                    return get_u(gi, t)
                if t < T:
                    return u_hist[gi][t]
                return None

            if use_start and seed_u is not None:
                try_u_candidate({(gi, t): seed_u[gi][t] for gi in range(G) for t in range(t0, t1)}, 'seed')

            if use_start and prev_win_u:
                ext = {}
                for gi in range(G):
                    last = prev_win_u.get((gi, prev_t1 - 1), get_u(gi, t0 - 1))
                    for t in range(t0, t1):
                        if t < prev_t1 and (gi, t) in prev_win_u:
                            ext[gi, t] = prev_win_u[gi, t]
                        else:
                            ext[gi, t] = last
                try_u_candidate(ext, 'prev')

            # Cheap merit-order constant commitment candidates.  These mirror the
            # aggregate capacity/reserve/min-output constraints of the window and
            # are repaired into full feasible solutions by a fixed-u LP below.
            zloads = [[max(0.0, zb_defs[zi][t][0]) for t in range(t0, t1)] for zi in range(st.Z)]
            total_load = [sum(zloads[zi][k] for zi in range(st.Z)) for k in range(t1 - t0)]
            max_total = max(total_load) if total_load else 0.0
            min_total = min(total_load) if total_load else 0.0
            res_need = max(0.0, max(res_defs[t][0] for t in range(t0, t1)))
            zone_max = [max(row) if row else 0.0 for row in zloads]
            zone_sum = max(1.0, sum(zone_max))
            # Build zone membership from balance rows.
            gz = [0] * G
            for zi in range(st.Z):
                for kind, idx, val in zb_defs[zi][t0][1]:
                    if kind == 'p':
                        gz[idx] = zi

            def cfun0(gi, p):
                return st.cf[gi][0] * max(
                    st.ar0[gi][0] + st.au0[gi][0] + st.ap0[gi][0] * p,
                    st.ar1[gi][0] + st.au1[gi][0] + st.ap1[gi][0] * p)

            avg_mc = []
            min_mc = []
            for gi in range(G):
                p0 = st.pmin[gi]
                p1 = st.pmax[gi]
                avg_mc.append((cfun0(gi, p1) - cfun0(gi, p0)) / max(1e-9, p1 - p0))
                v0 = st.cf[gi][0] * (st.ar0[gi][0] + st.au0[gi][0] + st.ap0[gi][0] * p0)
                v1 = st.cf[gi][0] * (st.ar1[gi][0] + st.au1[gi][0] + st.ap1[gi][0] * p0)
                min_mc.append(st.cf[gi][0] * (st.ap0[gi][0] if v0 >= v1 else st.ap1[gi][0]))

            def make_constant_u(local_frac, res_share, extra, rank_mode):
                can_on = []
                can_off = []
                force_on = []
                for gi in range(G):
                    ok_on = all(st.u_ub[gi][t] > 0.5 for t in range(t0, t1))
                    ok_off = all(st.u_lb[gi][t] < 0.5 for t in range(t0, t1))
                    if ok_on:
                        can_on.append(gi)
                    if ok_off:
                        can_off.append(gi)
                    if any(st.u_lb[gi][t] > 0.5 for t in range(t0, t1)):
                        force_on.append(gi)
                init_state = {gi: (st.s_init[gi] if t0 == 0 else get_u(gi, t0 - 1)) for gi in range(G)}
                sel = set(force_on)
                for gi in can_on:
                    if init_state.get(gi, 0.0) > 0.5 or (t0 == 0 and st.s_init[gi] > 0.5):
                        sel.add(gi)
                # Ensure mandatory floor commitments are represented.
                floor_req = defaultdict(float)
                floor_terms = []
                for rname, typ, rhs, terms in floor_rows:
                    tw = [item for item in terms if t0 <= item[1] < t1]
                    if not tw:
                        continue
                    if typ == 'G':
                        floor_terms.append((rhs, tw))
                        zi0 = gz[tw[0][0]]
                        floor_req[zi0] = max(floor_req[zi0], min(len(can_on), rhs if rhs > 0 else 0))

                def floor_ok(sel_set):
                    for rhs, tw in floor_terms:
                        if sum(val for gi, tt, val in tw if gi in sel_set) < rhs - 1e-7:
                            return False
                    return True

                pmin_limit = max(0.0, min_total - 0.01 * max(1.0, min_total))
                # Add units until capacity, headroom, reserve and floor are covered.
                for _ in range(G + 5):
                    sum_pmax = sum(st.pmax[i] for i in sel)
                    sum_pmin = sum(st.pmin[i] for i in sel)
                    sum_head = sum(st.pmax[i] - st.pmin[i] for i in sel)
                    zone_cap = [0.0] * st.Z
                    for gi in sel:
                        zone_cap[gz[gi]] += st.pmax[gi]
                    glob_need = max_total + res_need + extra * max_total
                    zone_need = [local_frac * zone_max[zi] + res_share * res_need * zone_max[zi] / zone_sum for zi in range(st.Z)]
                    cap_ok = sum_pmax >= glob_need and sum_pmax - sum_pmin >= res_need * (1.0 + extra)
                    zcap_ok = all(zone_cap[zi] >= zone_need[zi] - 1e-7 for zi in range(st.Z))
                    if cap_ok and zcap_ok and floor_ok(sel):
                        break
                    cands = [gi for gi in can_on if gi not in sel and sum_pmin + st.pmin[gi] <= pmin_limit]
                    if not cands:
                        break
                    lacking = {zi for zi in range(st.Z) if zone_cap[zi] < zone_need[zi] - 1e-7}
                    if lacking:
                        zc = [gi for gi in cands if gz[gi] in lacking]
                        if zc:
                            cands = zc
                    elif not floor_ok(sel):
                        # Prefer candidates that repair a currently violated floor row.
                        best_floor = [gi for gi in cands if any(gi in [it[0] for it in tw] for rhs, tw in floor_terms)]
                        if best_floor:
                            cands = best_floor
                    def score(gi):
                        pmax = max(1e-6, st.pmax[gi])
                        pmin = max(0.0, st.pmin[gi])
                        startup = st.c0[gi][0] if init_state.get(gi, 0.0) < 0.5 else 0.0
                        if rank_mode == 0:
                            return avg_mc[gi] + startup / (max(1, t1 - t0) * pmax) + 10.0 / pmax + 0.02 * pmin / pmax
                        if rank_mode == 1:
                            return (cfun0(gi, pmin) + startup) / pmax + 0.1 * avg_mc[gi]
                        return min_mc[gi] + 20.0 / pmax + 0.02 * pmin / pmax
                    best = min(cands, key=score)
                    sel.add(best)
                return {(gi, t): (1 if gi in sel else 0) for gi in range(G) for t in range(t0, t1)}

            if best_start is None:
                if not zero_objective:
                    try_u_candidate(make_constant_u(0.65, 0.0, 0.0, 0), 'greedy')
                    try_u_candidate(make_constant_u(1.0, 0.35, 0.0, 0), 'greedy')
                    try_u_candidate(make_constant_u(1.0, 0.35, 0.0, 2), 'greedy')
                    try_u_candidate(make_constant_u(0.88, 0.15, 0.0, 0), 'greedy')
                    try_u_candidate(make_constant_u(0.95, 0.25, 0.02, 1), 'greedy')
                else:
                    try_u_candidate(make_constant_u(0.65, 0.0, 0.0, 0), 'greedy')
                    try_u_candidate(make_constant_u(1.0, 0.35, 0.0, 0), 'greedy')

            lp_mode = os.environ.get('SCUC_LP_START', 'auto')
            want_lp = (lp_mode == 'always' or
                       (lp_mode == 'auto' and
                        (best_start is None or
                         (seed_u is None and (t0 == 0 or best_start_source not in ('prev', 'seed'))))))
            if want_lp:
                all_keys = list(u_index.keys())
                ia = np.array([u_index[k] for k in all_keys], dtype=np.int32)
                lo = np.array([u_orig_bounds[k][0] for k in all_keys], dtype=np.float64)
                hi = np.array([u_orig_bounds[k][1] for k in all_keys], dtype=np.float64)
                start_h.changeColsBounds(len(ia), ia, lo, hi)
                start_h.changeColsIntegrality(len(ia), ia, np.full(len(ia), HighsVarType.kContinuous))
                start_h.setOptionValue('time_limit', start_h.getRunTime() + 4.0)
                start_h.run()
                if start_h.getModelStatus() == highspy.HighsModelStatus.kOptimal:
                    lv = start_h.getSolution().col_value
                    lu = {k: float(lv[u_index[k]]) for k in all_keys}
                    for th in (0.35, 0.45, 0.25, 0.55, 0.20, 0.65, 0.75):
                        try_u_candidate({k: (1.0 if val > th else 0.0) for k, val in lu.items()},
                                        f'round{th}')

            if best_start is not None:
                try:
                    h.setSolution(len(best_start), np.arange(len(best_start), dtype=np.int32),
                                  np.array(best_start, dtype=np.float64))
                except Exception:
                    pass
        if start_only:
            if best_start is not None:
                if os.environ.get('SCUC_DEBUG'):
                    sys.stderr.write(f'WIN tag={tag} [{t0},{t1}) status=start_only obj={best_start_obj} src={best_start_source} mps={mps}\n')
                vals = {cnames[i]: best_start[i] for i in range(len(cnames))}
                return vals
            h.setOptionValue('time_limit', min(2.5, max(0.5, tlim)))
        h.run()
        info = h.getInfo()
        if os.environ.get('SCUC_DEBUG'):
            sys.stderr.write(f'WIN tag={tag} [{t0},{t1}) status={h.getModelStatus()} obj={info.objective_function_value} bound={info.mip_dual_bound} sol={info.primal_solution_status} start={best_start_obj if best_start is not None else None} src={best_start_source} mps={mps}\n')
        if info.primal_solution_status != highspy.kSolutionStatusFeasible:
            if best_start is None:
                return None
            cv = best_start
        else:
            cv = list(h.getSolution().col_value)
            if best_start is not None and len(cv) == len(best_start) and best_start_obj < info.objective_function_value - 1e-4:
                cv = best_start
        vals = {cnames[i]: cv[i] for i in range(len(cnames)) if i < len(cv)}
        if os.environ.get('SCUC_BOUND_CHECK') and tag.endswith('a'):
            lp0 = h.getLp()
            worst_b = 0.0
            worst_nm = None
            for i, nm in enumerate(cnames):
                v = cv[i]
                lo = lp0.col_lower_[i]
                hi = lp0.col_upper_[i]
                bv = max(lo - v if math.isfinite(lo) else 0.0, v - hi if math.isfinite(hi) else 0.0)
                if bv > worst_b:
                    worst_b = bv
                    worst_nm = (nm, v, lo, hi)
            if worst_b > 1e-5:
                sys.stderr.write(f'BOUNDVIOL tag={tag} {worst_nm} best_from_start={cv is best_start}\n')
        return vals

    t0 = 0
    kstep = max(1, int(kstep_init))
    H = max(4, int(h_init))
    u_full = [[0] * T for _ in range(G)]
    p_full = [[0.0] * T for _ in range(G)]
    prev_win_u = {}
    prev_t1 = 0
    snapshots = []
    tried_restores = set()
    rollback_count = 0
    iter_idx = 0
    while t0 < T:
        K = kstep
        if t0 > 0 and t0 + K < T and K < 8 and (DL - time.monotonic()) < 12.0:
            K = min(8, T - t0)
        t1 = min(T, t0 + H)
        rem = DL - time.monotonic()
        reserve = reserve_final
        if rem - reserve <= 0.5:
            break
        wleft = max(1, math.ceil((T - t0) / max(1, K)))
        per_win = min(float(win_cap), max(1.0, (rem - reserve) / wleft * 0.85))
        if per_win < 0.8:
            break
        base_gap = float(gap_override) if gap_override is not None else float(os.environ.get('SCUC_GAP','0.1'))
        slack_each = (rem - reserve) / max(1, wleft)
        gap_eff = base_gap
        if slack_each < 2.2:
            gap_eff = max(gap_eff, 0.5)
        elif slack_each < 3.2:
            gap_eff = max(gap_eff, 0.15)
        sol = solve_window_model(t0, t1, True, gap_eff, per_win, prev_win_u, prev_t1, f'{iter_idx}a')
        if sol is None and start_only:
            while snapshots and snapshots[-1][0] in tried_restores:
                snapshots.pop()
            if snapshots and rollback_count < max_rollbacks:
                old_t0, old_u, old_p, old_prev_u, old_prev_t1 = snapshots.pop()
                tried_restores.add(old_t0)
                for gi in range(G):
                    u_hist[gi] = old_u[gi][:]
                    p_hist[gi] = old_p[gi][:]
                t0 = old_t0
                prev_win_u = dict(old_prev_u)
                prev_t1 = old_prev_t1
                kstep = max(1, kstep // 2)
                H = min(32, H + 4)
                rollback_count += 1
                continue
            return None
        if sol is None:
            rem = DL - time.monotonic()
            if rem - reserve > 2.0:
                tl2 = min(retry_cap, max(1.0, rem - reserve - 1.5))
                sol = solve_window_model(t0, t1, False, 0.5, tl2, prev_win_u, prev_t1, f'{iter_idx}b')
        if sol is None:
            t1e = min(T, t0 + 32)
            rem = DL - time.monotonic()
            if rem - reserve > 2.5:
                tl3 = min(retry_cap, max(1.2, rem - reserve - 1.5))
                sol = solve_window_model(t0, t1e, False, 0.5, tl3, prev_win_u, prev_t1, f'{iter_idx}c')
                if sol is not None:
                    t1 = t1e
        if sol is None:
            while snapshots and snapshots[-1][0] in tried_restores:
                snapshots.pop()
            if snapshots and rollback_count < max_rollbacks:
                old_t0, old_u, old_p, old_prev_u, old_prev_t1 = snapshots.pop()
                tried_restores.add(old_t0)
                # restore histories from snapshot
                for gi in range(G):
                    u_hist[gi] = old_u[gi][:]
                    p_hist[gi] = old_p[gi][:]
                t0 = old_t0
                prev_win_u = dict(old_prev_u)
                prev_t1 = old_prev_t1
                kstep = max(1, kstep // 2)
                H = min(32, H + 4)
                rollback_count += 1
                continue
            else:
                rem = DL - time.monotonic()
                if rem - reserve <= 6.0:
                    return None
                # Last local fallback: zero-objective feasibility solve for the current window
                tl4 = min(retry_cap, max(1.2, rem - reserve - 1.0))
                sol = solve_window_model(t0, t1, False, 0.5, tl4, prev_win_u, prev_t1, f'{iter_idx}d')
                if sol is None:
                    return None
        # Snapshot before committing this window
        snapshots.append((t0, [row[:] for row in u_hist], [row[:] for row in p_hist], dict(prev_win_u), prev_t1))
        if len(snapshots) > 12:
            snapshots.pop(0)
        # Save full window solution
        prev_win_u = {}
        for gi in range(G):
            for t in range(t0, t1):
                uvv = 1 if sol[f'U_{gi}_{t}'] > 0.5 else 0
                prev_win_u[gi, t] = uvv
        prev_t1 = t1
        commit = min(K, t1 - t0)
        for gi in range(G):
            for t in range(t0, t0 + commit):
                uv = 1 if sol[f'U_{gi}_{t}'] > 0.5 else 0
                u_full[gi][t] = uv
                u_hist[gi][t] = uv
                p_full[gi][t] = max(0.0, sol[f'P_{gi}_{t}'])
                p_hist[gi][t] = p_full[gi][t]
        t0 += commit
        iter_idx += 1
    if t0 < T:
        return None
    return u_full, p_full


def solve_original_fixed(m, input_path, overrides, tlim):
    h = Highs()
    h.setOptionValue('output_flag', False)
    h.setOptionValue('threads', 1)
    h.setOptionValue('time_limit', max(1.0, tlim))
    h.readModel(input_path)
    lp = h.getLp()
    n = lp.num_col_
    names = list(lp.col_names_)
    integ = list(lp.integrality_)
    rnames = list(lp.row_names_)
    lb0 = np.array(lp.col_lower_, dtype=np.float64)
    ub0 = np.array(lp.col_upper_, dtype=np.float64)
    int_idx = []
    fix_vals = []
    for i, nm in enumerate(names):
        if integ[i] != HighsVarType.kContinuous:
            if nm in overrides:
                val = float(overrides[nm])
            elif ub0[i] - lb0[i] < 1e-9:
                val = float(lb0[i])
            else:
                # Unknown free integer: default to zero clamped to bounds
                val = min(max(0.0, float(lb0[i])), float(ub0[i]))
            int_idx.append(i)
            fix_vals.append(val)
    if int_idx:
        ii = np.array(int_idx, dtype=np.int32)
        vv = np.array(fix_vals, dtype=np.float64)
        h.changeColsBounds(len(int_idx), ii, vv, vv)
        h.changeColsIntegrality(len(int_idx), ii, [HighsVarType.kContinuous] * len(int_idx))
    h.run()
    info = h.getInfo()
    if info.primal_solution_status != highspy.kSolutionStatusFeasible:
        return None
    sol = h.getSolution()
    cv = sol.col_value
    rd = sol.row_dual if sol.dual_valid else None
    return {
        'names': names,
        'row_names': rnames,
        'col_value': cv,
        'row_dual': rd,
        'objective': info.objective_function_value,
        'h': h,
    }


def build_overrides(m, st, u_full, starts, hydro_bins=None, storage_bins=None):
    ov = {}
    T = st.T
    for gi, g in enumerate(st.real_gens):
        for t in range(T):
            u = int(round(u_full[gi][t]))
            prev = st.s_init[gi] if t == 0 else u_full[gi][t - 1]
            v = 1 if (u == 1 and prev == 0) else 0
            w = 1 if (prev == 1 and u == 0) else 0
            cold = 1 if (v == 1 and all(u_full[gi][j] == 0 for j in range(max(0, t - 32), t))) else 0
            ov[f'u[{g},{t}]'] = float(u)
            ov[f'v[{g},{t}]'] = float(v)
            ov[f'w[{g},{t}]'] = float(w)
            ov[f'sigma[{g},{t},0]'] = float(cold)
            ov[f'sigma[{g},{t},1]'] = float(v - cold)
    for g in st.dummy_gens:
        ufix = m.lb[m.col_ids[f'u[{g},0]']]
        for t in range(T):
            ov[f'u[{g},{t}]'] = float(ufix)
            ov[f'v[{g},{t}]'] = 0.0
            ov[f'w[{g},{t}]'] = 0.0
            ov[f'sigma[{g},{t},0]'] = 0.0
            ov[f'sigma[{g},{t},1]'] = 0.0
    for b in st.batch_ids:
        ss = starts[b]
        for t in st.batch_starts[b]:
            ov[f'batch[{b},{t}]'] = 1.0 if t == ss else 0.0
    # Hydro default idle or optimized binaries
    if hydro_bins:
        ov.update(hydro_bins)
    else:
        ov.update(st.default_hydro_bins)
    # Storage idle or optimized binaries
    if storage_bins:
        ov.update(storage_bins)
    else:
        for z in st.storage_ids:
            for t in range(T):
                ov[f'ych[{z},{t}]'] = 0.0
                ov[f'ydis[{z},{t}]'] = 0.0
            for hh in range(24):
                nm = f'battery_hour[{z},{hh}]'
                if nm in m.col_ids:
                    ov[nm] = 0.0
    return ov


def optimize_hydro_storage(m, st, input_path, u_full, starts, base_result, tmpdir, deadline):
    if (not st.hydro_ids and not st.storage_ids) or base_result.get('row_dual') is None:
        return None
    rem = deadline - time.monotonic()
    if rem < 10.0:
        return None
    rmap = {nm: i for i, nm in enumerate(base_result['row_names'])}
    rd = base_result['row_dual']
    aux_fams = st.hydro_fams | st.storage_fams
    aux_cols = [i for i, nm in enumerate(m.col_names) if nm.split('[', 1)[0] in aux_fams]
    aux_set = set(aux_cols)
    aux_rows = []
    mixed_coeff = defaultdict(list)
    for ri, rn in enumerate(m.row_names):
        if rn == 'OBJ' or not m.rows[ri]:
            continue
        fams = {m.col_names[c].split('[', 1)[0] for c, v in m.rows[ri]}
        if fams <= aux_fams:
            aux_rows.append(ri)
        elif fams & aux_fams:
            for c, val in m.rows[ri]:
                if c in aux_set:
                    mixed_coeff[c].append((rn, val))
    if not aux_cols or not aux_rows:
        return None
    cmap = {c: i for i, c in enumerate(aux_cols)}
    anames = [m.col_names[c] for c in aux_cols]
    alb = [m.lb[c] for c in aux_cols]
    aub = [m.ub[c] for c in aux_cols]
    aint = [m.isint[c] for c in aux_cols]
    aobj = []
    for c in aux_cols:
        val = m.obj[c]
        for rn, coef in mixed_coeff.get(c, ()):
            if rn in rmap:
                val -= rd[rmap[rn]] * coef
        aobj.append(val)
    ar = [(m.row_type[ri], m.row_rhs[ri], [(cmap[c], v) for c, v in m.rows[ri]]) for ri in aux_rows]
    amps = os.path.join(tmpdir, 'aux_opt.mps')
    write_mps(amps, anames, alb, aub, aint, aobj, ar)
    hh = Highs()
    hh.setOptionValue('output_flag', False)
    hh.setOptionValue('threads', 1)
    hh.setOptionValue('time_limit', min(8.0, max(1.5, deadline - time.monotonic() - 6.0)))
    hh.setOptionValue('mip_rel_gap', 0.002)
    hh.readModel(amps)
    hh.run()
    if hh.getInfo().primal_solution_status != highspy.kSolutionStatusFeasible:
        return None
    names2 = list(hh.getLp().col_names_)
    hidx = {nm: i for i, nm in enumerate(names2)}
    hv = hh.getSolution().col_value
    bins = {nm: float(hv[hidx[nm]]) for nm in anames if m.isint[m.col_ids[nm]]}
    hydro_bins = {k: v for k, v in bins.items() if k.startswith(('zband[', 'water_hour['))}
    storage_bins = {k: v for k, v in bins.items() if k.startswith(('ych[', 'ydis[', 'battery_hour['))}
    ov = build_overrides(m, st, u_full, starts, hydro_bins=hydro_bins, storage_bins=storage_bins)
    rem = deadline - time.monotonic()
    res = solve_original_fixed(m, input_path, ov, min(20.0, max(3.0, rem - 3.0)))
    if res is not None and res['objective'] < base_result['objective'] - 1e-3:
        return res
    return None



def local_search_thermal(m, st, res, u_full, budget, deadline, max_accepts=10**9):
    """Warm-started local search over gap fills and on-block removals."""
    T = st.T
    G = st.G
    if budget <= 1.0 or res is None or res.get('h') is None:
        return res, u_full
    h = res['h']
    try:
        h.clearCallbacks()
        h.enableCallbacks()
    except Exception:
        pass
    # Repeated runs share HiGHS's cumulative timer; disable it and use an external budget.
    h.setOptionValue('time_limit', math.inf)
    wall_stop = [time.monotonic() + 1.0]

    def ls_wall_guard(event):
        if time.monotonic() >= wall_stop[0]:
            event.interrupt()

    h.HandleUserInterrupt = True
    h.setOptionValue('simplex_callback_frequency', 20)
    h.cbSimplexInterrupt += ls_wall_guard

    def reset_ls_guard():
        h.clearCallbacks()
        h.enableCallbacks()
        h.cbSimplexInterrupt += ls_wall_guard

    names = res['names']
    nidx = {nm: i for i, nm in enumerate(names)}
    best_u = [row[:] for row in u_full]
    best_obj = res['objective']
    base_cv = list(res['col_value'])
    best_cv = base_cv
    best_rd = res.get('row_dual')

    def unit_cost_per_mwh(gi):
        p0 = st.pmin[gi]
        p1 = st.pmax[gi]
        f0 = st.cf[gi][0] * max(
            st.ar0[gi][0] + st.au0[gi][0] + st.ap0[gi][0] * p0,
            st.ar1[gi][0] + st.au1[gi][0] + st.ap1[gi][0] * p0)
        f1 = st.cf[gi][0] * max(
            st.ar0[gi][0] + st.au0[gi][0] + st.ap0[gi][0] * p1,
            st.ar1[gi][0] + st.au1[gi][0] + st.ap1[gi][0] * p1)
        return (f1 - f0) / max(1e-9, p1 - p0)

    unit_mc_per_mwh = [unit_cost_per_mwh(gi) for gi in range(G)]

    def unit_bin_values(gi, u):
        g = st.real_gens[gi]
        idx = []
        vals = []
        for t in range(T):
            uu = int(u[t])
            prev = st.s_init[gi] if t == 0 else int(u[t - 1])
            vv = 1 if (uu == 1 and prev == 0) else 0
            ww = 1 if (prev == 1 and uu == 0) else 0
            cold = 1 if (vv == 1 and all(u[j] == 0 for j in range(max(0, t - 32), t))) else 0
            for nm, val in ((f'u[{g},{t}]', uu),
                            (f'v[{g},{t}]', vv),
                            (f'w[{g},{t}]', ww),
                            (f'sigma[{g},{t},0]', cold),
                            (f'sigma[{g},{t},1]', vv - cold)):
                idx.append(nidx[nm])
                vals.append(float(val))
        return np.array(idx, dtype=np.int32), np.array(vals, dtype=np.float64)

    def on_intervals(u):
        ints = []
        t = 0
        while t < T:
            if u[t]:
                a = t
                while t + 1 < T and u[t + 1]:
                    t += 1
                ints.append((a, t))
            t += 1
        return ints

    def generate_candidates(u_all):
        fills = []
        rems = []
        trims_mu = []
        trims_keep_small = []
        trims_drop_small = []
        trims_rest = []
        seen = set()

        def fuel_at_min(gi, t):
            return st.cf[gi][t] * max(
                st.ar0[gi][t] + st.au0[gi][t] + st.ap0[gi][t] * st.pmin[gi],
                st.ar1[gi][t] + st.au1[gi][t] + st.ap1[gi][t] * st.pmin[gi])

        def add_cand(lst, score, op, gi, a, b):
            key = (op, gi, a, b)
            if key in seen or a > b:
                return
            seen.add(key)
            lst.append((score, op, gi, a, b))

        for gi in range(G):
            u = u_all[gi]
            ints = on_intervals(u)
            if st.s_init[gi] > 0.5 and ints and ints[0][0] > 0:
                a = ints[0][0]
                add_cand(fills, max(st.c0[gi][0], st.c1[gi][0]) - 10.0 * a, 1, gi, 0, a - 1)
            for (a1, b1), (a2, b2) in zip(ints, ints[1:]):
                ga, gb = b1 + 1, a2 - 1
                if ga <= gb and all(st.u_ub[gi][t] > 0.5 for t in range(ga, gb + 1)):
                    cold_before = all(u[j] == 0 for j in range(max(0, a2 - 32), a2))
                    saved = st.cw[gi][b1 + 1] + (st.c0[gi][a2] if cold_before else st.c1[gi][a2])
                    add_cand(fills, saved - 10.0 * (gb - ga + 1), 1, gi, ga, gb)
            for a, b in ints:
                if a == 0 and st.s_init[gi] > 0.5:
                    continue
                cold_before = all(u[j] == 0 for j in range(max(0, a - 32), a))
                saved = (st.c0[gi][a] if cold_before else st.c1[gi][a])
                if b < T - 1:
                    saved += st.cw[gi][b + 1]
                saved -= 0.25 * st.ap0[gi][a] * st.pmin[gi] * (b - a + 1)
                rem_rank = unit_mc_per_mwh[gi] * (b - a + 1) + 0.0005 * max(0.0, saved)
                add_cand(rems, rem_rank, 0, gi, a, b)

                L = b - a + 1
                if L > 1:
                    Ucur = max(1, int(st.U[gi]))
                    Dcur = max(1, int(st.D[gi]))
                    mcv = unit_mc_per_mwh[gi]
                    allow_head = not (a == 0 and st.s_init[gi] > 0.5)
                    # Minimum-up tails/heads are the most natural block corrections.
                    if 1 <= Ucur < L:
                        add_cand(trims_mu, mcv + 0.001 * (L - Ucur), 0, gi, a + Ucur, b)
                    if allow_head and 1 <= L - Ucur < L:
                        add_cand(trims_mu, mcv + 0.001 * (L - Ucur), 0, gi, a, a + (L - Ucur) - 1)
                    # Short trims removing 1-4 periods at either end.
                    for amt in (1, 2, 3, 4):
                        if amt < L:
                            add_cand(trims_drop_small, mcv * amt, 0, gi, a, a + amt - 1) if allow_head else None
                            add_cand(trims_drop_small, mcv * amt, 0, gi, b - amt + 1, b)
                    # Very short kept prefixes are useful for initially-on peakers.
                    for keep in (1, 2, 3, 4):
                        if 1 <= keep < L:
                            add_cand(trims_keep_small, mcv * (L - keep), 0, gi, a + keep, b)
                    for keep in (L - 7, L // 2, Ucur - 1, Ucur, Ucur + 1):
                        if 1 <= keep < L:
                            add_cand(trims_rest, mcv * (L - keep), 0, gi, a + keep, b)
                    if allow_head:
                        for drop in (L // 2, Ucur - 1, Ucur, Ucur + 1, L - Dcur):
                            if 1 <= drop < L:
                                add_cand(trims_rest, mcv * drop, 0, gi, a, a + drop - 1)
        fills.sort(key=lambda x: -x[0])
        rems.sort(key=lambda x: -x[0])
        trims_mu.sort(key=lambda x: -x[0])
        trims_keep_small.sort(key=lambda x: -x[0])
        trims_drop_small.sort(key=lambda x: -x[0])
        trims_rest.sort(key=lambda x: -x[0])
        return fills + rems + trims_mu + trims_keep_small + trims_drop_small + trims_rest

    tstart = time.monotonic()
    pending = {}
    accepted = 0
    rounds = 0
    tested_ls = 0
    try:
        while time.monotonic() - tstart < budget and time.monotonic() < deadline and rounds < 10 and accepted < max_accepts:
            cands = generate_candidates(best_u)
            acc_round = 0
            for score, op, gi, a, b in cands:
                now = time.monotonic()
                if now - tstart > budget or now > deadline - 1.0:
                    break
                for pgi, (pidx, pval) in list(pending.items()):
                    if pgi != gi:
                        h.changeColsBounds(len(pidx), pidx, pval, pval)
                        del pending[pgi]
                trial_u = best_u[gi][:]
                for tt in range(a, b + 1):
                    trial_u[tt] = 1 if op else 0
                if trial_u == best_u[gi]:
                    continue
                idxs, vals = unit_bin_values(gi, trial_u)
                h.changeColsBounds(len(idxs), idxs, vals, vals)
                now = time.monotonic()
                if now > deadline - 1.0:
                    break
                trial_cap = min(8.0, max(0.5, min(tstart + budget, deadline - 1.5) - now))
                wall_stop[0] = now + trial_cap
                try:
                    h.setOptionValue('time_limit', h.getRunTime() + trial_cap + 0.25)
                except Exception:
                    pass
                h.run()
                info = h.getInfo()
                status = h.getModelStatus()
                if status in (highspy.HighsModelStatus.kInterrupt, highspy.HighsModelStatus.kTimeLimit):
                    try:
                        reset_ls_guard()
                    except Exception:
                        pass
                tested_ls += 1
                feasible_trial = (status == highspy.HighsModelStatus.kOptimal or
                                  (status == highspy.HighsModelStatus.kTimeLimit and
                                   info.primal_solution_status == highspy.kSolutionStatusFeasible))
                min_gain = max(200.0, 2e-6 * abs(best_obj)) if best_obj > 1e6 else 1e-3
                if feasible_trial and info.objective_function_value < best_obj - min_gain:
                    best_obj = info.objective_function_value
                    best_u[gi] = trial_u
                    ls_sol = h.getSolution()
                    best_cv = list(ls_sol.col_value)
                    if getattr(ls_sol, 'dual_valid', False):
                        best_rd = list(ls_sol.row_dual)
                    accepted += 1
                    acc_round += 1
                    pending.clear()
                    if os.environ.get('SCUC_DEBUG'): sys.stderr.write(f'LS ACCEPT g={st.real_gens[gi]} {a}-{b} obj={best_obj:.2f} t={time.monotonic()-tstart:.2f}\n')
                    if accepted >= max_accepts:
                        break
                else:
                    oi, ovv = unit_bin_values(gi, best_u[gi])
                    pending[gi] = (oi, ovv)
            rounds += 1
            if acc_round == 0:
                break
        if os.environ.get('SCUC_DEBUG'): sys.stderr.write(f'LS DONE tested={tested_ls} accepted={accepted} rounds={rounds} obj={best_obj:.2f} time={time.monotonic()-tstart:.2f}\n')
        for pgi, (pidx, pval) in list(pending.items()):
            h.changeColsBounds(len(pidx), pidx, pval, pval)
        pending.clear()
        if accepted == 0:
            return res, u_full
        new_res = {
            'names': names,
            'row_names': res['row_names'],
            'col_value': list(best_cv),
            'row_dual': best_rd,
            'objective': float(best_obj),
            'h': h,
        }
        return new_res, best_u
    except Exception as _ls_exc:
        if os.environ.get('SCUC_DEBUG'):
            sys.stderr.write(f'LS EXC {_ls_exc!r} tested={tested_ls} accepted={accepted}\n')
        try:
            for pgi, (pidx, pval) in list(pending.items()):
                h.changeColsBounds(len(pidx), pidx, pval, pval)
        except Exception:
            pass
        pending.clear()
        if accepted > 0:
            return {
                'names': names,
                'row_names': res['row_names'],
                'col_value': list(best_cv),
                'row_dual': best_rd,
                'objective': float(best_obj),
                'h': None,
            }, best_u
        return res, u_full


def local_search_extended(m, st, res, u_full, budget, deadline):
    T = st.T
    G = st.G
    if budget <= 1.0 or deadline - time.monotonic() <= 1.0 or res is None or G == 0 or not st.zvals:
        return res, u_full
    h = res.get('h')
    names = res.get('names')
    rd0 = res.get('row_dual')
    if h is None or names is None or rd0 is None:
        return res, u_full
    try:
        h.clearCallbacks()
        h.enableCallbacks()
    except Exception:
        pass
    h.setOptionValue('time_limit', math.inf)
    wall_stop = [time.monotonic() + 1.0]

    def ext_wall_guard(event):
        if time.monotonic() >= wall_stop[0]:
            event.interrupt()

    h.HandleUserInterrupt = True
    h.setOptionValue('simplex_callback_frequency', 1000)
    h.cbSimplexInterrupt += ext_wall_guard

    def reset_ext_guard():
        h.clearCallbacks()
        h.enableCallbacks()
        h.cbSimplexInterrupt += ext_wall_guard

    nidx = {nm: i for i, nm in enumerate(names)}
    rmap = {nm: i for i, nm in enumerate(res['row_names'])}
    ufull = [[1 if u_full[gi][t] > 0.5 else 0 for t in range(T)] for gi in range(G)]
    best_obj = float(res['objective'])
    best_cv = list(res['col_value'])
    best_rd = list(rd0)

    gz = [0] * G
    for zi, z in enumerate(st.zvals):
        for t in range(T):
            rn = f'zone_balance[{z},{t}]'
            if rn not in rmap:
                continue
            for c, val in m.rows[m.row_ids[rn]]:
                nm = m.col_names[c]
                if nm.startswith('p['):
                    g = col_fam_idx(nm)[1][0]
                    if g in st.gpos:
                        gz[st.gpos[g]] = zi
            break

    suder = [0.0] * G
    for gi, g in enumerate(st.real_gens):
        rn = f'gen_hi_start[{g},0]'
        if rn in m.row_ids:
            d = {m.col_names[c]: v for c, v in m.rows[m.row_ids[rn]]}
            pc = d.get(f'p[{g},0]', 1.0)
            vc = d.get(f'v[{g},0]', 0.0)
            if abs(pc) > 1e-12:
                suder[gi] = max(0.0, vc / pc)

    earliest_shutdown = [1] * G
    for gi, g in enumerate(st.real_gens):
        if st.s_init[gi] < 0.5:
            continue
        rn = f'ramp_dn[{g},0]'
        if rn not in m.row_ids:
            continue
        row = {m.col_names[c]: v for c, v in m.rows[m.row_ids[rn]]}
        rhs = m.row_rhs[m.row_ids[rn]]
        rd = -row.get(f'u[{g},0]', 0.0)
        su = -row.get(f'w[{g},0]', 0.0)
        p0min = max(st.pmin[gi], -(rhs + rd))
        e = 1
        while e < T and max(st.pmin[gi], p0min - (e - 1) * rd) > su + 1e-7:
            e += 1
        earliest_shutdown[gi] = e

    def fuel_cost(gi, t, p):
        return st.cf[gi][t] * max(
            st.ar0[gi][t] + st.au0[gi][t] + st.ap0[gi][t] * p,
            st.ar1[gi][t] + st.au1[gi][t] + st.ap1[gi][t] * p)

    def fbreak(gi, t):
        da = st.ap0[gi][t] - st.ap1[gi][t]
        if abs(da) <= 1e-12:
            return None
        db = (st.ar1[gi][t] - st.ar0[gi][t]) + (st.au1[gi][t] - st.au0[gi][t])
        p = db / da
        return p if st.pmin[gi] < p < st.pmax[gi] else None

    def pattern_bins(gi, u):
        g = st.real_gens[gi]
        idx = []
        vals = []
        for t in range(T):
            uu = int(u[t])
            prev = int(st.s_init[gi] if t == 0 else u[t - 1])
            vv = 1 if (uu == 1 and prev == 0) else 0
            ww = 1 if (prev == 1 and uu == 0) else 0
            cold = 1 if (vv == 1 and all(u[j] == 0 for j in range(max(0, t - 32), t))) else 0
            for nm, val in ((f'u[{g},{t}]', uu),
                            (f'v[{g},{t}]', vv),
                            (f'w[{g},{t}]', ww),
                            (f'sigma[{g},{t},0]', cold),
                            (f'sigma[{g},{t},1]', vv - cold)):
                idx.append(nidx[nm])
                vals.append(float(val))
        return np.array(idx, dtype=np.int32), np.array(vals, dtype=np.float64)

    def unit_startup_cost(gi, u):
        tot = 0.0
        for t in range(T):
            uu = u[t]
            prev = int(st.s_init[gi] if t == 0 else u[t - 1])
            vv = 1 if (uu and not prev) else 0
            ww = 1 if (prev and not uu) else 0
            if vv:
                cold = all(u[j] == 0 for j in range(max(0, t - 32), t))
                tot += st.c0[gi][t] if cold else st.c1[gi][t]
            if ww:
                tot += st.cw[gi][t]
        return tot

    def feasible_pattern(gi, u):
        if st.s_init[gi] > 0.5 and not u[0]:
            return False
        if earliest_shutdown[gi] > 1 and any(u[t] == 0 for t in range(1, min(T, earliest_shutdown[gi]))):
            return False
        for t in range(T):
            if u[t] < st.u_lb[gi][t] - 1e-9 or u[t] > st.u_ub[gi][t] + 1e-9:
                return False
        prev = int(st.s_init[gi] > 0.5)
        for t in range(T):
            if u[t] and not prev:
                if any(not u[s] for s in range(t, min(T, t + st.U[gi]))):
                    return False
            if prev and not u[t]:
                if any(u[s] for s in range(t, min(T, t + st.D[gi]))):
                    return False
            prev = u[t]
        return True

    state = {}

    def refresh_state(cv, rd):
        mu = [0.0] * T
        md = [0.0] * T
        lam = [[0.0] * T for _ in range(G)]
        for t in range(T):
            rn = f'reserve_req[{t}]'
            if rn in rmap:
                mu[t] = max(0.0, float(rd[rmap[rn]]))
            rn = f'down_req[{t}]'
            if rn in rmap:
                md[t] = max(0.0, float(rd[rmap[rn]]))
        for gi in range(G):
            z = st.zvals[gz[gi]]
            for t in range(T):
                rn = f'zone_balance[{z},{t}]'
                if rn in rmap:
                    lam[gi][t] = float(rd[rmap[rn]])
        net_cur = [[0.0] * T for _ in range(G)]
        net_on = [[0.0] * T for _ in range(G)]
        for gi in range(G):
            g = st.real_gens[gi]
            pmin = st.pmin[gi]
            pmax = st.pmax[gi]
            for t in range(T):
                p = float(cv[nidx[f'p[{g},{t}]']])
                r = float(cv[nidx[f'r[{g},{t}]']])
                td = float(cv[nidx[f'thermal_down[{g},{t}]']])
                net_cur[gi][t] = fuel_cost(gi, t, p) - lam[gi][t] * p - mu[t] * max(0.0, r - p) - md[t] * max(0.0, p - td)
                pts = [pmin, pmax]
                pb = fbreak(gi, t)
                if pb is not None:
                    pts.append(pb)
                for k in range(1, 5):
                    pts.append(pmin + (pmax - pmin) * k / 5.0)
                bv = math.inf
                for pp in pts:
                    if pp < pmin - 1e-9 or pp > pmax + 1e-9:
                        continue
                    s_hi = min(st.s_ub[gi, t], max(0.0, pmax - pp - suder[gi]))
                    d_hi = min(st.d_ub[gi, t], max(0.0, pp - pmin))
                    val = fuel_cost(gi, t, pp) - lam[gi][t] * pp - mu[t] * s_hi - md[t] * d_hi
                    if val < bv:
                        bv = val
                net_on[gi][t] = bv
        state['mu'] = mu
        state['md'] = md
        state['lam'] = lam
        state['net_cur'] = net_cur
        state['net_on'] = net_on
        state['base_startup'] = [unit_startup_cost(gi, ufull[gi]) for gi in range(G)]
        state['first_off'] = [next((t for t in range(T) if not ufull[gi][t]), T) for gi in range(G)]

    def refresh_base_margins(cv):
        base_p = [0.0] * T
        base_cap = [0.0] * T
        base_sub = [0.0] * T
        base_resneed = [0.0] * T
        base_zp = [[0.0] * T for _ in range(st.Z)]
        base_zcap = [[0.0] * T for _ in range(st.Z)]
        for t in range(T):
            res_other = 0.0
            for c, val in m.rows[m.row_ids[f'reserve_req[{t}]']]:
                nm = m.col_names[c]
                fam, _ = col_fam_idx(nm)
                if fam not in ('p', 'r'):
                    res_other += val * float(cv[nidx[nm]])
            base_resneed[t] = m.row_rhs[m.row_ids[f'reserve_req[{t}]']] - res_other
            for gi in range(G):
                if not ufull[gi][t]:
                    continue
                g = st.real_gens[gi]
                p = float(cv[nidx[f'p[{g},{t}]']])
                base_p[t] += p
                base_cap[t] += st.pmax[gi]
                base_sub[t] += st.s_ub[gi, t]
                zi = gz[gi]
                base_zp[zi][t] += p
                base_zcap[zi][t] += st.pmax[gi]
        state['base_p'] = base_p
        state['base_cap'] = base_cap
        state['base_sub'] = base_sub
        state['base_resneed'] = base_resneed
        state['base_zp'] = base_zp
        state['base_zcap'] = base_zcap

    def pattern_delta(gi, u):
        cur = ufull[gi]
        d = unit_startup_cost(gi, u) - state['base_startup'][gi]
        nc = state['net_cur'][gi]
        no = state['net_on'][gi]
        for t in range(T):
            if cur[t] and not u[t]:
                d -= nc[t]
            elif u[t] and not cur[t]:
                d += no[t]
        if st.s_init[gi] > 0.5:
            fo = state['first_off'][gi]
            cuts = sum(1 for t in range(fo) if cur[t] and not u[t])
            if cuts:
                d += 400.0 * cuts
        return d

    def margin_ok(changes):
        dcap = {}
        dsub = {}
        zcap = {}
        changed_t = set()
        for gi, pat in changes:
            cur = ufull[gi]
            pmax = st.pmax[gi]
            zi = gz[gi]
            for t in range(T):
                if pat[t] == cur[t]:
                    continue
                dd = pat[t] - cur[t]
                changed_t.add(t)
                dcap[t] = dcap.get(t, 0.0) + dd * pmax
                dsub[t] = dsub.get(t, 0.0) + dd * st.s_ub[gi, t]
                zcap[(zi, t)] = zcap.get((zi, t), 0.0) + dd * pmax
        if not changed_t:
            return False
        min_energy = 1e18
        min_res = 1e18
        min_sub = 1e18
        min_z = 1e18
        for t in changed_t:
            energy = state['base_cap'][t] + dcap.get(t, 0.0) - state['base_p'][t]
            if energy < min_energy:
                min_energy = energy
            res = energy - state['base_resneed'][t]
            if res < min_res:
                min_res = res
            sub = state['base_sub'][t] + dsub.get(t, 0.0) - state['base_resneed'][t]
            if sub < min_sub:
                min_sub = sub
        for (zi, t), dd in zcap.items():
            zm = state['base_zcap'][zi][t] + dd - state['base_zp'][zi][t]
            if zm < min_z:
                min_z = zm
        return (min_energy >= -120.0 and min_res >= -180.0 and
                min_sub >= -80.0 and min_z >= -500.0)

    def intervals_of(u, val):
        out = []
        t = 0
        while t < T:
            if u[t] == val:
                a = t
                while t + 1 < T and u[t + 1] == val:
                    t += 1
                out.append((a, t))
            t += 1
        return out

    def generate_patterns():
        cands = []
        seen = set()

        def add(u, op, meta=''):
            if u == ufull[gi] or not feasible_pattern(gi, u):
                return
            key = (gi, tuple(u))
            if key in seen or not margin_ok([(gi, u)]):
                return
            seen.add(key)
            cands.append((pattern_delta(gi, u), op, gi, u[:], meta))

        for gi in range(G):
            cur = ufull[gi]
            local0 = []
            for a, b in intervals_of(cur, 1):
                starts = {a}
                ends = {b}
                for x in range(a, b + 1, 4):
                    starts.add(x)
                    ends.add(x)
                for delta in (1, 2, 3, 4, 6, 8, 12, 16, 24):
                    if a + delta <= b:
                        starts.add(a + delta)
                    if b - delta >= a:
                        ends.add(b - delta)
                if not (a == 0 and st.s_init[gi] > 0.5):
                    u = cur[:]
                    for t in range(a, b + 1):
                        u[t] = 0
                    add(u, 0, 'rmblk')
                for aa in sorted(starts):
                    if aa <= a:
                        continue
                    u = cur[:]
                    for t in range(aa, b + 1):
                        u[t] = 0
                    local0.append((pattern_delta(gi, u), u, aa, b))
                if not (a == 0 and st.s_init[gi] > 0.5):
                    for bb in sorted(ends):
                        if bb >= b:
                            continue
                        u = cur[:]
                        for t in range(a, bb + 1):
                            u[t] = 0
                        local0.append((pattern_delta(gi, u), u, a, bb))
                ss = [x for x in sorted(starts) if a < x <= b]
                ee = [x for x in sorted(ends) if a <= x < b]
                for aa in ss[:12]:
                    for bb in ee:
                        if bb < aa:
                            continue
                        u = cur[:]
                        for t in range(aa, bb + 1):
                            u[t] = 0
                        local0.append((pattern_delta(gi, u), u, aa, bb))
            local0.sort(key=lambda x: x[0])
            for sc, u, aa, bb in local0[:14]:
                add(u, 0, f'off{aa}-{bb}')

            local1 = []
            for a, b in intervals_of(cur, 0):
                starts = {a}
                ends = {b}
                for x in range(a, b + 1, 4):
                    starts.add(x)
                    ends.add(x)
                for delta in (1, 2, 3, 4, 6, 8, 12, 16, 24):
                    if a + delta <= b:
                        starts.add(a + delta)
                    if b - delta >= a:
                        ends.add(b - delta)
                u = cur[:]
                for t in range(a, b + 1):
                    u[t] = 1
                add(u, 1, 'fillgap')
                ss = sorted(starts)
                ee = sorted(ends)
                for aa in ss[:14]:
                    for bb in ee:
                        if bb < aa:
                            continue
                        u = cur[:]
                        for t in range(aa, bb + 1):
                            u[t] = 1
                        local1.append((pattern_delta(gi, u), u, aa, bb))
            local1.sort(key=lambda x: x[0])
            for sc, u, aa, bb in local1[:14]:
                add(u, 1, f'on{aa}-{bb}')
            if not any(cur):
                add([1] * T, 1, 'allon')

        cands.sort(key=lambda x: x[0])
        top = cands[:450]
        offs = [x for x in cands if x[1] == 0][:90]
        ons = [x for x in cands if x[1] == 1][:90]
        pairs = []
        pair_counts = {}
        off_items = [(x, {t for t in range(T) if x[3][t] != ufull[x[2]][t]}) for x in offs]
        on_items = [(y, {t for t in range(T) if y[3][t] != ufull[y[2]][t]}) for y in ons]
        for x, xc in off_items:
            for y, yc in on_items:
                if x[2] == y[2]:
                    continue
                if not (xc & yc) or len(xc & yc) < 0.5 * max(len(xc), len(yc)):
                    continue
                ukey = (min(x[2], y[2]), max(x[2], y[2]))
                if pair_counts.get(ukey, 0) >= 3:
                    continue
                if not margin_ok([(x[2], x[3]), (y[2], y[3])]):
                    continue
                pair_counts[ukey] = pair_counts.get(ukey, 0) + 1
                pairs.append((x[0] + y[0], x, y))
        pairs.sort(key=lambda z: z[0])
        seenp = set()
        npair = 0
        for sc, x, y in pairs:
            key = ((x[2], tuple(x[3])), (y[2], tuple(y[3])))
            if key in seenp:
                continue
            if sc > 25000 and npair > 15:
                break
            seenp.add(key)
            npair += 1
            top.append((sc, 'pair', x, y, None))
            if npair >= 100:
                break
        top.sort(key=lambda x: x[0])
        return top

    refresh_state(best_cv, best_rd)
    refresh_base_margins(best_cv)
    tstart = time.monotonic()
    pending = {}
    accepted = 0
    rounds = 0
    tested = 0
    try:
        while time.monotonic() - tstart < budget and time.monotonic() < deadline and rounds < 4:
            cands = generate_patterns()
            if rounds == 0 and os.environ.get('SCUC_DEBUG'):
                sys.stderr.write(f'EXT cands={len(cands)} t={time.monotonic()-tstart:.1f}\n')
            acc_round = 0
            for item in cands:
                if time.monotonic() - tstart > budget or time.monotonic() > deadline - 1.0:
                    break
                if item[1] == 'pair':
                    score, _, x, y, _ = item
                    changes = [(x[2], x[3]), (y[2], y[3])]
                else:
                    score, op, gi, pat, meta = item
                    changes = [(gi, pat)]
                affected = {gi for gi, _ in changes}
                for pgi, (pidx, pvv) in list(pending.items()):
                    h.changeColsBounds(len(pidx), pidx, pvv, pvv)
                pending.clear()
                trial_units = {}
                for gi, pat in changes:
                    if pat != ufull[gi]:
                        trial_units[gi] = pat
                if not trial_units:
                    continue
                for gi, pat in trial_units.items():
                    ii, vv = pattern_bins(gi, pat)
                    h.changeColsBounds(len(ii), ii, vv, vv)
                now = time.monotonic()
                trial_cap = min(3.0, max(0.3, min(tstart + budget, deadline - 1.0) - now))
                wall_stop[0] = now + trial_cap
                try:
                    h.setOptionValue('time_limit', h.getRunTime() + trial_cap + 0.25)
                except Exception:
                    pass
                h.run()
                info = h.getInfo()
                status = h.getModelStatus()
                if status in (highspy.HighsModelStatus.kInterrupt, highspy.HighsModelStatus.kTimeLimit):
                    try:
                        reset_ext_guard()
                    except Exception:
                        pass
                tested += 1
                feasible_trial = (status == highspy.HighsModelStatus.kOptimal or
                                  (status == highspy.HighsModelStatus.kTimeLimit and
                                   info.primal_solution_status == highspy.kSolutionStatusFeasible))
                min_gain = max(150.0, 1e-6 * abs(best_obj)) if best_obj > 1e6 else 1e-3
                if feasible_trial and info.objective_function_value < best_obj - min_gain:
                    best_obj = float(info.objective_function_value)
                    prev_u = {gi: ufull[gi][:] for gi in trial_units}
                    for gi, pat in trial_units.items():
                        ufull[gi] = pat[:]
                    ls_sol = h.getSolution()
                    best_cv = list(ls_sol.col_value)
                    if getattr(ls_sol, 'dual_valid', False):
                        best_rd = list(ls_sol.row_dual)
                    pending.clear()
                    accepted += 1
                    acc_round += 1
                    refresh_state(best_cv, best_rd)
                    refresh_base_margins(best_cv)
                    if os.environ.get('SCUC_DEBUG'):
                        moves = [(st.real_gens[gi], next((t for t in range(T) if pat[t] != prev_u[gi][t]), -1))
                                 for gi, pat in trial_units.items()]
                        sys.stderr.write(f'EXT ACC {tested} pred={score:.0f} obj={best_obj:.2f} {moves} t={time.monotonic()-tstart:.1f}\n')
                else:
                    for gi, _ in trial_units.items():
                        oi, ovv = pattern_bins(gi, ufull[gi])
                        pending[gi] = (oi, ovv)
            rounds += 1
            if acc_round == 0:
                break
        for pgi, (pidx, pvv) in list(pending.items()):
            h.changeColsBounds(len(pidx), pidx, pvv, pvv)
        pending.clear()
        if os.environ.get('SCUC_DEBUG'):
            sys.stderr.write(f'EXT DONE tested={tested} accepted={accepted} rounds={rounds} obj={best_obj:.2f} time={time.monotonic()-tstart:.1f}\n')
        if accepted == 0:
            return res, u_full
        return {
            'names': names,
            'row_names': res['row_names'],
            'col_value': list(best_cv),
            'row_dual': best_rd,
            'objective': float(best_obj),
            'h': h,
        }, ufull
    except Exception as _exc:
        if os.environ.get('SCUC_DEBUG'):
            sys.stderr.write(f'EXT EXC {_exc!r} tested={tested} accepted={accepted}\n')
        try:
            for pgi, (pidx, pvv) in list(pending.items()):
                h.changeColsBounds(len(pidx), pidx, pvv, pvv)
        except Exception:
            pass
        pending.clear()
        if accepted > 0:
            return {
                'names': names,
                'row_names': res['row_names'],
                'col_value': list(best_cv),
                'row_dual': best_rd,
                'objective': float(best_obj),
                'h': h,
            }, ufull
        return res, u_full


def validate_solution(m, xval):
    maxb = 0.0
    for i, v in enumerate(xval):
        lo = m.lb[i]
        hi = m.ub[i]
        if math.isfinite(lo):
            maxb = max(maxb, lo - v)
        if math.isfinite(hi):
            maxb = max(maxb, v - hi)
        if m.isint[i]:
            maxb = max(maxb, abs(v - round(v)))
    maxr = 0.0
    worst = None
    for ri in range(len(m.row_names)):
        if m.row_names[ri] == 'OBJ':
            continue
        act = 0.0
        for c, coef in m.rows[ri]:
            act += xval[c] * coef
        typ = m.row_type[ri]
        rhs = m.row_rhs[ri]
        if typ == 'L':
            viol = act - rhs
        elif typ == 'G':
            viol = rhs - act
        else:
            viol = abs(act - rhs)
        if viol > maxr:
            maxr = viol
            worst = (m.row_names[ri], typ, act, rhs)
    return maxb, maxr, worst


def main():
    def dbg(msg):
        if os.environ.get('SCUC_DEBUG'):
            sys.stderr.write(f'{msg} t={time.monotonic()-START_TIME:.1f}\n')

    if len(sys.argv) < 3:
        return 1
    raw_input = sys.argv[1]
    input_path = os.path.join(raw_input, 'model.mps') if os.path.isdir(raw_input) else raw_input
    output_path = Path(sys.argv[2])
    m = parse_mps(input_path)
    st = prepare_structure(m)
    tmpdir = tempfile.mkdtemp(prefix='.scuc_', dir=os.getcwd())

    # 1) Batch schedule MIP
    batch_rem = DEADLINE - time.monotonic()
    batch_tl = min(6.0, max(1.0, batch_rem * 0.04))
    try:
        starts = build_batch_schedule(m, st, tmpdir, batch_tl)
    except Exception:
        # minimal fallback
        starts = {b: (st.batch_starts[b][0] if st.batch_starts[b] else 0) for b in st.batch_ids}
    dbg('batch done')

    # 2) Rolling-horizon detailed MIP with bounded primary budget and fallbacks
    primary_mode = os.environ.get('SCUC_COST_MODE', 'heur')
    gap1 = float(os.environ.get('SCUC_GAP1', '0.005'))
    total_rem = DEADLINE - time.monotonic()
    primary_cap = float(os.environ.get('SCUC_PRIMARY_CAP', '165'))
    primary_deadline = min(DEADLINE - 115.0, time.monotonic() + max(90.0, min(primary_cap, total_rem - 120.0)))
    rolled = solve_rolling(m, st, starts, tmpdir, cost_mode=primary_mode,
                           kstep_init=int(os.environ.get('SCUC_KSTEP', '4')),
                           gap_override=gap1, roll_deadline=primary_deadline, reserve_final=8.0,
                           win_cap=8.0, h_init=16)
    if rolled is None:
        # Reliable fallback: looser gap, full remaining budget
        fb_deadline = min(DEADLINE - 50.0, time.monotonic() + max(80.0, DEADLINE - time.monotonic() - 56.0))
        rolled = solve_rolling(m, st, starts, tmpdir, cost_mode=primary_mode,
                               kstep_init=4, gap_override=0.1, roll_deadline=fb_deadline, reserve_final=8.0,
                               win_cap=11.0, h_init=20)
    if rolled is None:
        alt_mode = os.environ.get('SCUC_ALT_MODE', 'hot' if primary_mode != 'hot' else 'heur')
        fb2_deadline = min(DEADLINE - 35.0, time.monotonic() + max(55.0, DEADLINE - time.monotonic() - 40.0))
        rolled = solve_rolling(m, st, starts, tmpdir, cost_mode=alt_mode,
                               kstep_init=4, gap_override=0.5, roll_deadline=fb2_deadline, reserve_final=8.0,
                               win_cap=14.0, h_init=24)
    if rolled is None:
        fb3_deadline = min(DEADLINE - 20.0, DEADLINE - 15.0)
        rolled = solve_rolling(m, st, starts, tmpdir, cost_mode='hot',
                               kstep_init=4, gap_override=0.5, roll_deadline=fb3_deadline,
                               reserve_final=8.0, win_cap=14.0, h_init=24, zero_objective=True)
    if rolled is None:
        return 2
    u_full, p_full = rolled

    if os.environ.get('SCUC_DEBUG'):
        sys.stderr.write(f'pass1 mode={primary_mode} complete at t={time.monotonic()-START_TIME:.1f}\n')
    # 3) Full fixed LP on original model
    overrides = build_overrides(m, st, u_full, starts)
    rem = DEADLINE - time.monotonic()
    res = solve_original_fixed(m, input_path, overrides, min(35.0, max(4.0, rem - 2.0)))
    if res is None:
        return 3
    dbg(f'fixed LP obj={res["objective"]:.2f}')

    # 3b) Portfolio refinement with the alternate startup-cost mode when time permits
    rem = DEADLINE - time.monotonic()
    if rem > 105.0 and os.environ.get('SCUC_TWO_PASS', '0') != '0':
        alt_mode = os.environ.get('SCUC_ALT_MODE', 'hot' if primary_mode != 'hot' else 'heur')
        p2_deadline = min(DEADLINE - 75.0, time.monotonic() + 32.0)
        rolled2 = solve_rolling(m, st, starts, tmpdir, cost_mode=alt_mode, seed_u=None,
                                roll_deadline=p2_deadline,
                                kstep_init=int(os.environ.get('SCUC_P2_KSTEP', '12')),
                                reserve_final=4.0, gap_override=0.1, win_cap=8.0, h_init=16,
                                max_rollbacks=3, retry_cap=1.0, start_only=True)
        if rolled2 is None:
            rem = DEADLINE - time.monotonic()
            if rem > 50.0:
                p2b_deadline = min(DEADLINE - 65.0, time.monotonic() + 40.0)
                rolled2 = solve_rolling(m, st, starts, tmpdir, cost_mode=alt_mode, seed_u=None,
                                        roll_deadline=p2b_deadline, kstep_init=8,
                                        reserve_final=3.0, gap_override=0.1, win_cap=8.0, h_init=16,
                                        max_rollbacks=3, retry_cap=1.0, start_only=True)
        if rolled2 is not None:
            u2, _ = rolled2
            ov2 = build_overrides(m, st, u2, starts)
            rem2 = DEADLINE - time.monotonic()
            res2 = solve_original_fixed(m, input_path, ov2, min(25.0, max(3.0, rem2 - 25.0)))
            if os.environ.get('SCUC_DEBUG'):
                sys.stderr.write(f'pass2 mode={alt_mode} obj={res2["objective"] if res2 is not None else None} base={res["objective"]} t={time.monotonic()-START_TIME:.1f}\n')
            if res2 is not None and res2['objective'] < res['objective']:
                u_full = u2
                overrides = ov2
                res = res2
                dbg(f'pass2 accepted obj={res["objective"]:.2f}')

    ls_mode = os.environ.get('SCUC_LS_MODE', 'hybrid')
    ls_enabled = (ls_mode in ('stage1', 'extended', 'hybrid') and
                  os.environ.get('SCUC_LOCAL_SEARCH', '1') != '0')
    # 4) Optional hydro/storage price optimization when local search will not run
    rem = DEADLINE - time.monotonic()
    if rem > 20.0 and (not ls_enabled or os.environ.get('SCUC_HYDRO_PRE', '0') == '1'):
        try:
            pre_cap = float(os.environ.get('SCUC_HYDRO_PRE_CAP', '12'))
            pre_deadline = min(DEADLINE - 3.0, time.monotonic() + pre_cap)
            improved = optimize_hydro_storage(m, st, input_path, u_full, starts, res, tmpdir, pre_deadline)
            if improved is not None and improved['objective'] < res['objective']:
                res = improved
                dbg(f'hydro1 accepted obj={res["objective"]:.2f}')
        except Exception:
            pass

    # 4b) Warm-started local search over thermal commitment blocks
    rem = DEADLINE - time.monotonic()
    ls_budget = min(150.0, max(0.0, rem - 28.0))
    ls_start = time.monotonic()
    if ls_budget > 4.0 and ls_enabled:
        def run_ls_plan(plan, r0, u0, total_budget):
            r_cur = r0
            u_cur = u0
            st_start = time.monotonic()
            for idx, cfg in enumerate(plan):
                stage, frac = cfg[0], cfg[1]
                max_acc = cfg[2] if len(cfg) > 2 else 10**9
                now = time.monotonic()
                rem_now = DEADLINE - now
                budget_left = max(0.0, total_budget - (now - st_start))
                remaining_frac = sum(c[1] for c in plan[idx:])
                stage_budget = min(budget_left, max(0.0, rem_now - 28.0)) * frac / max(1e-9, remaining_frac)
                if stage_budget <= 3.0:
                    continue
                try:
                    if stage == 'thermal':
                        r2, u2 = local_search_thermal(m, st, r_cur, u_cur, stage_budget, DEADLINE - 20.0, max_accepts=max_acc)
                    else:
                        r2, u2 = local_search_extended(m, st, r_cur, u_cur, stage_budget, DEADLINE - 20.0)
                    if r2 is not None and r2['objective'] < r_cur['objective']:
                        r_cur = r2
                        u_cur = u2
                        dbg(f'ls{idx} {stage} branch accepted obj={r_cur["objective"]:.2f}')
                except Exception:
                    pass
            return r_cur, u_cur

        if ls_mode == 'stage1':
            plan = [('thermal', 1.0)]
        elif ls_mode == 'extended':
            plan = [('extended', 1.0)]
        elif os.environ.get('SCUC_LS_ORDER', 'ext_old_ext') == 'portfolio':
            plan = None
        elif os.environ.get('SCUC_LS_ORDER', 'ext_old_ext') == 'ext_first':
            plan = [('extended', 0.5), ('thermal', 0.5)]
        elif os.environ.get('SCUC_LS_ORDER', 'ext_old_ext') == 'ext_old_ext':
            plan = [('extended', 0.40), ('thermal', 0.25), ('extended', 0.35)]
        elif os.environ.get('SCUC_LS_ORDER', 'ext_old_ext') == 'warm_ext':
            plan = [('thermal', 0.10, 7), ('extended', 0.45), ('thermal', 0.22), ('extended', 0.23)]
        elif os.environ.get('SCUC_LS_ORDER', 'ext_old_ext') == 'ext_balanced':
            plan = [('extended', 0.35), ('thermal', 0.30), ('extended', 0.35)]
        else:
            plan = [('thermal', 0.50), ('extended', 0.50)]
        if plan is not None:
            res, u_full = run_ls_plan(plan, res, u_full, ls_budget)
        else:
            base_u = [row[:] for row in u_full]
            base_ov = {}
            for i, nm in enumerate(res['names']):
                oi = m.col_ids.get(nm)
                if oi is not None and m.isint[oi]:
                    v = float(round(res['col_value'][i]))
                    if math.isfinite(m.lb[oi]):
                        v = max(v, m.lb[oi])
                    if math.isfinite(m.ub[oi]):
                        v = min(v, m.ub[oi])
                    base_ov[nm] = v
            usable = max(0.0, ls_budget - 6.0)
            b0 = usable * 0.5
            rA, uA = run_ls_plan([('thermal', 0.55), ('extended', 0.45)], res, u_full, b0)
            rem_b = max(0.0, ls_budget - (time.monotonic() - ls_start))
            rem_b = min(rem_b, max(0.0, DEADLINE - time.monotonic() - 28.0))
            rB0 = solve_original_fixed(m, input_path, base_ov, min(10.0, max(3.0, rem_b - 2.0))) if rem_b > 8.0 else None
            if rB0 is not None:
                rem_b = max(0.0, ls_budget - (time.monotonic() - ls_start))
                rem_b = min(rem_b, max(0.0, DEADLINE - time.monotonic() - 28.0))
                rB, uB = run_ls_plan([('extended', 0.40), ('thermal', 0.25), ('extended', 0.35)],
                                     rB0, [row[:] for row in base_u], rem_b)
            else:
                rB, uB = res, u_full
            options = [(res['objective'], res, u_full),
                       (rA['objective'], rA, uA),
                       (rB['objective'], rB, uB)]
            _, res, u_full = min(options, key=lambda x: x[0])
            for _, rr, _ in options:
                if rr is not res:
                    rr['h'] = None
            options = None
            dbg(f'portfolio picked obj={res["objective"]:.2f} A={rA["objective"]:.2f} B={rB["objective"]:.2f}')

    # 4c) Re-optimize hydro/storage auxiliary binaries for the final commitment.
    rem = DEADLINE - time.monotonic()
    if rem > 16.0 and res.get('row_dual') is not None:
        try:
            aux_deadline = min(DEADLINE - 8.0, time.monotonic() + 16.0)
            improved = optimize_hydro_storage(m, st, input_path, u_full, starts, res, tmpdir, aux_deadline)
            if improved is not None and improved['objective'] < res['objective']:
                res = improved
                dbg(f'hydro2 accepted obj={res["objective"]:.2f}')
        except Exception:
            pass
    dbg(f'pre-validate obj={res["objective"]:.2f}')

    # 5) Map and validate
    names = res['names']
    cv = res['col_value']
    xval = [0.0] * len(m.col_names)
    name_to_orig = m.col_ids
    for i, nm in enumerate(names):
        oi = name_to_orig.get(nm)
        if oi is not None:
            xval[oi] = float(cv[i])
    maxb, maxr, worst = validate_solution(m, xval)
    if maxr > 1e-6 or maxb > 1e-6:
        # Re-solve the fixed continuous problem for the final commitments.
        rem = DEADLINE - time.monotonic()
        if rem > 6.0:
            cur_ov = {}
            for i, nm in enumerate(m.col_names):
                if m.isint[i]:
                    v = float(round(xval[i]))
                    if math.isfinite(m.lb[i]):
                        v = max(v, m.lb[i])
                    if math.isfinite(m.ub[i]):
                        v = min(v, m.ub[i])
                    cur_ov[nm] = v
            res2 = solve_original_fixed(m, input_path, cur_ov, min(20.0, rem - 2.0))
            if res2 is not None:
                cv2 = res2['col_value']
                xval2 = [0.0] * len(m.col_names)
                for i, nm in enumerate(res2['names']):
                    oi = name_to_orig.get(nm)
                    if oi is not None:
                        xval2[oi] = float(cv2[i])
                b2, r2, w2 = validate_solution(m, xval2)
                if r2 <= 1e-6 and b2 <= 1e-6 and (r2 < maxr or b2 < maxb):
                    xval = xval2
                    maxb, maxr, worst = b2, r2, w2
    if maxr > 1e-6 or maxb > 1e-6:
        sys.stderr.write(f'validation failed: bound={maxb} row={maxr} worst={worst}\n')
        return 4

    # Atomic JSON write
    output_path.parent.mkdir(parents=True, exist_ok=True)
    out = {}
    for i, nm in enumerate(m.col_names):
        v = xval[i]
        if not math.isfinite(v):
            v = 0.0
        if v == 0.0:
            continue
        out[nm] = v
    tmp = output_path.parent / (output_path.name + f'.tmp.{os.getpid()}')
    with open(tmp, 'w') as f:
        json.dump(out, f, allow_nan=False, separators=(',', ':'))
    os.replace(tmp, output_path)
    return 0


if __name__ == '__main__':
    sys.exit(main())
