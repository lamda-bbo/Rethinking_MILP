"""Two smaller mixed integer problems for day-ahead scheduling."""
from gurobipy import LinExpr, quicksum

from units import T, Z, baseload, bounds, combine, startcost


def coarse_options(a):
    if a.kind == 0:
        return baseload(a)
    if a.initial:
        seqs = [(), (2,), (84,), (88,), (92,)]
        seqs.extend((t,) for t in (12, 24, 28, 32, 36, 40, 48, 80))
        seqs.extend((t-28, t) for t in (56, 60, 64, 68, 72))
        seqs.extend((2, t) for t in (48, 56, 60, 64, 68, 72))
        return seqs
    return [()] + [(t,) for t in range(0, 77, 4)]


def avg(x, h):
    return sum(x[4*h:4*h+4])*.25


def assign_jobs(d, seconds):
    """Pick initial batch start times on an hourly grid.

    Allow commitment fractions at this stage. Retain the quarter-hour
    peaks, including the headroom lost during starts and stops.
    """
    with d.model_for_search() as m:
        hr = range(24)
        busy = [[[] for h in hr] for z in range(Z)]
        power = [[LinExpr() for h in hr] for z in range(Z)]
        load = [LinExpr() for h in hr]
        choices = []
        for b in d.batch:
            options = {k: m.addVar(vtype="B") for k in b.choices if k%4 == 0}
            choices.append(options)
            m.addLConstr(quicksum(options.values()) == 1.)
            for k, v in options.items():
                for j in range(b.n//4):
                    h = k//4+j
                    busy[b.z][h].append(v)
                    p = avg(b.p, j)
                    power[b.z][h].add(v, p)
                    load[h].add(v, p)
        for line in busy:
            for active in line:
                if len(active) > 1:
                    m.addLConstr(quicksum(active) <= 1)

        cap = [LinExpr() for t in range(T)]
        supply = [[LinExpr() for h in hr] for z in range(Z)]
        pool = [LinExpr() for h in hr]
        for z in range(Z):
            for kind in range(2):
                group = [a for a in d.gen if a.z == z and a.kind == kind]
                if kind == 1:
                    group = [combine(sub) for initial in (0, 1)
                             if (sub := [a for a in group if a.initial == initial])]
                    slope = sum(a.full-a.min for a in group)/sum(a.hi-a.lo for a in group)
                else:
                    slope = sum(a.b[1]*a.hi for a in group)/sum(a.hi for a in group)
                L, H, U, R = [[LinExpr() for h in hr] for _ in range(4)]
                for a in group:
                    y = []
                    for s in coarse_options(a):
                        u, lo, hi, up, available = bounds(a, s)
                        intercept = a.full - a.hi*slope
                        if kind == 1:
                            intercept = .35*(a.min-a.lo*slope) + .65*intercept
                        v = m.addVar(ub=1., obj=startcost(a, s)+sum(u)*intercept)
                        y.append(v)
                        for t in range(T):
                            if u[t]:
                                cap[t].add(v, available[t])
                        for h in hr:
                            if any(u[4*h:4*h+4]):
                                L[h].add(v, avg(lo, h))
                                H[h].add(v, avg(hi, h))
                                U[h].add(v, avg(up, h))
                                R[h].add(v, avg(available, h))
                    m.addLConstr(quicksum(y) == 1.)
                for h in hr:
                    p = m.addVar(obj=slope*4)
                    r = m.addVar()
                    m.addLConstr(p >= L[h])
                    m.addLConstr(p <= H[h])
                    m.addLConstr(r+p <= R[h])
                    m.addLConstr(r <= U[h])
                    supply[z][h] += p
                    pool[h] += r

        battery = sum(b.power for b in d.B)
        need = [d.req[t]-battery+sum(d.load[z][t]-d.hydro[z][t] for z in range(Z))
                for t in range(T)]
        prev = [b.start for b in d.B]
        for h in hr:
            imports = d.imports(m)
            for z in range(Z):
                b = d.B[z]
                soc = m.addVar(lb=b.end if h == 23 else 0., ub=b.cap)
                ch = m.addVar(ub=b.power, obj=4*b.cch)
                dis = m.addVar(ub=b.power, obj=4*b.cdis)
                m.addLConstr(soc == prev[z]+4*b.ch*ch-4*b.dis*dis)
                prev[z] = soc
                m.addLConstr(ch+dis <= b.power)
                r = m.addVar(ub=b.power)
                m.addLConstr(r+dis <= b.power)
                m.addLConstr(b.dis*r <= soc+b.dis*ch)
                pool[h] += r
                cur = m.addVar(ub=avg(d.curt[z], h), obj=d.curt_cost*4)
                # Price extra power and reserve in this approximation so
                # the model can plan for peaks outside the two main classes.
                pos = m.addVar(obj=360.)
                neg = m.addVar(obj=400.)
                target = avg(d.load[z], h)-avg(d.hydro[z], h)
                m.addLConstr(supply[z][h]+imports[z]+dis-ch+pos-neg-cur-power[z][h] == target)
            shortage = m.addVar(obj=280.)
            m.addLConstr(pool[h]+shortage-load[h]*d.rate_up >= avg(d.req, h))
            slack = m.addVar(obj=120.)
            for t in range(4*h, 4*h+4):
                m.addLConstr(cap[t]+slack-load[h]*(1.+d.rate_up) >= need[t])
        m.Params.MIPGap = 1e-5
        if not d.solve(m, seconds):
            return None
        return tuple(max(y, key=lambda k: y[k].X) for y in choices)


def capdata(a, s):
    """The three incremental power segments for a commitment trajectory.

    Filling the last segment consumes one MW of reserve per MW produced.
    A ramp limit may clip any segment, shortening it or removing it.
    """
    u, lo, hi, reserve, cap = bounds(a, s)
    first, second, third = [], [], []
    fc = startcost(a, s)
    for t in range(T):
        if u[t]:
            fc += max(a.a[0]+a.b[0]*lo[t], a.a[1]+a.b[1]*lo[t])
        x0 = min(hi[t], max(lo[t], a.mid))
        x1 = max(x0, min(hi[t], cap[t]-reserve[t]))
        first.append(x0-lo[t])
        second.append(x1-x0)
        third.append(hi[t]-x1)
    return fc, cap, lo, first, second, third, reserve


def blocks(critical):
    cuts = set(range(0, T+1, 4)) | {1}
    for t in critical:
        cuts.add(t)
        cuts.add(t+1)
    ordered = sorted(cuts)
    return [range(t, e) for t, e in zip(ordered, ordered[1:])]


def mix(y, coeffs):
    # Use the most common coefficient as the constant part of this
    # expression since the variables in y always sum to one.
    if len(y) == 1:
        return coeffs[0]
    base = max(set(coeffs), key=coeffs.count)
    if all(abs(x-base) < 1.e-8 for x in coeffs):
        return base
    return LinExpr([x-base for x in coeffs], list(y.values())) + base


def average(v, block):
    return sum(v[i] for i in block)/len(block)


def thermal_groups(d):
    units = [a for a in d.gen if a.kind or a.off]
    for z in range(Z):
        fixed = [a for a in d.gen if not a.kind and not a.off and a.z == z]
        if fixed:
            units.append(combine(fixed))
    return sorted(units, key=lambda a: a.num)


def select(d, batch, menus, seconds, critical, radius=0, start=None):
    """Select individual schedules and optionally move the batch starts."""
    with d.model_for_search() as m:
        row = blocks(critical)
        y = [{} for _ in d.gen]
        jb = []
        batch_p = [[LinExpr() for t in range(T)] for z in range(Z)]
        busy = [[[] for t in range(T)] for z in range(Z)]
        pool = [LinExpr() for h in row]
        cap = [LinExpr() for t in range(T)]
        supply = [[LinExpr() for h in row] for z in range(Z)]
        start_times = [set() for _ in range(Z)]
        for b, k in zip(d.batch, batch):
            candidates = [t for t in b.choices if abs(t-k) <= radius and (t == k or t%4 == 0)]
            top = {}
            if len(candidates) > 1:
                for t in candidates:
                    v = top[t] = m.addVar(vtype="B")
                    if start:
                        v.Start = int(t == k)
                m.addLConstr(quicksum(top.values()) == 1)
            else:
                top = {k: 1.}
            jb.append(top)
            for t, v in top.items():
                start_times[b.z].add(t)
                for j, p in enumerate(b.p, t):
                    batch_p[b.z][j] += p*v
                    busy[b.z][j].append(v)
        for z in range(Z):
            for t in range(T):
                if len(busy[z][t]) > 1 and t in start_times[z]:
                    m.addLConstr(quicksum(busy[z][t]) <= 1.)

        for a in thermal_groups(d):
            g = a.num
            menu = menus[g]
            if len(menu) == 1 and not menu[0] and not a.initial:
                continue
            opts = [capdata(a, s) for s in menu]
            group = y[g]
            for s, info in zip(menu, opts):
                v = group[s] = m.addVar(vtype="B", obj=info[0])
                if start:
                    v.Start = int(start[g] == s)
            m.addLConstr(quicksum(group.values()) == 1.)
            for t in range(T):
                cap[t] += mix(group, [r[1][t] for r in opts])
            for h, B in enumerate(row):
                base = [average(r[2], B) for r in opts]
                if not any(base):
                    continue
                supply[a.z][h] += mix(group, base)
                pool[h] += mix(group, [average(r[6], B) for r in opts])
                for k in (3, 4, 5):
                    upper = mix(group, [average(r[k], B) for r in opts])
                    cost = a.b[int(k > 3)]*len(B)
                    if isinstance(upper, float):
                        if upper < 1.e-6:
                            continue
                        v = m.addVar(obj=cost, ub=upper)
                    else:
                        v = m.addVar(obj=cost)
                        m.addLConstr(v <= upper)
                    supply[a.z][h] += v
                    if k == 5:
                        pool[h] -= v
        prev = [b.start for b in d.B]
        for h, B in enumerate(row):
            imports = d.imports(m)
            for z in range(Z):
                b = d.B[z]
                soc = m.addVar(lb=b.end if h == len(row)-1 else 0., ub=b.cap)
                ch = m.addVar(ub=b.power, obj=len(B)*b.cch)
                dis = m.addVar(ub=b.power, obj=len(B)*b.cdis)
                m.addLConstr(soc == prev[z]+len(B)*(b.ch*ch-b.dis*dis))
                prev[z] = soc
                m.addLConstr(ch+dis <= b.power)
                r = m.addVar(ub=b.power)
                m.addLConstr(r+dis <= b.power)
                m.addLConstr(b.dis*r <= soc+b.dis*ch)
                pool[h] += r
                cur = m.addVar(ub=average(d.curt[z], B), obj=d.curt_cost*len(B))
                add = average(batch_p[z], B)
                supply[z][h] += dis-ch+imports[z]-cur-add
                m.addLConstr(supply[z][h] == average(d.load[z], B)-average(d.hydro[z], B))
                pool[h] -= d.rate_up*add
            m.addLConstr(pool[h] >= average(d.req, B))

        for t in range(T):
            load = quicksum(batch_p[z][t] for z in range(Z))
            need = d.req[t]+sum(d.load[z][t]-d.hydro[z][t]-d.B[z].power for z in range(Z))
            m.addLConstr(cap[t]-load*(1.+d.rate_up) >= need)

        m.Params.Cuts = 0
        m.Params.Symmetry = 0
        m.Params.MIPGap = 0
        m.Params.MIPGapAbs = 50
        m.Params.PoolSolutions = 20
        if not d.solve(m, seconds):
            return None
        seqs = [max(yg, key=lambda s: yg[s].X) if yg else () for yg in y]
        new = tuple(max(b, key=lambda s: b[s].X) if len(b) > 1 else next(iter(b)) for b in jb)
        return seqs, new
