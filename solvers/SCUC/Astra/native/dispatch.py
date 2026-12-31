"""Quarter-hour unit commitment relaxations and neighborhood subproblems."""

from gurobipy import Column, LinExpr, quicksum

from paths import alternatives, select_paths
from units import T, Z, bounds, onvec, startcost


def event(m, group):
    if not group:
        return 0
    if len(group) == 1:
        return group[0]
    x = m.addVar(ub=1.)
    m.addLConstr(x == quicksum(group))
    return x


def segment(m, flex, length, cost):
    x = m.addVar(ub=length, obj=cost)
    if not isinstance(flex, int):
        m.addLConstr(x <= length*flex)
    return x


class Dispatch:
    """Select one path per unit and dispatch continuously along that path.

    The search includes DC power flow, security limits and upward reserve.
    It relaxes storage modes and leaves downward reserve to final dispatch.
    """

    def __init__(self, d, batch, menus, m):
        self.d, self.m, self.batch = d, m, batch
        self.y = [{} for _ in d.gen]
        self.slack = []
        self.bal = []
        self.req = []
        self.charge = []
        gen = [[LinExpr() for t in range(T)] for z in range(Z)]
        pool = [LinExpr() for t in range(T)]
        for a in d.gen:
            self.unit(a, menus[a.num], gen[a.z], pool)
        demand, res = d.net_demand(batch)
        for b in d.B:
            self.storage(b, gen[b.z], pool)
        for t in range(T):
            imports = d.imports(m)
            bal = []
            for z in range(Z):
                cur = m.addVar(ub=d.curt[z][t], obj=d.curt_cost)
                shortage = m.addVar(obj=700.)
                surplus = m.addVar(obj=700.)
                self.slack.extend([shortage, surplus])
                supply = gen[z][t]+imports[z]-cur+shortage-surplus
                bal.append(m.addLConstr(supply == demand[z][t]-d.hydro[z][t]))
            self.bal.append(bal)
            slack = m.addVar(obj=500.)
            self.slack.append(slack)
            self.req.append(m.addLConstr(pool[t]+slack >= res[t]))
        m.update()

    def unit(self, a, menu, gen, pool):
        if len(menu) == 1 and not menu[0] and not a.initial:
            return
        m = self.m
        start = [[] for _ in range(T+1)]
        stop = [[] for _ in range(T+1)]
        y = self.y[a.num]
        for seq in menu:
            q = y[seq] = m.addVar(ub=1, obj=startcost(a, seq)+sum(onvec(a, seq))*a.min)
            state = a.initial
            for t in seq:
                (stop if state else start)[t].append(q)
                state = 1-state
        m.addLConstr(quicksum(y.values()) == 1)
        starts = [event(m, v) for v in start]
        stops = [event(m, v) for v in stop]
        u = a.initial
        count = u*len(menu)
        prev = None
        width = a.hi-a.lo
        split = a.mid-a.lo
        for t in range(T):
            old = u
            if start[t] or stop[t]:
                count += len(start[t])-len(stop[t])
                if count == 0:
                    u = 0
                elif count == len(menu):
                    u = 1
                else:
                    u = m.addVar(ub=1.)
                    m.addLConstr(u == old+starts[t]-stops[t])
            if not count:
                prev = None
                continue
            gen[t] += a.lo*u
            # Both the start period and the last period before a stop
            # are at minimum output. The remainder can provide headroom.
            if count == len(start[t])+len(stop[t+1]):
                if prev is not None and not isinstance(prev, int):
                    m.addLConstr(prev <= a.dn*(old-stops[t]))
                prev = 0
                continue
            flex = u-starts[t]-stops[t+1] if start[t] or stop[t+1] else u
            first = segment(m, flex, split, a.b[0])
            second = segment(m, flex, width-split-a.res, a.b[1])
            last = segment(m, flex, a.res, a.b[1])
            pool[t] += a.res*flex-last
            p = first+second+last
            if t == 0 and a.initial:
                m.addLConstr(p >= a.p0-a.dn-a.lo)
                m.addLConstr(p <= a.p0+a.up-a.lo)
            if prev is not None:
                run = old-stops[t]
                m.addLConstr(p-prev <= a.up*run)
                m.addLConstr(prev-p <= a.dn*run)
            if len(menu) > 1 and a.kind != 2:
                # The nearby startup and shutdown ramps bound output
                # even when multiple trajectories have fractional weights.
                losses = []
                for j in range(1, 4):
                    loss = width-j*a.up
                    if loss <= 1e-5:
                        break
                    if t >= j and start[t-j]:
                        losses.append(loss*starts[t-j])
                    if t+j < T and stop[t+j+1]:
                        losses.append(loss*stops[t+j+1])
                if losses:
                    m.addLConstr(p <= width*flex-quicksum(losses))
            prev = p
            gen[t] += p

    def storage(self, b, gen, pool):
        m = self.m
        prev = b.start
        self.charge.append([])
        for h in range(24):
            mode = m.addVar(ub=1)
            for t in range(4*h, 4*h+4):
                soc = m.addVar(lb=b.end if t == T-1 else 0., ub=b.cap)
                ch = m.addVar(ub=b.power, obj=b.cch)
                dis = m.addVar(ub=b.power, obj=b.cdis)
                m.addLConstr(soc == prev+b.ch*ch-b.dis*dis)
                prev = soc
                gen[t] += dis-ch
                ych = m.addVar(ub=1.)
                ydis = m.addVar(ub=1.)
                m.addLConstr(ych <= mode)
                m.addLConstr(ydis <= 1.-mode)
                m.addLConstr(ch <= b.power*ych)
                m.addLConstr(dis <= b.power*ydis)
                self.charge[-1].append(ych)
                r1 = m.addVar()
                r2 = m.addVar()
                m.addLConstr(r1+dis <= b.power*(1-ych))
                m.addLConstr(r2 <= ch)
                m.addLConstr(b.dis*r1+b.ch*r2 <= soc)
                pool[t] += r1+r2

    def move_jobs(self, alt):
        """Add the change in power and reserve caused by each possible move."""
        m = self.m
        d = self.d
        busy = [[LinExpr() for t in range(T)] for z in range(Z)]
        rhs = [LinExpr() for _ in range(T)]
        self.jvars = []
        for b, pos, choices in zip(d.batch, self.batch, alt):
            ys = {}
            for t in range(pos, pos+b.n):
                busy[b.z][t] += 1
            for newpos in choices:
                if pos == newpos:
                    continue
                lo = min(pos, newpos)
                hi = max(pos, newpos)+b.n
                delta, rows, diffs = [], [], []
                for t in range(lo, hi):
                    old = b.p[t-pos] if 0 <= t-pos < b.n else 0
                    new = b.p[t-newpos] if 0 <= t-newpos < b.n else 0
                    dif = new-old
                    if abs(dif) < 1.e-10:
                        continue
                    delta.extend([-dif, -dif*d.rate_up])
                    rows.extend([self.bal[t][b.z], self.req[t]])
                    diffs.append((t, dif))
                y = ys[newpos] = m.addVar(vtype="B", column=Column(delta, rows))
                y.Start = 0
                for t, dif in diffs:
                    rhs[t].add(y, (1+d.rate_up)*dif)
                for t in range(pos, pos+b.n):
                    if not newpos <= t < newpos+b.n:
                        busy[b.z][t] -= y
                for t in range(newpos, newpos+b.n):
                    if not pos <= t < pos+b.n:
                        busy[b.z][t] += y
            if len(ys) > 1:
                m.addLConstr(quicksum(ys.values()) <= 1.)
            self.jvars.append(ys)
        for line in busy:
            for expr in line:
                if expr.size():
                    m.addLConstr(expr <= 1.)
        return rhs

    def coverage(self, rhs):
        """Enforce available energy plus upward reserve on each trajectory."""
        d = self.d
        load, res = d.net_demand(self.batch)
        req = [sum(load[z][t]-d.hydro[z][t]-d.B[z].power for z in range(Z))+res[t]
               for t in range(T)]
        lhs = [LinExpr() for t in range(T)]
        for a, y in zip(d.gen, self.y):
            if not y:
                continue
            caps = [bounds(a, seq)[-1] for seq in y]
            for t in range(T):
                values = [r[t] for r in caps]
                base = max(set(values), key=values.count)
                req[t] -= base
                for v, x in zip(y.values(), values):
                    if abs(x-base) > 1e-7:
                        lhs[t].add(v, x-base)
        for t in range(T):
            for z in range(Z):
                lhs[t].add(self.charge[z][t], -d.B[z].power)
            self.m.addLConstr(lhs[t]-rhs[t] >= req[t])


def prepare(d, batch):
    """Price alternatives and identify periods to keep at full resolution."""
    options = [alternatives(a) for a in d.gen]
    with d.model_for_search() as m:
        q = Dispatch(d, batch, options, m)
        m.Params.Method = 2
        if not d.solve(m, 20) or m.Status != 2:
            return options, [group.copy() for group in options], []
        menus, wider = select_paths(q)
        peak = sorted(((max(c.Pi for c in q.bal[t]), t) for t in range(1, T)), reverse=True)
        grid = [t for p, t in peak[:2] if p > 17.]
        return menus, wider, grid


def near_jobs(d, batch, width, step=1):
    return [[t for t in b.choices if t != k and abs(t-k) <= width and (t-k)%step == 0]
            for b, k in zip(d.batch, batch)]


def refine(d, batch, seqs, alt, menus, seconds):
    with d.model_for_search() as m:
        q = Dispatch(d, batch, menus, m)
        for g, y in enumerate(q.y):
            if len(y) > 1:
                for k, v in y.items():
                    v.VType = "B"
                    v.Start = int(k == seqs[g])
        rhs = q.move_jobs(alt)
        m.setAttr("UB", q.slack, [0.]*len(q.slack))
        q.coverage(rhs)
        m.Params.Method = 2
        m.Params.Cuts = 0
        m.Params.Symmetry = 0
        m.Params.MIPGap = 0.
        m.Params.MIPGapAbs = 20.
        m.Params.PrePasses = 2
        if not d.solve(m, seconds):
            return None
        jobs = tuple(next((k for k, v in y.items() if v.X > .5), pos)
                     for y, pos in zip(q.jvars, batch))
        sol = [max(y, key=lambda k: y[k].X) if y else () for y in q.y]
        return m.ObjVal, sol, jobs
