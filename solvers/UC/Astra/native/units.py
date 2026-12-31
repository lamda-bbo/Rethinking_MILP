"""Unit-level tightening, and conditional cost bounds from a priced schedule."""
from math import inf
import gurobipy as gp


class Unrecognized(Exception):
    pass


def require(test):
    if not test:
        raise Unrecognized


def terms(model, row):
    expr = model.getRow(row)
    return {expr.getVar(k).index: expr.getCoeff(k) for k in range(expr.size())}


class Unit:
    """Read the unit's parameters and check the structure used by the reductions.

    The model itself retains all of the original unit constraints. The extra
    rows below rely on the segment variables being local to their own
    production equations and on the structure of the three-binary model.
    """
    def __init__(self, master, unit_id, ids, rows, rhs, sense):
        net = master.net
        model = master.m
        var = master.var
        H = self.H = net.h
        self.unit_id = unit_id

        def series(letter):
            return [ids[f'{letter}[{unit_id},{t}]'] for t in range(H)]

        self.p, self.r, self.u, self.y, self.z = map(series, 'pruyz')
        require(all(net.vt[j] == 'B' for j in self.u + self.y + self.z))
        require(all(net.vt[j] == 'C' and net.lo[j] >= 0 for j in self.p + self.r))
        self.x, self.k, self.limits, self.ramps = [], [], [], []
        self.no_stops = True
        base = [model.getCol(var[p]).getConstr(0).index for p in self.p]
        self.initial = rhs[base[0] - 3]
        require(self.initial in (0, 1))
        self.up = len(terms(model, rows[base[-1]-2])) - 1
        self.down = len(terms(model, rows[base[-1]-1])) - 1
        require(self.up > 0 and self.down > 0)

        def check(index, sign, value, coeffs):
            require(sense[index] == sign and rhs[index] == value)
            require(terms(model, rows[index]) == {j: v for j, v in coeffs.items() if v})

        for t, b in enumerate(base):
            p, r, u, y, z = self.p[t], self.r[t], self.u[t], self.y[t], self.z[t]
            transition = {u: 1, y: -1, z: 1}
            if t:
                transition[self.u[t-1]] = -1
            check(b-3, '=', 0 if t else self.initial, transition)
            up = {j: 1 for j in self.y[max(0, t+1-self.up):t+1]}
            down = {j: 1 for j in self.z[max(0, t+1-self.down):t+1]}
            check(b-2, '<', 0, up | {u: -1})
            check(b-1, '<', 1, down | {u: 1})

            prod = terms(model, rows[b])
            require(sense[b] == '=' and rhs[b] == 0 and prod.pop(p) == 1)
            lo = -prod.pop(u, 0)
            xs = sorted(prod, key=net.obj.__getitem__)
            for j in xs:
                require(net.name[j][0] == 'x' and prod[j] == -1 and net.lo[j] == 0
                        and net.vt[j] == 'C' and model.getCol(var[j]).size() == 1)
            self.x.append(xs)
            cap = terms(model, rows[b+1])
            hi = -cap.get(u, 0)
            startup = cap.get(y, 0)
            check(b+1, '<', 0, {p: 1, r: 1, u: -hi, y: startup})
            require(0 <= lo <= hi and startup >= 0)
            require(abs(hi - lo - sum(net.hi[j] for j in xs)) <= 1e-6)
            shutdown = 0
            if t+1 < H:
                nxt = self.z[t+1]
                shutdown = terms(model, rows[b+2]).get(nxt, 0)
                check(b+2, '<', 0, {p: 1, u: -hi, nxt: shutdown})
                require(shutdown >= 0)
                if hi-lo-shutdown >= -1e-7:
                    self.no_stops = False
            self.limits.append((lo, hi, hi-lo-startup, hi-lo-shutdown))
            if t or self.initial:
                first = b + (3 if t+1 < H else 2)
                for a in (first, first+1):
                    if sense[a] == '<' and model.getCoeff(rows[a], var[p]):
                        self.ramps.append(a)

            # Each of the first two cost categories must refer to exactly
            # the shutdowns in its own interval. Cold starts are unrestricted.
            kval = []
            if f'k{unit_id}_{t}_0' in ids:
                kval = [ids[f'k{unit_id}_{t}_{q}'] for q in range(3)]
                require(all(net.lo[j] == 0 and net.hi[j] == 1 and net.vt[j] == 'C'
                            for j in kval))
                require(kval == sorted(kval, key=net.obj.__getitem__))
                a = model.getCol(var[kval[0]]).getConstr(0).index
                check(a, '=', 0, {y: -1} | dict.fromkeys(kval, 1))
                for q, j in enumerate(kval):
                    require(model.getCol(var[j]).size() == (2 if q < 2 else 1))
                    if q < 2:
                        earlier = {self.z[s]: -1 for s in self.window(t, q)}
                        check(a+q+1, '<', 0, earlier | {j: 1})
            self.k.append(kval)
        require(all(self.k) or not any(self.k))

    def window(self, t, q):
        lag = self.down * (1 << q)
        return range(max(0, t-2*lag+1), max(0, t-lag+1))

    def strengthen(self, master):
        net, m, v = master.net, master.m, master.var
        for t, (lo, hi, su, sd) in enumerate(self.limits):
            u, y = v[self.u[t]], v[self.y[t]]
            nxt = v[self.z[t+1]] if t+1 < self.H else None
            if nxt is not None and sd < -1e-7:
                # Even minimum output exceeds the pre-shutdown limit.
                nxt.UB = 0
                sd = hi - lo
            # For given output, filling the least expensive segments first
            # preserves feasibility and cannot increase cost. Compute the
            # available part of each segment at a start and before a stop.
            for j in self.x[t]:
                width = net.hi[j]
                a = max(0., width-max(su, 0.))
                b = max(0., width-max(sd, 0.)) if nxt is not None else 0.
                expr = v[j] - width*u
                if b > 1e-8 and self.up == 1 and a > 1e-8:
                    # Both events can apply to the same hour.
                    m.addLConstr(expr + b*nxt, '<', 0.)
                elif b > 1e-8:
                    expr += b*nxt
                if a > 1e-8:
                    expr += a*y
                m.addLConstr(expr, '<', 0.)
                su -= width
                sd -= width
        if self.no_stops:
            if self.initial and net.hi[self.z[0]] == 0:
                for j in self.y:
                    v[j].UB = 0
            elif not self.initial:
                v[self.z[0]].UB = 0
        elif self.k[0]:
            self.match_starts(master)

    def match_starts(self, master):
        """Off intervals form a flow from stops to starts.

        A discounted start can always use the most recent shutdown because
        the prices increase with downtime. Each stop can supply at most one
        such start. Unmatched stops enter the cold pool after the last
        discount window. Stock at the horizon is allowed to be positive.
        """
        m, v = master.m, master.var
        matched = [gp.LinExpr() for t in range(self.H)]
        for t in range(self.H):
            for q in (0, 1):
                sources = self.window(t, q)
                if sources:
                    expr = gp.LinExpr()
                    for s in sources:
                        arc = m.addVar()
                        expr += arc
                        matched[s] += arc
                    m.addLConstr(expr, '=', v[self.k[t][q]])
        stock = 1 - self.initial
        for t in range(self.H):
            if matched[t].size():
                m.addLConstr(matched[t], '<', v[self.z[t]])
            s = t - 4*self.down
            if s >= 0:
                stock = stock + v[self.z[s]] - matched[s]
            stock = stock - v[self.k[t][2]]
            if t+1 < self.H:
                remaining = m.addVar()
                m.addLConstr(stock, '=', remaining)
                stock = remaining
            else:
                m.addLConstr(stock, '>', 0.)

    def price(self, net, cost, x, zeros, ones):
        """Minimize the repriced cost of a unit, conditional on its decisions.

        A path alternates maximal on and off intervals. Node 2t is a start
        in hour t, node 2t+1 a stop. Forward and backward shortest paths
        give the cheapest schedule using each node or interval.
        """
        H = self.H
        if self.no_stops and self.initial and net.hi[self.z[0]] == 0:
            return 0.
        if not any(hi for lo, hi, su, sd in self.limits):
            return 0.
        groups = (self.p, self.r, self.u, self.y, self.z, *self.x, *self.k)
        base = sum(x[j]*cost[j] for group in groups for j in group)

        def running(t, start, stop):
            lo, hi, su, sd = self.limits[t]
            p = cost[self.p[t]]
            r = min(0., cost[self.r[t]])
            room = max(0., su if start else hi-lo)
            val = cost[self.u[t]] + p*lo + r*room
            # The shutdown row caps production alone. The start row
            # limits production and reserve together.
            if stop:
                room = min(room, sd)
            for j in self.x[t]:
                if room <= 0:
                    break
                qty = min(net.hi[j], room)
                val += min(0., cost[j]+p-r)*qty
                room -= qty
            return val

        normal = [running(t, False, False) for t in range(H)]
        prefix = [0.]
        for val in normal:
            prefix.append(prefix[-1]+val)
        start = [running(t, True, False)-normal[t] for t in range(H)]
        end = [running(t, False, True)-normal[t] for t in range(H)]
        single = [running(t, True, True) for t in range(H)]

        target, source = 2*H, 2*H+1
        arcs = [[] for _ in range(2*H+2)]

        def off(a, node):
            arcs[node].append((target, 0., False, a, H))
            for b in range(a+self.down if node != source else 0, H):
                price = cost[self.y[b]]
                if self.k[b]:
                    q = 2 if node == source or b-a >= 4*self.down else int(b-a >= 2*self.down)
                    price += cost[self.k[b][q]]
                arcs[node].append((2*b, price, False, a, b))

        def on(a, node):
            val = prefix[-1]-prefix[a]+(start[a] if node != source else 0.)
            arcs[node].append((target, val, True, a, H))
            for b in range(a+self.up if node != source else 0, H):
                if not net.hi[self.z[b]] or (b and self.limits[b-1][3] < -1e-7):
                    continue
                val = prefix[b]-prefix[a]+(end[b-1] if b else 0.)
                if node != source:
                    val = single[a] if b == a+1 else val+start[a]
                arcs[node].append((2*b+1, val+cost[self.z[b]], True, a, b))

        if self.initial:
            on(0, source)
        else:
            off(0, source)
        for t in range(H):
            on(t, 2*t)
            if (t and self.limits[t-1][3] >= -1e-7) or (not t and self.initial and net.hi[self.z[0]]):
                off(t, 2*t+1)

        forward = [inf]*(2*H+2)
        backward = forward.copy()
        forward[source] = 0.
        for i in [source, *range(target)]:
            for j, value, run, a, b in arcs[i]:
                if forward[i]+value < forward[j]:
                    forward[j] = forward[i]+value
        backward[target] = 0.
        conditional = [[inf]*H, [inf]*H]
        for i in [*range(target-1, -1, -1), source]:
            for j, value, run, a, b in arcs[i]:
                if value+backward[j] < backward[i]:
                    backward[i] = value+backward[j]
                seq = conditional[run]
                penalty = forward[i]+value+backward[j]-base
                for t in range(a, b):
                    if penalty < seq[t]:
                        seq[t] = penalty
        for t in range(H):
            zeros[self.y[t]] = forward[2*t]+backward[2*t]-base
            zeros[self.z[t]] = forward[2*t+1]+backward[2*t+1]-base
            zeros[self.u[t]] = conditional[1][t]
            ones[self.u[t]] = conditional[0][t]
        return abs(base-forward[target])


def strengthen(master):
    m, net = master.m, master.net
    # The indices used by the unit parser are the original column indices.
    if any(master.var[j].index != j for j in net.gen):
        return []
    rows = m.getConstrs()
    rhs, sense = m.getAttr('RHS'), m.getAttr('Sense')
    ids = {net.name[j]: j for j in net.gen}
    result = []
    for i in range(len(net.p)//net.h):
        try:
            unit = Unit(master, i, ids, rows, rhs, sense)
        except (Unrecognized, KeyError, IndexError):
            continue
        unit.strengthen(master)
        result.append(unit)
    m.update()
    return result


def penalties(master, units, x):
    """Use unit costs as lower bounds on the excess over the LP optimum.

    Dualize system rows at their LP prices. The LP minimizer also minimizes
    each unit's resulting local objective. Dualizing its ramp rows as well
    allows hour-by-hour dispatch given the commitment. Every competing
    integer schedule must pay at least its conditional excess for that unit.
    """
    net, m = master.net, master.m
    prices = net.obj.copy()
    rows, pi = m.getConstrs(), m.getAttr('Pi')
    valid = len(units)*net.h == len(net.p)

    def subtract(i):
        if pi[i]:
            for j, a in terms(m, rows[i]).items():
                if j < len(net.gen):
                    prices[j] -= a*pi[i]

    for t in range(net.h):
        if pi[t] and any(net.name[j][0] != 'r' for j in terms(m, rows[t])):
            valid = False
        subtract(t)
    for h, c in master.lines.values():
        subtract(c.index)
    zeros, ones = {}, {}
    residual = 0.
    for unit in units:
        for i in unit.ramps:
            subtract(i)
        residual += unit.price(net, prices, x, zeros, ones)
    # A failed numerical check still allows the restricted primal heuristic.
    valid = valid and residual < .01 and m.DualVio < 1e-5 and m.ConstrVio < 1e-6
    return zeros, ones, valid, residual
