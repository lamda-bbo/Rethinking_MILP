"""Read the day-ahead model and describe individual unit trajectories."""
import copy
from math import pi
from time import monotonic

import gurobipy as gp
from types import SimpleNamespace

from gurobipy import LinExpr

T = 96
Z = 6


class Day:
    """Numeric data for the search models. Keep the MPS for final dispatch."""

    def __init__(self, model, env, deadline):
        self.deadline = deadline
        self.model = model
        self.env = env
        self.names = names = model.getAttr("VarName")
        var = dict(zip(names, model.getVars()))
        cost = dict(zip(names, model.getAttr("Obj")))
        cn = model.getAttr("ConstrName")
        row = dict(zip(cn, model.getConstrs()))
        rhs = dict(zip(cn, model.getAttr("RHS")))

        def coef(r, v):
            return model.getCoeff(row[r], var[v])

        def subscript(name):
            return tuple(map(int, name[name.index("[") + 1:-1].split(",")))

        def terms(r, family):
            a = model.getRow(row[r])
            for i in range(a.size()):
                n = names[a.getVar(i).index]
                if n.startswith(family + "["):
                    yield subscript(n), a.getCoeff(i)

        def col(v, family):
            a = model.getCol(var[v])
            for i in range(a.size()):
                n = cn[a.getConstr(i).index]
                if n.startswith(family + "["):
                    yield n, a.getCoeff(i)

        self.req = [rhs[f"reserve_req[{t}]"] for t in range(T)]
        self.load = [[rhs[f"zone_balance[{z},{t}]"] for t in range(T)]
                     for z in range(Z)]
        self.curt = []
        self.curt_cost = cost["curt[0,0]"]
        self.batch = []
        for r in cn:
            if not r.startswith("batch_once["):
                continue
            j, = subscript(r)
            choices = sorted(t for (_, t), _ in terms(r, "batch"))
            k = f"batch[{j},{choices[0]}]"
            profile = sorted((subscript(b), -v) for b, v in col(k, "zone_balance"))
            z = profile[0][0][0]
            power = [p for _, p in profile]
            self.batch.append(SimpleNamespace(num=j, choices=choices, z=z,
                                              p=power, n=len(power)))
        self.batch.sort(key=lambda b: b.num)
        first = self.batch[0]
        t0 = first.choices[0]
        self.rate_up = -coef(f"reserve_req[{t0}]", f"batch[0,{t0}]") / first.p[0]

        self.gen = []
        self.B = []
        self.hz = {}
        for z in range(Z):
            balance = f"zone_balance[{z},0]"
            renewables = [j for (j, _), v in terms(balance, "curt")]
            self.curt.append([sum(rhs[f"curt_lim[{j},{t}]"] for j in renewables)
                              for t in range(T)])
            for (h, _), v in terms(balance, "pg"):
                self.hz[h] = z
            (j, _), v = next(terms(balance, "ch"))
            s = f"[{j},0]"
            self.B.append(SimpleNamespace(
                num=j, z=z, ch=-coef("soc_bal"+s, "ch"+s),
                dis=coef("soc_bal"+s, "dis"+s), power=-coef("ch_lim"+s, "ych"+s),
                cap=var["soc"+s].UB, start=rhs["soc_bal"+s], end=rhs[f"soc_lim[{j}]"],
                cch=cost["ch"+s], cdis=cost["dis"+s]))
            for (g, _), v in terms(balance, "p"):
                if f"fuel[{g},0]" not in var:
                    continue
                s = f"[{g},0]"
                a = SimpleNamespace(num=g, z=z, initial=int(rhs["startup_logic"+s]),
                                    p0=-rhs["ramp_dn"+s])
                a.lo = -coef("gen_lo"+s, "u"+s)
                a.hi = -coef("gen_hi_start"+s, "u"+s)
                a.up = -coef(f"ramp_up[{g},1]", "u"+s)
                a.dn = -coef("ramp_dn"+s, "u"+s)
                a.res = rhs["reserve_ru"+s]
                a.mup = model.getRow(row[f"min_up_agg[{g},95]"]).size() - 1
                a.mdn = model.getRow(row[f"min_down_agg[{g},95]"]).size() - 1
                a.tier = model.getRow(row[f"tier_offline[{g},95,1]"]).size() - 1
                a.cold = cost[f"sigma[{g},0,0]"]
                a.warm = cost[f"sigma[{g},0,1]"]
                a.stop = cost["w"+s]
                a.a, a.b = [], []
                for band in range(2):
                    r = f"offer[{g},0,{band}]"
                    a.a.append(-coef(r, "u"+s)*cost["fuel"+s])
                    a.b.append(-coef(r, "p"+s)*cost["fuel"+s])
                a.mid = (a.a[0]-a.a[1]) / (a.b[1]-a.b[0])
                a.full = a.a[1] + a.b[1]*a.hi
                a.min = a.a[0] + a.b[0]*a.lo
                a.kind = 0 if a.mup >= 20 else 1 if a.mup >= 8 else 2
                a.off = [t for t in range(T) if var[f"u[{g},{t}]"].UB < 0.5]
                self.gen.append(a)
        self.gen.sort(key=lambda a: a.num)

        # The head bands restrict volume to three discrete levels. Hold
        # initial storage constant and pass all inflows down the cascade.
        # Final dispatch can choose the release/spill split itself.
        self.hydro = [[0.]*T for _ in range(Z)]
        for t in range(T):
            flow = 0.
            for h in sorted(self.hz):
                level = rhs[f"hydro_vterm[{h}]"] if t == 0 else 0.
                flow += (rhs[f"hydro_bal[{h},{t}]"] - level)*4
                out = -coef(f"hydro_head_out[{h},{t}]", f"qband[{h},{t},1]")
                self.hydro[self.hz[h]][t] += out*flow
        lines = {}
        self.security = []
        for k in cn:
            if k.startswith("flow_def[") and k.endswith(",0]"):
                line, _ = subscript(k)
                i, j = sorted(terms(k, "theta"), key=lambda x: x[1])
                lines[line] = i[0][0], j[0][0], j[1], rhs[f"flow_lim[{line},0]"]
            if k.startswith("security_hi[") and k.endswith(",0]"):
                line, i, _ = subscript(k)
                self.security.append((line, i, coef(k, f"flow[{i},0]"), rhs[k]))
        self.lines = [lines[i] for i in range(len(lines))]

    def left(self):
        return self.deadline - monotonic()

    def model_for_search(self):
        m = gp.Model(env=self.env)
        m.Params.Threads = 2
        m.Params.Seed = 0
        m.Params.SoftMemLimit = 1.95
        return m

    def solve(self, m, seconds, reserve=6.):
        m.Params.TimeLimit = max(.001, min(seconds, self.left()-reserve))
        m.optimize()
        return m.SolCount > 0

    def imports(self, m):
        # Power angles in milliradians for scaling.
        angle = [0] + [m.addVar(lb=-pi*1000, ub=pi*1000) for _ in range(1, Z)]
        flow = []
        result = [LinExpr() for z in range(Z)]
        for a, b, slope, limit in self.lines:
            v = m.addVar(lb=-limit, ub=limit)
            m.addLConstr(v == slope*.001*(angle[a]-angle[b]))
            result[a] -= v
            result[b] += v
            flow.append(v)
        for i, j, coef, limit in self.security:
            post = flow[i] + coef*flow[j]
            m.addLConstr(post <= limit)
            m.addLConstr(post >= -limit)
        return result

    def net_demand(self, batch):
        load = [r.copy() for r in self.load]
        req = self.req.copy()
        for b, k in zip(self.batch, batch):
            for t, p in enumerate(b.p, k):
                load[b.z][t] += p
                req[t] += self.rate_up*p
        return load, req


def valid(a, seq):
    """A trajectory is the ordered tuple of times when the unit switches."""
    state = a.initial
    t0 = -T
    for t in seq:
        if t-t0 < (a.mup if state else a.mdn):
            return False
        if state and t*a.dn + a.lo + 1e-6 < a.p0:
            return False
        t0, state = t, 1-state
    for t in a.off:
        if (a.initial + sum(e <= t for e in seq)) % 2:
            return False
    return True


def onvec(a, seq):
    u = []
    state = a.initial
    t0 = 0
    for t in seq:
        u.extend([state]*(t-t0))
        state, t0 = 1-state, t
    u.extend([state]*(T-t0))
    return u


def startcost(a, seq):
    state = a.initial
    last = -T
    cost = 0.
    for t in seq:
        if state:
            cost += a.stop
            last = t
        else:
            cost += a.warm if last >= 1 and t-last < a.tier else a.cold
        state = 1-state
    return cost


def bounds(a, seq):
    """Minimum/maximum power, maximum reserve, and maximum power plus reserve."""
    u = onvec(a, seq)
    lo = [a.lo*v for v in u]
    hi = [a.hi*v for v in u]
    res = [a.res*v for v in u]
    if a.initial:
        for t in range(T):
            if not u[t]:
                break
            lo[t] = max(lo[t], a.p0-a.dn*(t+1))
            hi[t] = min(hi[t], a.p0+a.up*(t+1))
    cap = [a.hi*v for v in u]
    # At startup and just before shutdown the unit must produce its minimum.
    for t in seq:
        k = t if u[t] else t-1
        cap[k] = a.lo
        res[k] = 0.
        if u[t]:
            for j in range(t, min(T, t+8)):
                hi[j] = min(hi[j], a.lo+a.up*(j-t))
        else:
            for j in range(t-1, max(-1, t-9), -1):
                hi[j] = min(hi[j], a.lo+a.dn*(t-j-1))
    cap = [min(h+r, c) for h, r, c in zip(hi, res, cap)]
    return u, lo, hi, res, cap


def combine(units):
    """Pool units of the same technology, zone and initial state."""
    a = copy.copy(units[0])
    for k in ("hi", "lo", "mid", "p0", "min", "full", "stop", "cold", "warm",
              "res", "up", "dn"):
        setattr(a, k, sum(getattr(b, k) for b in units))
    a.b = [sum(u.b[k]*u.hi for u in units)/a.hi for k in range(2)]
    a.a = [a.min-a.b[0]*a.lo, a.full-a.b[1]*a.hi]
    a.mid = (a.a[0]-a.a[1]) / (a.b[1]-a.b[0])
    return a


def baseload(a):
    if not a.off:
        return [()]
    k = a.off[0]
    options = [(k,)]
    end = a.off[-1]+1
    if end < T and valid(a, (k, end)):
        options.append((k, end))
    return options
