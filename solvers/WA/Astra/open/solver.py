"""Reserve capacities under the loss of any single worker."""
import os
import time
START = time.monotonic()
DEADLINE = float(os.environ.get('MEB_CASE_DEADLINE', START+300.0)) - 2.

import sys
import json
import math
import ctypes as ct
import traceback
from pathlib import Path
import numpy as np
import scipy.sparse as sp
import highspy as hs

INF = np.inf
OPT = hs.HighsModelStatus.kOptimal


def left():
    return DEADLINE - time.monotonic()


def log(*msg):
    print(f'{time.monotonic()-START:7.2f}', *msg, flush=True)


def highs(**options):
    h = hs.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("threads", 1)
    for k, v in options.items():
        h.setOptionValue(k, v)
    return h


def make_lp(cost, lower, upper, a, rlo, rhi, **options):
    h = highs(**options)
    h.addCols(len(cost), cost, lower, upper, 0, [], [], [])
    h.addRows(len(rlo), rlo, rhi, a.nnz, a.indptr, a.indices, a.data)
    return h


class Problem:
    """Keep the original system for a check before each atomic write."""
    def __init__(self, file, out):
        self.out = out
        self.best = INF
        self.model = h = highs()
        h.readModel(str(file))
        h.ensureColwise()
        p = h.getLp()
        a = p.a_matrix_
        self.a = sp.csc_matrix((a.value_, a.index_, a.start_),
                               shape=(p.num_row_, p.num_col_))
        self.names = p.col_names_
        self.cost = np.asarray(p.col_cost_)
        self.lo = np.asarray(p.col_lower_)
        self.hi = np.asarray(p.col_upper_)
        self.rl = np.asarray(p.row_lower_)
        self.ru = np.asarray(p.row_upper_)
        self.integer = np.array([v != hs.HighsVarType.kContinuous
                                 for v in p.integrality_], dtype=bool)
        self.rows = p.row_names_

    def extract(self):
        # The generator lists a failure row for every eligible edge. A worker
        # with no eligible edge can simply remain closed.
        names = {s: k for k, s in enumerate(self.names)}
        rows = {s: k for k, s in enumerate(self.rows)}
        self.m = m = sum(s.startswith('worker_used_') for s in self.names)
        self.active = np.array([names[f'worker_used_{w}'] for w in range(m)])
        self.c = c = self.ru[[rows[f'worker_capacity_ct_{w}'] for w in range(m)]]
        pairs = []
        for s, row in rows.items():
            if s.startswith('workload_ct_'):
                _, _, j, _, i = s.split('_')
                pairs.append((int(j), int(i), row))
        self.j, self.i, r = np.array(pairs, dtype=int).T
        self.n = n = int(self.j.max())+1
        self.l = len(r)
        self.d = d = np.zeros(n)
        d[self.j] = self.rl[r]
        self.edge = np.array([names[f'reserved_capacity_{j}_{i}']
                              for i, j in zip(self.i, self.j)])
        self.unit = self.cost[self.active[0]]
        self.uniform = np.all(self.cost[self.active] == self.unit) and self.unit > 0
        if (not np.all(d[self.j] == self.rl[r]) or
                not np.all(self.hi[self.edge] >= c[self.i]) or
                np.any(d <= 0) or np.any(c <= 0) or d.min() < c.max()):
            raise ValueError('Different model structure')
        self.adj = np.zeros((m, n), np.int32)
        self.adj[self.i, self.j] = 1

    def write(self, v):
        if not np.isfinite(v).all():
            return False
        v[self.integer] = np.rint(v[self.integer])
        v = np.clip(v, self.lo, self.hi)
        if np.any(np.abs(v[self.integer]-np.rint(v[self.integer])) > 5.e-7):
            return False
        obj = float(self.cost @ v)
        if not math.isfinite(obj) or obj >= self.best - 1.e-8:
            return False
        av = self.a @ v
        if (np.any(av < self.rl - 5e-7) or np.any(av > self.ru + 5e-7)
                or not np.isfinite(av).all()):
            return False
        ans = {self.names[k]: float(v[k]) for k in np.flatnonzero(v)}
        tmp = str(self.out) + '.tmp'
        with open(tmp, 'w') as f:
            json.dump(ans, f, allow_nan=False, separators=(',', ':'))
        os.replace(tmp, self.out)
        self.best = obj
        log("incumbent", obj)
        return True

    def accept(self, y, x):
        v = np.zeros(len(self.names))
        v[self.active] = y
        v[self.edge] = np.maximum(x, 0.) * y[self.i]
        self.write(v)

    def fallback(self):
        if left() > 1.:
            self.model.setOptionValue('time_limit', left()-.5)
            self.model.run()
            sol = self.model.getSolution()
            if sol.value_valid:
                self.write(np.asarray(sol.col_value))


def compact(c, d, i, j, activation_cost, reserve_cost, link=None, **options):
    # With reservations x, let t_j dominate each x_ij. Surviving capacity
    # is at least d_j iff sum_i x_ij >= d_j + t_j for some such t_j.
    m, n, l = len(c), len(d), len(i)
    size = m+n+l
    workers = np.arange(m)
    jobs = np.arange(n)
    flow = m+np.arange(l)
    t = m+l+jobs
    limits = m+n+np.arange(l)
    if link is None:
        link = np.zeros(n)
    # x_ij <= t_j - link_j (1-y_i), valid if link_j <= every feasible t_j.
    a = sp.csr_matrix((np.r_[-c, np.ones(2*l), -np.ones(n), np.ones(l),
                              -np.ones(l), -link[j]],
                       (np.r_[workers, i, m+j, m+jobs, limits, limits, limits],
                        np.r_[workers, flow, flow, t, flow, t[j], i])),
                      shape=(size, size))
    a.eliminate_zeros()
    return make_lp(np.r_[activation_cost, np.zeros(l), reserve_cost],
                   np.zeros(size), np.r_[np.ones(m), c[i], np.full(n, INF)], a,
                   np.r_[np.full(m, -INF), d, np.full(l, -INF)],
                   np.r_[np.zeros(m), np.full(n, INF), -link[j]], **options)


def relaxation(p):
    deg = np.bincount(p.j)
    link = p.d / np.maximum(1, deg - 1)
    # Account also for neighboring capacities below that bound.
    for _ in range(6):
        shortfall = p.d + link - np.bincount(p.j, np.minimum(p.c[p.i], link[p.j]))
        link += np.maximum(0., shortfall)/np.maximum(1, deg - 1)
    activation = np.ones(p.m) if p.uniform else p.cost[p.active]
    h = compact(p.c, p.d, p.i, p.j, activation, np.zeros(p.n), link,
                solver="ipm", time_limit=max(1., min(20., left())))
    h.run()
    if h.getModelStatus() != OPT:
        raise RuntimeError('relaxation failed')
    sol = h.getSolution()
    y, x, t = np.split(np.asarray(sol.col_value), [p.m, p.m+p.l])
    p.lb = h.getObjectiveValue()
    p.ylp, p.tlp = y, t
    p.price = np.array(sol.row_dual[p.m:p.m+p.n])
    p.accept((y > 1.e-8).astype(np.int32), x)
    log("LP", round(p.lb, 5))
    return h


def general_search(p, h):
    """Fallback for unequal costs or dimensions outside the exchange search."""
    def take_solution():
        sol = h.getSolution()
        if not sol.value_valid:
            return None
        v = np.array(sol.col_value)
        y = v[:p.m]
        p.accept((y > 1.e-8).astype(np.int32), v[p.m:p.m+p.l])
        return y

    # Fix batches of nearly open workers. An LP can always be rounded up
    # without changing its continuous reservations.
    workers = np.arange(p.m)
    h.setOptionValue("solver", "simplex")
    rng = np.random.default_rng(61)
    end = time.monotonic() + max(0., left()*.22)
    root = h.getBasis()
    for it in range(4):
        h.changeColsBounds(p.m, workers, np.zeros(p.m), np.ones(p.m))
        h.setBasis(root)
        while time.monotonic() + .2 < end:
            h.setOptionValue('time_limit', max(.01, end-time.monotonic()))
            h.run()
            if h.getModelStatus() != OPT:
                break
            y = take_solution()
            if y is None:
                break
            frac = np.flatnonzero((y > 1.e-7) & (y < .9999999))
            if len(frac) <= 1:
                break
            score = y[frac] + it*.08*rng.random(len(frac))
            subset = frac[np.argsort(-score)[:max(1, len(frac)//6)]]
            one = np.ones(len(subset))
            h.changeColsBounds(len(subset), subset, one, one)
    if left() > 1.:
        h.changeColsBounds(p.m, workers, np.zeros(p.m), np.ones(p.m))
        h.changeColsIntegrality(p.m, workers, np.ones(p.m, np.uint8))
        h.setOptionValue("solver", "choose")
        h.setOptionValue("mip_rel_gap", 0.)
        h.setOptionValue("time_limit", left()-.5)
        h.run()
        take_solution()


def allocate(p, y, main):
    # Reoptimize *all* reservations, including across the two groups. The
    # signed objective is spare capacity with the demands moved uniformly.
    if left() < .6:
        return -INF
    inds = np.flatnonzero(y[p.i])
    ws = np.flatnonzero(y)
    if len(ws)*p.unit >= p.best - 1.e-8:
        return -INF
    i, j = np.searchsorted(ws, p.i[inds]), p.j[inds]
    c = p.c[ws]
    m, n, l = len(c), p.n, len(inds)
    size = l+n+1
    wt = np.zeros(n)
    wt[main] = 1./len(main)
    flow, jobs = np.arange(l), np.arange(n)
    lim = m+n+flow
    a = sp.csr_matrix((np.r_[np.ones(2*l), -np.ones(n), -wt,
                              np.ones(l), -np.ones(l)],
                       (np.r_[i, m+j, m+jobs, m+jobs, lim, lim],
                        np.r_[flow, flow, l+jobs, np.full(n, l+n), flow, l+j])),
                      shape=(m+n+l, size))
    a.eliminate_zeros()
    h = make_lp(np.r_[np.zeros(l+n), -1.],
                np.r_[np.zeros(l+n), -INF], np.full(size, INF), a,
                np.r_[np.full(m, -INF), p.d, np.full(l, -INF)],
                np.r_[c, np.full(n, INF), np.zeros(l)],
                solver='ipm', run_crossover='off', ipm_optimality_tolerance=1.e-9,
                time_limit=min(4., left()-.2))
    h.run()
    if h.getModelStatus() != OPT:
        return -INF
    z = np.asarray(h.getSolution().col_value)
    if z[-1] >= -1.e-5:
        x = np.zeros(p.l)
        x[inds] = z[:l]
        p.accept(y, x)
    return z[-1]


class Pool:
    """Workers supporting any particularly expensive workloads form a pool.
    Optimize their count vs. the capacity left to serve the other workloads."""
    def __init__(self, p):
        self.p = p
        # Detect separate groups by their marginal costs in the relaxation.
        perm = np.argsort(p.price)
        ratios = p.price[perm[1:]] / np.maximum(1e-7, p.price[perm[:-1]])
        split = np.where((ratios > 1.25) & (np.arange(len(ratios)) >= p.n//2))[0]
        self.main = np.arange(p.n)
        self.special = np.empty(0, int)
        if len(split):
            cut = split[ratios[split].argmax()]+1
            self.main = np.sort(perm[:cut])
            self.special = np.sort(perm[cut:])
        # A separate pool also shows up as a gap in the capacities of
        # eligible workers. This remains detectable with equal dual prices.
        typical = np.array([np.median(p.c[p.adj[:,j] != 0]) for j in range(p.n)])
        order = np.argsort(typical)
        gap = typical[order[1:]]/typical[order[:-1]]
        if len(gap) and gap.max() >= 1.2:
            k = int(gap.argmax()) + 1
            if k < p.n//2 and np.min(p.d[order[:k]]) > np.max(p.d[order[k:]]):
                self.main = np.sort(order[k:])
                self.special = np.sort(order[:k])
        self.q = 1./max(1e-6, np.median(p.price[self.main]))
        self.adj = np.ascontiguousarray(p.adj[:, self.main])
        self.d = p.d[self.main]
        self.deg = self.adj.sum(axis=1)
        edge_mask = np.isin(p.j, self.special)
        self.pool = np.unique(p.i[edge_mask])
        self.flexible = (self.deg > 0)
        self.flexible[self.pool] = False
        self.ids = np.flatnonzero(self.flexible)
        self.c = p.c[self.pool]
        self.i = np.searchsorted(self.pool, p.i[edge_mask])
        self.j = np.searchsorted(self.special, p.j[edge_mask])
        self.fixed = (self.deg[self.pool] == 0)
        self.dedicated = np.flatnonzero(self.fixed)
        self.codes = []
        for j in range(len(self.special)):
            workers = self.i[self.j == j]
            ws = [i for i in workers if self.fixed[i] and
                  p.adj[self.pool[i]].sum() == 1]
            self.codes.append(sorted(ws, key=self.c.__getitem__))

    def solve(self, price, limit, count=None, bonus=None, fixed_y=None):
        p = self.p
        m, n = len(self.pool), len(self.special)
        if n == 0:
            return np.zeros(p.m, np.int32), np.zeros(p.m), 0.
        if limit < .2:
            return None
        if bonus is None:
            bonus = np.zeros(m)
        h = compact(self.c, p.d[self.special], self.i, self.j,
                    price-self.c*(1.+bonus), np.ones(n),
                    mip_rel_gap=0., mip_abs_gap=1.e-8, time_limit=limit,
                    mip_feasibility_tolerance=1.e-8)
        # All capacity of a worker dedicated to this group can be assigned:
        # increasing its share by delta increases the loss by at most delta.
        a = self.dedicated
        zero = np.zeros(len(a))
        h.changeRowsBounds(len(a), a, zero, zero)
        h.changeRowsBounds(n, m+np.arange(n), p.d[self.special], p.d[self.special])
        if np.any(bonus):
            h.changeColsCost(len(self.i), m+np.arange(len(self.i)), bonus[self.i])
        if fixed_y is None:
            h.changeColsIntegrality(m, np.arange(m), np.ones(m, np.uint8))
            # Interchangeable dedicated workers: prefer larger capacities.
            for ws in self.codes:
                for a, b in zip(ws, ws[1:]):
                    h.addRow(-INF, 0, 2, [a, b], [1., -1.])
            if count is not None:
                h.addRow(count, count, m, np.arange(m), np.ones(m))
        else:
            h.changeColsBounds(m, np.arange(m), fixed_y, fixed_y)
        h.run()
        sol = h.getSolution()
        if (not sol.value_valid or h.getInfo().primal_solution_status !=
                hs.SolutionStatus.kSolutionStatusFeasible):
            return None
        z = np.asarray(sol.col_value)
        yb = np.zeros(p.m, np.int32)
        yb[self.pool] = np.rint(z[:m]).astype(np.int32)
        rem = np.zeros(p.m)
        rem[self.pool] = np.maximum(0., self.c*yb[self.pool] -
                                     np.bincount(self.i, z[m:-n], minlength=m))
        rem[~(self.deg > 0)] = 0.
        rem[rem < 1.e-8] = 0.
        bound = h.getInfo().mip_dual_bound + p.d[self.special].sum()
        return yb, rem, bound


def load_search():
    lib = ct.CDLL(str(Path(__file__).resolve().with_name('search.so')))
    ints = np.ctypeslib.ndpointer(np.int32, flags='C_CONTIGUOUS')
    doubles = np.ctypeslib.ndpointer(np.float64, flags='C_CONTIGUOUS')
    i, f = ct.c_int, ct.c_double
    lib.search.argtypes = [i, i, ints, doubles, doubles, ints, ints,
                           i, i, f, f, f, f, i, i, ints]
    lib.search.restype = f
    return lib


class Heuristic:
    def __init__(self, g, lib, result):
        self.g, self.lib = g, lib
        self.yb, self.rem, _ = result
        p = g.p
        self.kb = int(self.yb.sum())
        self.cap = np.ascontiguousarray(np.where(g.flexible, p.c, self.rem))
        self.fixed = (~g.flexible).astype(np.int32)
        self.rank = np.minimum(p.c, g.adj @ p.tlp[g.main]) + .04*p.ylp
        self.solutions = {}
        self.tried = {}
        self.actual = {}
        log('pool', self.kb, 'spare', round(self.rem.sum(), 5))

    def choose(self, k, base=None):
        g = self.g
        y = np.zeros(g.p.m, np.int32)
        rank = self.rank if base is None else self.rank + base
        y[g.ids[np.argsort(-rank[g.ids])[:k-self.kb]]] = 1
        return y

    def run(self, k, steps, seed, base=None, temp=.021, limit=9.,
            guided=False, flow=False):
        g = self.g
        p = g.p
        if not self.kb < k <= self.kb+len(g.ids) or left()<1.:
            return -INF, None
        y = self.choose(k, base)
        stats = np.zeros(4, np.int32)
        score = self.lib.search(p.m, len(g.main), g.adj, self.cap, g.d,
                                self.fixed, y, seed, steps, min(left()-.5, limit),
                                temp, .00008, g.q, 1+flow, 1+guided, stats)
        y[self.fixed != 0] = 0
        if k not in self.solutions or self.solutions[k][0] < score:
            self.solutions[k] = score, y.copy()
        key = y.tobytes()
        if key not in self.tried and score >= -.15 and k*p.unit < p.best:
            self.tried[key] = value = allocate(p, y+self.yb, g.main)
            if k not in self.actual or self.actual[k][0] < value:
                self.actual[k] = value, y.copy()
        msg = ['search', k, 'moves', stats[0]-1, 'estimate', round(score, 6)]
        if key in self.tried:
            msg.extend(('allocation', round(self.tried[key], 6)))
        log(*msg)
        return score, y

    def initial(self, start, seed):
        g = self.g
        p = g.p
        k = min(max(start, self.kb+1), self.kb+len(g.ids))
        for it in range(7):
            if k*p.unit >= p.best or left()<2.:
                break
            score, y = self.run(k, 22000 if it==0 else 38000, seed+it)
            if y is None or k*p.unit >= p.best:
                break
            step = max(1, min(6, math.ceil(-score/g.q-.06)))
            k += step


class PriceBound:
    """Separate the two groups with a price q per worker.

    For j in the main group, write t for the largest reservation, r for
    service from pool workers and N for the selected non-pool degree.
    Then (N-1)t + r >= d, r <= b t with b the pool degree. For u > 0,

        T = t + (1/u + b/(4u^2)) r  >=  2d/u - (N-1)d/u^2.

    Indeed with w=r/t, the product (2u-N+1)(N-1+w) is at most
    (u+w/2)^2 <= u^2 + (u+b/4)w. Use the LP solution to choose u.
    Charge the extra term on r to the pool, relaxing each worker's
    coefficient to the largest one over its eligible main workloads.
    """
    def __init__(self, g):
        self.g = g
        p = g.p
        self.base_y = None
        self.q = 1.003*g.q
        a = g.adj
        ids = g.ids
        u = np.maximum(1., a[ids].T @ p.ylp[ids] - 1.)
        b = a[g.pool].sum(axis=0)
        alpha = 1./u+.25*b/(u*u)
        self.bonus = (a[g.pool]*alpha).max(axis=1)
        self.slope = g.d/(u*u)
        self.intercept = 2.*g.d/u + self.slope
        self.base = g.d/np.maximum(1, a.sum(axis=0)-1)

    def compute(self, result, limit):
        """Every feasible solution gives

          q * count >= total main demand
                    + sum T + sum (q-c_i)y_i over non-pool workers
                    + q * pool count - marked-up pool spare capacity.

        Independently minimize the last two lines. A non-pool worker can
        use all of its capacity without harming feasibility, so the T's
        on its adjacent workloads must sum to at least its capacity.
        """
        g = self.g
        p, a, q = g.p, g.adj, self.q
        if result is None or not math.isfinite(result[2]) or limit < .5:
            return p.lb
        import pyscipopt as sc
        pool_bound = result[2]
        price = p.c - q
        # If closing a worker saves enough to raise all the affected T's
        # by the slope, it can be fixed closed in the bound calculation.
        ids = g.ids[(price + a @ self.slope)[g.ids] > 0.]
        lowest = self.intercept - self.slope*a[ids].sum(axis=0)
        lower = np.maximum(self.base, lowest)
        short = np.maximum(0., p.c-a @ lower)
        # Conversely pay for raising the T's to cover an additional worker
        # when its net contribution exceeds the worst possible shortfall.
        free = ids[price[ids] < short[ids]]
        h = sc.Model()
        h.hideOutput()
        h.setRealParam('limits/time', max(.1, min(limit, left()-.5)))
        h.setRealParam('limits/memory', 1400.)
        h.setIntParam('parallel/maxnthreads', 1)
        if math.isfinite(p.best):
            h.setRealParam('limits/dual', q*(p.best/p.unit-1+.002))
        # T only occurs in monotone covering rows. All required rhs values
        # and worker capacities can be met within this bound.
        ub = max(1., p.c.max(), self.intercept.max())
        t = [h.addVar(lb=float(v), ub=float(ub), obj=1.) for v in lower]
        y = {i: h.addVar(vtype='B', obj=float(-price[i])) for i in free}
        for i in ids:
            if short[i] > 1.e-9:
                jj = np.flatnonzero(a[i])
                h.addCons(short[i]*y.get(i, 1.) <=
                          sc.quicksum(t[j] for j in jj)-lower[jj].sum())
        for j in range(len(t)):
            h.addCons(t[j] >= lowest[j] + self.slope[j] *
                      sc.quicksum(1.-y[i] for i in free[a[free,j] != 0]))
        h.addObjoffset(float(g.d.sum() - price[ids].sum() + price[free].sum()
                             + pool_bound))
        h.optimize()
        bound = h.getDualbound()/q
        status = h.getStatus()
        log('count lower bound', round(bound, 6), status)
        if h.getNSols():
            self.base_y = np.zeros(p.m, np.int32)
            self.base_y[ids] = 1
            for i in free:
                self.base_y[i] = round(h.getVal(y[i]))
        h.freeProb()
        if math.isfinite(bound) and bound <= p.best/p.unit+1.e-5:
            return max(p.lb, bound)
        return p.lb


def optimize_remaining(g, lib, inc, cert, extra, lb):
    """Use several pool configurations and refine the most promising ones."""
    p = g.p

    def target():
        return int(round(p.best/p.unit)) - 1

    searches = [inc]
    if extra is not None:
        searches.append(extra)

    if cert.base_y is not None:
        # A priced solution has no cardinality constraint. Adjust it to the
        # desired count, then search near this combination of workers.
        inc.run(target(), 45000, 838, cert.base_y, .008, guided=True)

    for k in [inc.kb+1, inc.kb-1, inc.kb+2]:
        if left()<5. or target()<lb:
            return
        if not 0 < k <= len(g.pool) or any(s.kb == k for s in searches):
            continue
        sub = g.solve(g.q, min(8., left()*.25), count=k)
        if sub is not None:
            cur = Heuristic(g, lib, sub)
            cur.run(target(), 50000, 513+k)
            searches.append(cur)

    def quality(s):
        k = target()
        estimate = s.solutions.get(k, (-INF,))[0]
        return max(estimate, s.actual.get(k, (-INF,))[0])

    # Alternate the cheap reserve estimate with flow separation. Restart from
    # both fresh LP rankings and the best sets already visited at this count.
    rng = np.random.default_rng(3129)
    turn = 0
    while left() > 1.5 and turn < 100 and target() >= lb:
        k = target()
        eligible = [s for s in searches if s.kb < k <= s.kb+len(g.ids)]
        if not eligible:
            return
        eligible.sort(key=quality, reverse=True)
        s = eligible[0]
        if turn % 5 == 4 and len(eligible)>1:
            s = eligible[1+int(rng.integers(len(eligible)-1))]
        seed = int(rng.integers(1<<30))
        loc = s.solutions.get(k, (0., None))[1]
        best = s.actual.get(k, (0., loc))[1]
        mode = turn % 6
        if mode == 0:
            s.run(k, 75000, seed, temp=.024, guided=True)
        elif mode == 1:
            s.run(k, 38000, seed, loc, .007, limit=14., flow=True)
        elif mode == 2:
            s.run(k, 115000, seed, best, .019, guided=True)
        elif mode == 3:
            s.run(k, 90000, seed, temp=.018)
        elif mode == 4:
            s.run(k, 25000, seed, best, .005, limit=13., guided=True, flow=True)
        else:
            s.run(k, 45000, seed, None, .019, limit=15., flow=True)
        turn += 1


def solve(p):
    p.extract()
    h = relaxation(p)
    if not p.uniform:
        return general_search(p, h)
    g = Pool(p)
    if p.m > 1200 or len(g.main) > 64:
        return general_search(p, h)
    lib = load_search()
    log("groups", len(g.main), len(g.special), "price", round(g.q, 5))
    result = g.solve(g.q, min(12., left()*.2))
    if result is None:
        result = g.solve(g.q, min(4., left()*.15),
                         fixed_y=(p.ylp[g.pool] > 1.e-9).astype(float))
    if result is None:
        return general_search(p, h)
    inc = Heuristic(g, lib, result)
    lb = math.ceil(p.lb-1.e-6)
    inc.initial(lb, 17)
    if p.best <= lb*p.unit:
        return
    if not math.isfinite(p.best):
        return p.fallback()
    goal = int(round(p.best/p.unit))-1
    score, y = inc.run(goal, 85000, 123)
    if score > -.10 and p.best > goal*p.unit:
        inc.run(goal, 60000, 123, guided=True)
    cert = PriceBound(g)
    result = g.solve(cert.q, min(14., left()*.15), bonus=cert.bonus)
    extra = None
    if result is not None and not np.array_equal(result[0], inc.yb):
        extra = Heuristic(g, lib, result)
        if abs(extra.kb-inc.kb)>2:
            extra.initial(lb, 179)
        else:
            extra.run(int(round(p.best/p.unit))-1, 62000, 742)
    bound = cert.compute(result, min(90., left()*.43))
    lb = max(lb, math.ceil(bound-.001))
    if p.best <= lb*p.unit:
        return
    optimize_remaining(g, lib, inc, cert, extra, lb)


if __name__ == '__main__':
    p = Problem(sys.argv[1], sys.argv[2])
    try:
        solve(p)
    except Exception:
        traceback.print_exc()
        if not math.isfinite(p.best):
            p.fallback()
