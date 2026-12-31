"""Generate unit schedules and price them using dispatch LP duals."""

from units import T, Z, baseload, onvec, startcost, valid


def alternatives(a):
    if a.kind == 0:
        return baseload(a)
    if a.kind == 2:
        return [()]
    # Enumerate changes of commitment on a coarse grid, with finer timing
    # around the evening net load ramp and the end of the day.
    if a.initial:
        plans = [(), (2,)] + [(k,) for k in [12, 24, 28, 32, 36, 40, 44, 76, 80, 84, 88, 92]]
        for k in range(48, 77, 4):
            plans.extend([(2, k), (k-28, k), (k-24, k)])
        plans.extend((t,) for t in range(3, T, 2))
        plans.extend((2, t) for t in range(16, 81, 2))
        plans.extend((t-31, t) for t in range(48, 81))
        plans.extend((r, t) for r in (24, 28, 32, 36, 40, 44) for t in range(r+12, r+32, 4))
    else:
        plans = [()] + [(t,) for t in range(0, 77, 4)]
        plans.extend((t,) for t in range(0, 80, 2))
        plans.extend((t,) for t in range(53, 76, 2))
        plans.extend((t, r) for r in (84, 88, 92) for t in range(56, 73, 4) if t+12 <= r)
    return [s for s in dict.fromkeys(plans) if valid(a, s)]


def interval_prices(a, prices, up):
    """Find the minimum net production cost of each contiguous online interval.

    The cost as a function of the latest output is convex piecewise linear.
    Breakpoints propagate through the symmetric ramp constraints by multiples
    of the ramp limit. Use this small output grid for dynamic programming.
    """
    lo, hi, ramp = a.lo, a.hi, a.up
    vals = set()
    for x in (lo, hi, a.mid, lo+a.res, hi-a.res, a.p0):
        for k in range(-8, 9):
            p = x+k*ramp
            if lo-1e-7 <= p <= hi+1e-7:
                vals.add(round(p, 7))
    p = sorted(vals)
    n = len(p)
    fuel = [max(a.a[0]+a.b[0]*v, a.a[1]+a.b[1]*v) for v in p]
    head = [min(a.res, hi-v) for v in p]
    low = [next(i for i, v in enumerate(p) if x-v <= ramp+1e-6) for x in p]
    high = [next(i for i in reversed(range(n)) if p[i]-x <= ramp+1e-6) for x in p]
    move = list(zip(low, high))
    cost = [[f-y*v-r*u for f, v, u in zip(fuel, p, head)] for y, r in zip(prices, up)]
    fixed = [a.min-y*lo for y in prices]
    inf = 1e50
    res = {}
    for start in range(-a.initial, T):
        if start < 0:
            prev = [0 if abs(a.p0-v) < 1e-6 else inf for v in p]
        else:
            prev = [fixed[start]] + [inf]*(n-1)
        for t in range(start+1, T):
            m = min(prev)
            k = prev.index(m)
            # The period immediately preceding a shutdown is at minimum power.
            res[start, t+1] = (m if k <= high[0] else prev[high[0]])+fixed[t]
            prev = [v+(prev[l] if k < l else prev[h] if k > h else m)
                    for v, (l, h) in zip(cost[t], move)]
        res[start, T] = min(prev)
    return res


def plan_price(a, s, curve):
    t = -1 if a.initial else None
    value = startcost(a, s)
    for u in s:
        if t is None:
            t = u
        else:
            value += curve[t, u]
            t = None
    if t is not None:
        value += curve[t, T]
    return value


def expanded_options(a, curve, y, count=16):
    """Also consider shutdowns after a restart and shorter operating intervals.

    For any particular startup the best terminal period can be found once
    and reused for every choice of the preceding shutdown.
    """
    if a.initial:
        scores = {(): curve[-1, T]}
        first = next((t for t in range(1, T) if a.lo+t*a.dn >= a.p0-1.e-6), T)
        endings = {}
        for t in range(first+a.mdn, T):
            ending = [(curve[t, j]+a.stop, j) for j in range(t+a.mup, T)]
            endings[t] = min(ending+[(curve[t, T], T)])
        for t in range(first, T):
            stop = curve[-1, t]+a.stop
            scores[t,] = stop
            for k in range(t+a.mdn, T):
                restart = a.warm if k-t < a.tier else a.cold
                scores[t, k] = stop+restart+curve[k, T]
                cost, j = endings[k]
                if j < T:
                    scores[t, k, j] = stop+restart+cost
    else:
        scores = {(): 0.}
        for t in range(T):
            scores[t,] = a.cold+curve[t, T]
            for j in range(t+a.mup, T):
                scores[t, j] = a.cold+curve[t, j]+a.stop
    floor = min(scores.values())
    order = sorted((r, k) for k, r in scores.items() if r <= floor+16000.)
    chosen = [k for k, v in y.items() if v.X > .01]
    seen = set()
    for r, k in order:
        u = onvec(a, k)
        key = tuple(u[t] for t in (4, 20, 30, 46, 56, 65, 68, 70, 72, 82, 85, 88, 90, 93))
        if key not in seen and k not in chosen:
            chosen.append(k)
            seen.add(key)
        if len(chosen) >= count:
            break
    for r, k in order:
        if len(chosen) >= count:
            break
        if k not in chosen:
            chosen.append(k)
    chosen.append(())
    if a.initial:
        chosen.extend([(2,), (2, 68), (2, 68, 89)])
    else:
        chosen.extend([(0,), (68,)])
    return [s for s in dict.fromkeys(chosen) if valid(a, s)]


def select_paths(q, limit=2000., count=10):
    price = [[q.bal[t][z].Pi for t in range(T)] for z in range(Z)]
    up = [v.Pi for v in q.req]
    menus = []
    wider = []
    for a, y in zip(q.d.gen, q.y):
        if a.kind != 1:
            menus.append(baseload(a) if not a.kind else [()])
            wider.append(menus[-1].copy())
            continue
        cost = interval_prices(a, price[a.z], up)
        wider.append(expanded_options(a, cost, y))
        scores = {s: plan_price(a, s, cost) for s in y}
        best = min(scores.values())
        dev = {s: v-best for s, v in scores.items()}
        keep = {s for s, v in y.items() if v.X > 1e-6}
        for r, s in sorted((r, s) for s, r in dev.items() if r <= limit and s not in keep):
            if len(keep) >= count:
                break
            keep.add(s)
        chosen = [max(y, key=lambda k: y[k].X)]
        chosen.extend(k for k in y if k in keep and k != chosen[0])
        # Allow different operating patterns even if many near-ties come
        # from small changes to just one start or stop time.
        seen = set()
        for fee, s in sorted((v, k) for k, v in dev.items()):
            if fee >= 18000.:
                break
            u = onvec(a, s)
            key = tuple(u[i] for i in (3, 26, 47, 62, 69, 80, 88))
            if key not in seen and s not in chosen:
                chosen.append(s)
            seen.add(key)
        menus.append(chosen)
    return menus, wider


def nearby(d, seqs, width=3, flexible=False):
    menus = []
    for a, s in zip(d.gen, seqs):
        poss = [s]
        for j, t in enumerate(s):
            if (a.off and not j) or (t == 2 and j == 0 and a.initial and not flexible):
                continue
            for k in range(max(0, t-width), min(t+width+1, T)):
                x = s[:j]+(k,)+s[j+1:]
                if x != s and valid(a, x):
                    poss.append(x)
        if flexible:
            if a.off:
                poss.extend(baseload(a))
            else:
                poss.append(())
                if a.initial and a.kind == 1 and (not s or s[0] < 32):
                    poss.append((2,))
                if a.kind == 1 and not a.initial and not s:
                    poss.append((66,))
        menus.append(list(dict.fromkeys(poss)))
    return menus


def merge(*menus):
    return [list(dict.fromkeys(x for line in lines for x in line)) for lines in zip(*menus)]
