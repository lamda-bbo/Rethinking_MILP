"""Independent solver for one single-worker-failure allocation instance."""
import math
import os
import sys
import time
from statistics import median

import gurobipy as gp

import allocation
from master import Projection
from partition import Partition, Reserve
from problem import Instance, OtherModel, Run


def propose(run, projection, tested):
    part, p = projection.part, projection.p
    patterns = {workers: spare for spare, workers in part.patterns.values()}
    if projection.tight:
        patterns.update(part.alternatives)
    rank = projection.order
    cost = next(iter(p.cost.values()))
    best = len(run.active) if run.active is not None else len(p.c) + 1
    # Attempt to attain the current lower bound first.
    lo = max(math.ceil(run.lower - .0002), projection.target - 2)
    hi = min(best - 1, max(projection.target, lo) + 3)
    for k in range(lo, hi + 1):
        def score(workers):
            return patterns[workers] + sum(projection.score[j] for j in rank[:k - len(workers)])
        for workers in sorted(patterns, key=score, reverse=True)[:5]:
            if k < len(workers) or k > len(workers) + len(rank):
                continue
            which = workers.union(rank[:k - len(workers)])
            if which in tested or run.left() < .5:
                continue
            tested[which] = allocation.test(run, p, which, part.A)
            run.log("tried", k, "shortage %.7g" % tested[which].deficit)
            if run.best <= k * cost + 1.e-9:
                return


def refine(run, part, reserve, rates, tested):
    prices = reserve.multipliers(rates, .058)
    if not prices:
        return
    model = Projection(run, part, prices, tight=True)
    seen = set()
    for it in range(6):
        if run.done() or run.left() < 10:
            return
        target = len(run.active) - 1 if run.active else math.ceil(run.lower)
        supports = [s for s, trial in tested.items()
                    if s not in seen and trial.demand_price and trial.deficit > 1.e-9]
        if supports:
            sel = min(supports, key=lambda s: (abs(len(s) - target), tested[s].deficit))
            seen.add(sel)
            model.strengthen(reserve, sel, tested[sel])
            if it == 0:
                model.selection = {j: float(j in sel) for j in model.H}
        if not model.solve(min(run.left() - 6, 34.)):
            return
        if run.done():
            return
        propose(run, model, tested)
        if run.done() or run.left() < 5:
            return
        if not model.separate() and not supports:
            return


def specialized(run, part):
    reserve = Reserve(run, part)
    tested = {}
    try:
        if not part.patterns:
            return
        spare, _ = part.patterns[min(part.patterns)]
        rough = part.estimate(spare)
        dual = median(getattr(part.p, 'prices', {}).get(i, 0.) for i in part.A)
        price = next(iter(part.p.cost.values())) / dual if dual > 1.e-10 else rough
        if price <= 0:
            return
        if abs(rough - price) < .025 * part.scale:
            rates = [max(.5 * rough, rough - .008 * part.scale), rough + .008 * part.scale]
        else:
            rates = [price * ratio for ratio in (.80, .9, .97, 1.01)]
        prices = reserve.multipliers(rates, .04)
        if not prices:
            return
        projection = Projection(run, part, prices)
        for iteration in range(3):
            if run.done() or run.left() < 3:
                break
            if not projection.solve(24. if iteration == 0 else 28.):
                break
            if run.done():
                break
            propose(run, projection, tested)
            if run.done() or run.left() < 3 or not projection.separate():
                break
        if not run.done() and run.left() > 10:
            refine(run, part, reserve, rates, tested)
    finally:
        reserve.close()


def main(path, output, deadline):
    with gp.Env(empty=True) as env:
        env.setParam("OutputFlag", 0)
        env.setParam("ThreadLimit", 2)
        env.setParam("Threads", 2)
        env.setParam("Seed", 0)
        env.start()
        run = Run(env, output, deadline)
        with gp.read(path, env=env) as original:
            try:
                p = Instance(original)
            except (OtherModel, KeyError):
                allocation.original_mip(run, original)
                return
        allocation.initial(run, p)
        if p.unit and p.full_edges and not run.done() and run.left() > 5:
            part = Partition(p)
            if len(part.A) >= 2 and part.a:
                specialized(run, part)
        if p.unit and run.done():
            run.log("integer bound reached")
        elif run.left() > 1:
            allocation.unrestricted(run, p)


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2], float(os.environ["MEB_CASE_DEADLINE"]))
