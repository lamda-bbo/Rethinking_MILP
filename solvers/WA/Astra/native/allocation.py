"""Optimization on the assignment graph and final primal feasibility tests."""
import math
from typing import NamedTuple

import gurobipy as gp
from gurobipy import GRB

from problem import atomic_write


def assignment(m, p, selected, use=None, shortage=None):
    # t[i] bounds the largest reservation for i. Total less this peak is
    # exactly the capacity left after the worst single failure.
    edges = [(i, j) for i, j in p.edge if j in selected]
    x = m.addVars(edges) if p.full_edges and use is None else m.addVars(edges, ub=p.limit)
    t = m.addVars(p.d.keys(), lb=p.floor)
    for i in p.d:
        lhs = x.sum(i, '*') - t[i]
        if shortage is not None:
            lhs += shortage.get(i, 0.)
        m.addConstr(lhs == p.d[i])
    for j in sorted(selected):
        limit = p.c[j] if use is None else p.c[j] * use[j]
        m.addConstr(x.sum('*', j) <= limit)
    for (i, j), v in x.items():
        if use is None:
            m.addConstr(v <= t[i])
        else:
            m.addConstr(v <= t[i] - p.floor[i] * (1 - use[j]))
            if p.limit[i, j] < p.c[j]:
                m.addConstr(v <= p.limit[i, j] * use[j])
    return x, t


def submit(run, p, m, x):
    values = m.getAttr('X', x)
    return run.offer(p, {e: val for e, val in values.items() if val > 1.e-10})


def initial(run, p):
    # A fractional activation can always be rounded up for this model.
    with run.model() as m:
        use = m.addVars(p.c.keys(), ub=1, obj=p.cost)
        x, _ = assignment(m, p, p.c, use)
        m.Params.Method = 1
        if run.optimize(m, 6):
            submit(run, p, m, x)
            if p.unit and m.Status == GRB.OPTIMAL:
                run.lower = max(run.lower, m.ObjVal / next(iter(p.cost.values())))
                prices = m.getAttr('Pi', m.getConstrs()[:len(p.d)])
                p.prices = dict(zip(p.d, prices))
    if run.active is None and run.left() > .5:
        test(run, p, frozenset(p.c))


class Evaluation(NamedTuple):
    deficit: float
    peak: dict
    demand_price: dict
    capacity_price: dict


def test(run, p, selected, elastic=None):
    """Evaluate a proposed support, retaining prices for improving it."""
    with run.model() as m:
        shortage = m.addVars(p.d.keys() if elastic is None else elastic, obj=1.)
        x, t = assignment(m, p, selected, shortage=shortage)
        m.Params.Method = 2
        m.Params.Presolve = 0
        m.Params.Crossover = 0
        m.Params.BarConvTol = 1.e-10
        if not run.optimize(m, 2.5):
            m.reset()
            m.Params.Method = 1
            if not run.optimize(m, 3):
                return Evaluation(math.inf, {}, {}, {})
        if m.ObjVal < 1.e-6:
            if submit(run, p, m, x):
                return Evaluation(0., {}, {}, {})
            if m.ObjVal < 1.e-7 and (run.active is None or len(selected) < len(run.active)):
                m.reset()
                m.Params.Method = 1
                if run.optimize(m, 3) and submit(run, p, m, x):
                    return Evaluation(0., {}, {}, {})
        if m.SolCount and m.Status == GRB.OPTIMAL:
            pi = m.getAttr('Pi')
            price = dict(zip(p.d, pi[:len(p.d)]))
            capacity = dict(zip(sorted(selected), (-v for v in pi[len(p.d):])))
            return Evaluation(max(0., m.ObjVal), dict(m.getAttr('X', t)), price, capacity)
        return Evaluation(math.inf, {}, {}, {})


def unrestricted(run, p):
    """Fallback for graph instances with different costs or capacity bounds."""
    with run.model() as m:
        use = m.addVars(p.c.keys(), vtype=GRB.BINARY, obj=p.cost)
        x, _ = assignment(m, p, p.c, use)
        if run.active is not None:
            for j, var in use.items():
                var.Start = int(j in run.active)
        m.Params.MIPFocus = 1
        if run.optimize(m, run.left()):
            submit(run, p, m, x)


def original_mip(run, model):
    model.Params.Threads = 2
    model.Params.Seed = 0
    model.Params.FeasibilityTol = 1.e-9
    model.Params.IntFeasTol = 1.e-9
    model.Params.SoftMemLimit = 1.65
    model.Params.MIPGap = 0.
    model.Params.MIPFocus = 1
    if run.optimize(model, run.left()):
        if max(model.BoundVio, model.ConstrVio, model.IntVio) <= 5.e-7:
            atomic_write(run.output, {name: val for name, val in zip(
                model.getAttr('VarName'), model.getAttr('X')) if val})
