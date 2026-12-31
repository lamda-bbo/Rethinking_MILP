"""Solve a single security-constrained unit commitment instance."""
import ctypes as ct
import json
import math
import os
from pathlib import Path
import sys
import time

import gurobipy as gp
from gurobipy import GRB

from units import strengthen, penalties


START = time.monotonic()
DEADLINE = float(os.environ['MEB_CASE_DEADLINE'])


def left():
    return DEADLINE - time.monotonic()


def log(*message):
    print('%7.2f' % (time.monotonic()-START), *message, flush=True)


def write_answer(path, names, values):
    data = {key: val for key, val in zip(names, values) if val}
    tmp = path.with_name(path.name+'.partial')
    tmp.write_text(json.dumps(data, separators=(',', ':'), allow_nan=False))
    tmp.replace(path)


class Network:
    """Interface to projection, flow reconstruction, and full MPS checking."""
    def __init__(self, path, model):
        self.lib = ct.CDLL(str(Path(__file__).resolve().with_name('network.so')))
        self.lib.verify.restype = ct.c_double
        self.name = model.getAttr('VarName')
        n = len(self.name)
        self.lo = model.getAttr('LB')
        self.hi = model.getAttr('UB')
        self.obj = model.getAttr('Obj')
        self.vt = model.getAttr('VType')
        self.offset = model.ObjCon
        rows = model.NumConstrs
        self.ids = (ct.c_int*rows)()
        self.viol = (ct.c_double*rows)()
        self.cols = (ct.c_int*n)()
        self.val = (ct.c_double*n)()
        self.vector = ct.c_double*n
        names = (ct.c_char_p*n)(*(x.encode() for x in self.name))
        self.h = self.lib.initialize(
            os.fsencode(path), n, rows, names, ''.join(self.vt).encode(),
            self.vector(*self.lo), self.vector(*self.hi), self.vector(*self.obj))
        if not self.h:
            raise ValueError('Network projection unavailable')
        self.gen = [i for i, name in enumerate(self.name) if name[0] not in 'ofd']
        self.p = [i for i in self.gen if self.name[i][0] == 'p']
        self.binary = [i for i in self.gen if self.vt[i] == 'B']
        self.d = [i for i, name in enumerate(self.name) if name[0] == 'd' and self.hi[i] > 0]
        self.o = [i for i, name in enumerate(self.name) if name[0] == 'o']

    def project(self, index):
        rhs, overload = ct.c_double(), ct.c_int()
        n = self.lib.project(index, self.cols, self.val, ct.byref(rhs), ct.byref(overload))
        return self.cols[:n], self.val[:n], rhs.value, overload.value

    def evaluate(self, x, threshold=2e-7):
        # This also sets f and o in the original solution vector.
        n = self.lib.evaluate(x, ct.c_double(threshold), self.ids, self.viol)
        return self.ids[:n]

    def verify(self, x):
        obj, worst = ct.c_double(), ct.c_int()
        violation = self.lib.verify(x, ct.byref(obj), ct.byref(worst))
        return obj.value+self.offset, violation, worst.value


class Incumbent:
    def __init__(self, net, path):
        self.net = net
        self.path = path
        self.best = math.inf
        self.sol = None

    def check(self, x):
        obj, error, index = self.net.verify(x)
        if error > 8e-7 or not math.isfinite(obj):
            log('Rejected candidate with error', error, 'at', index)
            return False
        if obj < self.best-1e-7:
            write_answer(self.path, self.net.name, x)
            self.best, self.sol = obj, x
            log('Saved cost %.8f, max error %.3g, shed %.6g, overload %.6g' %
                (obj, error, sum(x[j] for j in self.net.d), sum(x[j] for j in self.net.o)))
        return True


class Master:
    """Original generation model with the network represented by selected rows.

    A negative row number -1-t is the energy balance for hour t. Positive
    numbers identify individual base-case or outage rows in the MPS.
    """
    def __init__(self, m, net):
        self.m, self.net = m, net
        variables = m.getVars()
        self.var = {j: variables[j] for j in net.gen}
        m.remove([v for i, v in enumerate(variables) if i not in self.var])
        m.remove([c for c, n in zip(m.getConstrs(), m.getAttr('ConstrName')) if n[0] in 'bvl'])
        self.lines = {}
        self.shed = [[] for _ in range(net.h)]
        self.aggregate = {}
        self.expanded = set()
        m.update()
        for h in range(net.h):
            js, aa, b, o = net.project(-h-1)
            ds = [j for j in js if net.name[j][0] == 'd' and net.hi[j] > 0]
            self.shed[h] = ds
            if ds:
                self.aggregate[h] = m.addVar(obj=min(net.obj[j] for j in ds),
                                             ub=sum(net.hi[j] for j in ds))
        self.update([-h-1 for h in range(net.h)], [])

    def add(self, i):
        if i in self.lines:
            return
        net, m = self.net, self.m
        js, aa, b, o = net.project(i)
        h = -i-1 if i < 0 else int(net.name[o][1:].split('[')[0])
        coeffs, variables = [], []
        minimum = 0.
        for j, a in zip(js, aa):
            if j in self.var:
                if abs(a) > 1e-13:
                    coeffs.append(a)
                    variables.append(self.var[j])
            elif net.hi[j] > 0:
                if i < 0 and a != -1:
                    raise ValueError('Unexpected load-shed coefficient')
                minimum = min(minimum, a)
        # For a given total curtailment, minimize each line coefficient
        # independently across buses. This provides an outer relaxation.
        if h in self.aggregate and h not in self.expanded and minimum:
            variables.append(self.aggregate[h])
            coeffs.append(minimum)
        if i >= 0:
            if o not in self.var:
                self.var[o] = m.addVar(lb=net.lo[o], ub=net.hi[o], obj=net.obj[o], name=net.name[o])
            variables.append(self.var[o])
            coeffs.append(-1.)
        lhs = gp.LinExpr(coeffs, variables)
        self.lines[i] = (h, m.addLConstr(lhs, '<' if i >= 0 else '=', b))

    def expand(self, h):
        """Restore individual curtailment variables in every row of this hour."""
        if h in self.expanded:
            return
        self.expanded.add(h)
        net, m = self.net, self.m
        self.aggregate[h].UB = 0.
        for j in self.shed[h]:
            self.var[j] = m.addVar(lb=net.lo[j], ub=net.hi[j], obj=net.obj[j], name=net.name[j])
        for i, (hh, row) in self.lines.items():
            if hh == h:
                js, aa, b, o = net.project(i)
                for j, a in zip(js, aa):
                    if net.name[j][0] == 'd' and net.hi[j] > 0 and abs(a) > 1e-13:
                        m.chgCoeff(row, self.var[j], a)

    def vector(self, xx):
        x = self.net.vector()
        for j, v in self.var.items():
            x[j] = xx[v.index]
        used = []
        for h, var in self.aggregate.items():
            if h not in self.expanded and xx[var.index] > 0.:
                v = xx[var.index]
                if v > 1e-8:
                    used.append(h)
                # Produce a real dispatch even for a provisional incumbent
                # that uses the optimistic curtailment relaxation.
                for j in self.shed[h]:
                    x[j] = min(self.net.hi[j], v)
                    v -= x[j]
                    if v <= 0.:
                        break
        return x, used

    def check_network(self, xx):
        x, used = self.vector(xx)
        violated = self.net.evaluate(x)
        return x, [i for i in violated if i not in self.lines], used

    def nearby(self, x, margin):
        # Flows were reconstructed by check_network. Use a fresh vector
        # here so a saved solution never changes after verification.
        copy = self.net.vector.from_buffer_copy(x)
        ids = self.net.evaluate(copy, -margin)
        return [i for i in ids if i not in self.lines]

    def update(self, lines, used):
        for h in used:
            self.expand(h)
        for i in lines:
            self.add(i)
        self.m.update()

    def warm_start(self, x):
        js = self.net.binary
        self.m.setAttr('Start', [self.var[j] for j in js], [round(x[j]) for j in js])


def separate(master, units):
    """Price the units using a warm-started sequence of LP relaxations."""
    m, net = master.m, master.net
    ints = [master.var[j] for j in net.binary]
    m.setAttr('VType', ints, ['C']*len(ints))
    result = None
    for it in range(12):
        if left() < 45:
            break
        m.Params.TimeLimit = min(100., left()*.15)
        m.optimize()
        if m.Status != GRB.OPTIMAL:
            break
        x, lines, used = master.check_network(m.getAttr('X'))
        log('LP', it, round(m.ObjVal, 5), 'new security rows', len(lines), 'shed hours', len(used))
        if not lines and not used:
            if units and not m.IsMIP:
                zeros, ones, valid, residual = penalties(master, units, x)
                result = (m.ObjVal, zeros, ones, valid)
                log('Unit pricing residual', residual, 'bounds enabled', valid)
            near = master.nearby(x, 10.)
            if len(near) < 150:
                master.update(near, [])
            break
        master.update(lines, used)
    m.setAttr('VType', ints, [net.vt[j] for j in net.binary])
    m.update()
    return result


def restrict(m, master, zeros, ones, amount):
    vs = m.getVars()
    for table, attr, bound in ((zeros, 'UB', 0), (ones, 'LB', 1)):
        fix = [vs[master.var[j].index] for j, loss in table.items() if loss > amount]
        m.setAttr(attr, fix, [bound]*len(fix))
    m.update()


def first_schedule(master, out, pricing):
    """Use a small restricted problem to find an upper bound quickly."""
    if not pricing or left() < 65:
        return
    base, zeros, ones, valid = pricing
    m = master.m
    with m.copy() as trial:
        restrict(trial, master, zeros, ones, 2000.)
        trial.Params.TimeLimit = min(35., left()*.07)
        trial.Params.MIPGap = 1e-5
        trial.optimize()
        if not trial.SolCount:
            return
        xx = trial.getAttr('X')
        x, lines, used = master.check_network(xx)
        if not out.check(x):
            return
        if used or lines:
            master.warm_start(x)
        else:
            m.setAttr('Start', m.getVars(), xx)
        master.update(lines, [])
    # Only fix a decision in the full search if its lower bound exceeds
    # the cost of the verified incumbent, including a numerical cushion.
    if valid and math.isfinite(out.best) and out.best >= base-.01:
        restrict(m, master, zeros, ones, max(10., out.best-base+5.))


class Checkpoint:
    """Atomically save improving feasible incumbents during long MIP solves."""
    def __init__(self, master, out):
        self.master, self.out = master, out
        self.last = -math.inf
        self.vars = master.m.getVars()

    def __call__(self, m, where):
        if where != GRB.Callback.MIPSOL:
            return
        now = time.monotonic()
        if now-self.last < 20 or left() < 1:
            return
        if m.cbGet(GRB.Callback.MIPSOL_OBJ) >= self.out.best-1e-7:
            return
        self.last = now
        try:
            x, lines, used = self.master.check_network(m.cbGetSolution(self.vars))
            self.out.check(x)
        except Exception as exc:
            log('Checkpoint error', exc)


def dispatch(master, out, x):
    """Reoptimize all continuous variables with rounded unit decisions."""
    m, net = master.m, master.net
    for _ in range(6):
        if left() < 4:
            return
        with m.relax() as lp:
            variables = lp.getVars()
            fixed = [variables[master.var[j].index] for j in net.binary]
            decisions = [round(x[j]) for j in net.binary]
            lp.setAttr('LB', fixed, decisions)
            lp.setAttr('UB', fixed, decisions)
            lp.Params.FeasibilityTol = 1e-9
            lp.Params.TimeLimit = max(.01, min(6., left()-2.))
            lp.optimize()
            if not lp.SolCount:
                return
            xx, lines, used = master.check_network(lp.getAttr('X'))
            out.check(xx)
        if not lines and not used:
            return
        master.update(lines, used)


def solve(m, net, out):
    master = Master(m, net)
    units = strengthen(master)
    log('Tightened', len(units), 'units')
    m.Params.Method = 1
    pricing = separate(master, units)
    first_schedule(master, out, pricing)
    m.Params.MIPGap = 1e-10
    m.Params.MIPGapAbs = .0001
    while left() > 6:
        m.Params.TimeLimit = max(.01, left()-12.)
        m.optimize(Checkpoint(master, out))
        if not m.SolCount:
            break
        x, lines, used = master.check_network(m.getAttr('X'))
        log('MIP', m.Status, 'objective', m.ObjVal, 'bound', m.ObjBound,
            'new security rows', len(lines), 'shed hours', len(used))
        accepted = out.check(x)
        if out.best <= m.ObjBound+.0001:
            break
        if not lines and not used:
            if not accepted:
                dispatch(master, out, x)
            break
        near = master.nearby(x, 15.)
        if len(near) < 150:
            lines = list(dict.fromkeys(lines+near))
        master.update(lines, used)
        dispatch(master, out, x)
        if out.sol is not None:
            master.warm_start(out.sol)
        if left() < 15:
            break


def fallback(path, solution, env):
    """Ordinary MIP solve for an input without the projected structure."""
    if left() < 8:
        return 1
    with gp.read(path, env=env) as m:
        m.Params.FeasibilityTol = 1e-8
        m.Params.IntFeasTol = 1e-8
        m.Params.MIPFocus = 1
        m.Params.TimeLimit = max(.01, left()-5.)
        m.optimize()
        if not m.SolCount or m.MaxVio > 9e-7:
            return 1
        write_answer(solution, m.getAttr('VarName'), m.getAttr('X'))
    return 0


def main(path, solution):
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag', 0)
        env.setParam('ThreadLimit', 2)
        env.setParam('Threads', 2)
        env.setParam('Seed', 0)
        env.start()
        out = None
        try:
            with gp.read(path, env=env) as m:
                m.Params.Threads = 2
                m.Params.Seed = 0
                m.Params.FeasibilityTol = 1e-8
                m.Params.IntFeasTol = 1e-8
                m.Params.SoftMemLimit = 5
                log('Read', m.NumVars, 'variables,', m.NumConstrs, 'constraints')
                net = Network(path, m)
                out = Incumbent(net, solution)
                solve(m, net, out)
        except (ValueError, KeyError, IndexError, gp.GurobiError) as exc:
            log('Model processing error', exc)
        if out is not None and out.sol is not None:
            log('Final cost', out.best)
            return 0
        return fallback(path, solution, env)


if __name__ == '__main__':
    raise SystemExit(main(sys.argv[1], Path(sys.argv[2])))
