"""Read a free-format placement MPS and keep the best checked assignment.

The search process sends one bin index per item. Reconstruct every deficit
from the original decimal coefficients and test all rows before publishing.
"""
import json
import math
import os
import select
import subprocess
import sys
import time
from decimal import Decimal


def replace(path, solution):
    temp = path + ".partial"
    with open(temp, "w") as stream:
        json.dump(solution, stream, allow_nan=False, separators=(",", ":"))
    os.replace(temp, path)


def general_solve(path, output, deadline, placement=None):
    """Handle models outside the specialized solver's dimensions."""
    import gurobipy as gp
    with gp.Env(empty=True) as env:
        env.setParam("OutputFlag", 0)
        env.setParam("ThreadLimit", 2)
        env.start()
        with gp.read(path, env=env) as model:
            model.Params.Threads = 2
            model.Params.Seed = 0
            model.Params.FeasibilityTol = 1e-8
            model.Params.IntFeasTol = 1e-8
            model.Params.TimeLimit = max(0.01, deadline - time.monotonic() - 2)
            model.Params.SoftMemLimit = 2
            model.optimize()
            if model.SolCount:
                values = {v.VarName: v.X for v in model.getVars() if v.X}
                if placement is None:
                    replace(output, values)
                else:
                    assignment = [-1] * placement.n
                    for key, value in values.items():
                        if key.startswith("place_") and value > .5:
                            _, i, j = key.split("_")
                            assignment[int(i)] = int(j)
                    placement.offer(assignment, output)


class Model:
    def __init__(self, path):
        rows, columns, rhs, bounds = {}, {}, {}, {}
        section = ""
        with open(path) as stream:
            for line in stream:
                a = line.split()
                if not a or a[0].startswith("*"):
                    continue
                if not line[0].isspace():
                    section = a[0]
                elif section == "ROWS":
                    rows[a[1]] = a[0]
                elif section in ("COLUMNS", "RHS"):
                    if a[1] == "'MARKER'":
                        continue
                    dest = rhs if section == "RHS" else columns.setdefault(a[0], {})
                    for key, val in zip(a[1::2], a[2::2]):
                        dest[key] = Decimal(val)
                elif section == "BOUNDS":
                    bounds[a[2]] = a[0], Decimal(a[3]) if len(a) > 3 else 1
        n = sum(key.startswith("copies_ct_") for key in rows)
        r = sum(key.startswith("max_deficit_") for key in columns)
        b = sum(key.startswith("deficit_") for key in columns) // r
        self.n, self.r, self.b = n, r, b
        self.w = [[columns[f"place_{i}_0"].get(f"deficit_ct_0_{k}", 0)
                   for k in range(r)] for i in range(n)]
        self.worst = [columns[f"max_deficit_{k}"]["COST"] for k in range(r)]
        self.unit = [columns[f"deficit_0_{k}"]["COST"] for k in range(r)]
        assert n and b and r
        assert len(columns) == n*b + b*r + r and len(rows) == 1+n+3*b*r
        for i in range(n):
            assert rhs[f"copies_ct_{i}"] == 1
            for j in range(b):
                key = f"place_{i}_{j}"
                assert bounds[key][0] == "BV"
                for k in range(r):
                    assert columns[key].get(f"deficit_ct_{j}_{k}", 0) == self.w[i][k]
        for j in range(b):
            for k in range(r):
                assert rhs[f"deficit_ct_{j}_{k}"] == 1
                assert columns[f"deficit_{j}_{k}"]["COST"] == self.unit[k]
        self.rows, self.columns, self.rhs, self.bounds = rows, columns, rhs, bounds
        self.best = math.inf

    def offer(self, assignment, output):
        if len(assignment) != self.n or any(not 0 <= j < self.b for j in assignment):
            return
        sol = {f"place_{i}_{j}": 1 for i, j in enumerate(assignment)}
        for k in range(self.r):
            ds = [1] * self.b
            for i, j in enumerate(assignment):
                ds[j] -= self.w[i][k]
            for j, x in enumerate(ds):
                if x > 0:
                    sol[f"deficit_{j}_{k}"] = x
            if max(ds) > 0:
                sol[f"max_deficit_{k}"] = max(ds)
        lhs = dict.fromkeys(self.rows, 0)
        for key, value in sol.items():
            if key in self.bounds and value > self.bounds[key][1]:
                return
            for name, coef in self.columns[key].items():
                lhs[name] += value*coef
        if lhs["COST"] >= self.best:
            return
        for row, sense in self.rows.items():
            delta = lhs[row] - self.rhs.get(row, 0)
            if (sense == "E" and delta) or (sense == "G" and delta < 0) or (sense == "L" and delta > 0):
                return
        replace(output, {key: float(val) for key, val in sol.items()})
        self.best = lhs["COST"]


    def greedy(self):
        w = [list(map(float, x)) for x in self.w]
        order = sorted(range(self.n), key=lambda i: -sum(q*q for q in w[i]))
        a = [0] * self.n
        sums = [[0.] * self.r for _ in range(self.b)]
        for i in order:
            j = min(range(self.b), key=lambda t: math.sumprod(w[i], sums[t]))
            a[i] = j
            for k in range(self.r):
                sums[j][k] += w[i][k]
        return a


def native_search(model, output, stop):
    lines = [" ".join(map(str, (model.n, model.b, *model.worst, *model.unit)))]
    lines.extend(" ".join(map(str, w)) for w in model.w)
    remaining = stop - time.monotonic()
    if remaining <= 1:
        return False
    with subprocess.Popen(["/build/search", str(remaining - .95)],
                          stdin=subprocess.PIPE, stdout=subprocess.PIPE) as proc:
        try:
            proc.stdin.write(("\n".join(lines)+"\n").encode())
            proc.stdin.close()
            pending = b""
            while True:
                wait = stop - time.monotonic() - .45
                if wait <= 0 or not select.select([proc.stdout], [], [], wait)[0]:
                    break
                block = os.read(proc.stdout.fileno(), 65536)
                if not block:
                    break
                *answers, pending = (pending+block).split(b"\n")
                for line in answers:
                    model.offer(list(map(int, line.split())), output)
        except BrokenPipeError:
            pass
        finally:
            try:
                proc.wait(timeout=max(0., min(.12, stop-time.monotonic()-.4)))
            except subprocess.TimeoutExpired:
                proc.kill()
    return proc.returncode == 0


def solve(path, output, deadline):
    try:
        model = Model(path)
    except (KeyError, AssertionError, ValueError, IndexError, ArithmeticError):
        general_solve(path, output, deadline)
        return
    model.offer(model.greedy(), output)
    handled = False
    if model.r == 3 and model.n <= 128 and min(model.worst+model.unit) > 0:
        stop = deadline
        if not math.isfinite(model.best):
            stop = min(stop, time.monotonic()+8)
        handled = native_search(model, output, stop)
    if (not handled or not math.isfinite(model.best)) and deadline-time.monotonic() > 2:
        general_solve(path, output, deadline, model)


if __name__ == "__main__":
    deadline = float(os.environ.get("MEB_CASE_DEADLINE", time.monotonic()+300))
    solve(sys.argv[1], sys.argv[2], deadline)
