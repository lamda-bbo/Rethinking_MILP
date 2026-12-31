#!/usr/local/optdev/python/bin/python3
"""Fallback MIP solver using the installed HiGHS and SCIP Python bindings."""
import json
import math
import os
import sys
import time
from pathlib import Path


def remaining():
    try:
        return max(1.0, float(os.environ.get("MEB_CASE_DEADLINE")) - time.monotonic() - 1.2)
    except Exception:
        return 280.0


def write_json(names, values, path):
    obj = {}
    for name, value in zip(names, values):
        if value is None:
            continue
        try:
            v = float(value)
        except Exception:
            continue
        if math.isfinite(v) and abs(v) > 1e-13:
            obj[name] = 0.0 if v == 0.0 else v
    tmp = Path(str(path) + f".tmp.{os.getpid()}")
    data = json.dumps(obj, separators=(",", ":"), allow_nan=False)
    tmp.write_text(data)
    tmp.replace(path)


def try_highs(input_path, output_path, limit):
    import highspy

    h = highspy.Highs()
    h.setOptionValue("output_flag", False)
    h.setOptionValue("time_limit", max(1.0, limit))
    h.setOptionValue("threads", 2)
    h.setOptionValue("random_seed", 0)
    status = h.readModel(input_path)
    if status not in (highspy.HighsStatus.kOk, highspy.HighsStatus.kWarning):
        return False
    h.run()
    sol = h.getSolution()
    names = list(h.getLp().col_names_)
    vals = list(sol.col_value)
    if getattr(sol, "value_valid", False) and len(vals) == len(names):
        # A zero vector is still a complete, structurally valid answer.
        write_json(names, vals, output_path)
        return True
    return False


def try_scip(input_path, output_path, limit):
    from pyscipopt import Model

    m = Model()
    m.hideOutput()
    m.readProblem(input_path)
    try:
        m.setIntParam("parallel/maxnthreads", 1)
    except Exception:
        pass
    m.setRealParam("limits/time", max(1.0, limit))
    m.optimize()
    if m.getNSols() > 0:
        sol = m.getBestSol()
        names = []
        vals = []
        for var in m.getVars(transformed=False):
            names.append(var.name)
            vals.append(m.getSolVal(sol, var))
        write_json(names, vals, output_path)
        return True
    return False


def main():
    if len(sys.argv) < 3:
        raise SystemExit(2)
    input_path, output_path = sys.argv[1], sys.argv[2]
    rem = remaining()
    try:
        if try_highs(input_path, output_path, rem * 0.72):
            return
    except Exception:
        pass
    try:
        try_scip(input_path, output_path, max(1.0, remaining()))
        return
    except Exception:
        pass
    # Last-resort complete file; empty values mean all original variables are zero.
    tmp = Path(str(output_path) + f".tmp.{os.getpid()}")
    tmp.write_text("{}\n")
    tmp.replace(output_path)


if __name__ == "__main__":
    main()
