"""Backup path for MPS models without the expected symmetry or dimensions."""
import json
import os
import sys
import time
from pyscipopt import Model

model = Model()
model.hideOutput()
model.readProblem(sys.argv[1])
model.setIntParam("parallel/maxnthreads", 1)
end = float(os.environ.get("MEB_CASE_DEADLINE", time.monotonic()+299))
model.setRealParam("limits/time", max(0.01, end-time.monotonic()-2.0))
model.setRealParam("numerics/feastol", 1.0e-8)
model.optimize()
if model.getNSols():
    sol = model.getBestSol()
    ans = {v.name: float(model.getSolVal(sol, v))
           for v in model.getVars(transformed=False)}
    tmp = sys.argv[2]+".tmp."+str(os.getpid())
    with open(tmp, "w") as out:
        json.dump({k: v for k, v in ans.items() if v}, out, allow_nan=False)
    os.replace(tmp, sys.argv[2])
