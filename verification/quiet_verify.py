"""One offline pass over the improving incumbent journal, after the solve timer has stopped."""
import hashlib
import json
import math
import os
from pathlib import Path
import time

import numpy as np

if __package__:
    from .quiet_journal import entries, save
else:
    from quiet_journal import entries, save


def evaluate(x, matrix, row_lo, row_hi, lower, upper, integer, cost, offset):
    lhs = matrix @ x
    if not np.isfinite(x).all() or not np.isfinite(lhs).all():
        return None, None
    iv = x[integer]
    violation = float(max(0., np.max(lower-x), np.max(x-upper),
                          np.max(abs(iv-np.rint(iv)), initial=0.),
                          np.max(row_lo-lhs, initial=0.), np.max(lhs-row_hi, initial=0.)))
    value = float(cost @ x + offset)
    return (value if math.isfinite(value) else None), violation


def verify(archive, dest, model, names, request, report, arrays):
    start = time.monotonic()
    columns = json.loads((archive/'columns.json').read_bytes())
    if len(names) != len(set(names)) or len(columns) != len(names) or set(names) != set(columns):
        raise ValueError('column identity mismatch')
    if columns == names:
        perm = None
    else:
        lookup = {key: i for i,key in enumerate(columns)}
        perm = np.fromiter((lookup[k] for k in names), dtype=np.int64)
    if hashlib.sha256(model.read_bytes()).hexdigest()!=request['sha256']:
        raise ValueError('wrong original MPS')
    limit = request['case_s']
    first = best = vector = None
    rejected = accepted = late = count = 0
    first_raw = None
    records = archive/'verdicts.jsonl'
    rawfile = archive/'improvements.bin'
    with records.open('x') as fp:
        for pos,final,t,cost,raw in entries(rawfile,len(names),report.get('watchdog',False)):
            x = np.frombuffer(raw,dtype='<f8')
            if perm is not None:
                x = x[perm]
            value,violation = evaluate(x,*arrays)
            meta = dict(number=count,offset=pos,source='final' if final else 'callback',found=t,
                        reported=cost,objective=value,violation=violation,
                        sha256=hashlib.sha256(raw).hexdigest())
            count += 1
            reason = []
            if t > limit:
                reason.append('after_deadline')
                late += 1
            elif first_raw is None:
                first_raw = t
            if violation is None or violation > 1e-6:
                reason.append('constraint_violation')
            if value is None or not math.isclose(cost,value,rel_tol=1e-10,abs_tol=1e-6):
                reason.append('objective_mismatch')
            if reason:
                if t <= limit:
                    rejected += 1
            else:
                accepted += 1
                if first is None:
                    first = meta
                if best is None or value < best['objective']:
                    best,vector = meta,x
            fp.write(json.dumps(dict(meta,valid=not reason,reasons=reason),allow_nan=False)+'\n')
    if not report.get('watchdog') and count != report['improvements']:
        raise ValueError('lost an improvement')
    if best is not None:
        file = 'decision.json'
        save(dest/file,{names[i]:float(vector[i]) for i in np.flatnonzero(vector)})
        best = dict(best,file=file,digest=hashlib.sha256((dest/file).read_bytes()).hexdigest())
    bound = report.get('bound')
    gap = None if bound is None or best is None else abs(best['objective']-bound)/max(1e-12,abs(best['objective']))
    summary = dict(report,sha256=request['sha256'],threads=2,seed=0,first=first,first_raw=first_raw,
                   clock='read through last in-budget observation; verification after solve',
                   accepted=accepted,rejected=rejected,late=late,checked=count,
                   verification_s=time.monotonic()-start,
                   snapshots=[dict(cutoff=limit,solution=best,feasible=best is not None,
                                   bound_at_return=bound,gap_at_return=gap)])
    save(archive/'audit.json',dict(mps_sha256=request['sha256'],columns=len(names),events=count,
         accepted=accepted,rejected=rejected,late=late,storage='uncompressed f64le',bytes=rawfile.stat().st_size,
         selected=None if best is None else best['number'],watchdog=report.get('watchdog',False)))
    save(dest/'result.json',summary)
    return summary
