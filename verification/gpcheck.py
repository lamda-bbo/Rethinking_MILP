import json,sys,os,math,hashlib,time
from pathlib import Path as P
sys.path[:0]=['/pkg','/deps','/code']
from quiet_verify import evaluate
import numpy as np, gurobipy as gp
def main():
 assert gp.gurobi.version()==(14,0,0)
 assert len(os.sched_getaffinity(0))==2 and os.getpriority(os.PRIO_PROCESS,0)==0
 with gp.Env(empty=True) as env:
  env.setParam('OutputFlag',0);env.setParam('ThreadLimit',2);env.start()
  for task in json.loads(P('/data/tasks.json').read_bytes()):
   info=task['meta']; case=info['case_id']
   folder=P('/vectors')/case
   file=P('/mps')/info['family']/case.split('-')[1]/'fixed.mps'
   assert hashlib.sha256(file.read_bytes()).hexdigest()==info['mps_sha256']
   with gp.read(str(file),env=env) as m:
    assert m.ModelSense==1 and m.NumVars==int(info['columns']) and m.NumConstrs==int(info['rows']) and m.IsMIP and not(m.NumSOS or m.NumQNZs or m.NumQConstrs or m.NumGenConstrs)
    m.Params.Threads=2;m.Params.Seed=0;m.Params.FeasibilityTol=1e-6;m.Params.IntFeasTol=1e-6
    m.Params.DualReductions=0
    m.Params.TimeLimit=60
    v=m.getVars(); names=m.VarName; varset=set(names)
    assert len(names)==len(varset)
    lo=np.array(m.LB);hi=np.array(m.UB);integer=np.array(m.VType)!='C'
    rhs=np.array(m.RHS); sense=np.array(m.Sense)
    matrix=m.getA()
    arrays=(matrix,np.where(sense=='<',-np.inf,rhs),np.where(sense=='>',np.inf,rhs),lo,hi,integer,np.array(m.Obj),m.ObjCon)
    ans=[]
    for j,record in enumerate(task['items']):
     raw=(folder/f'{j}.json').read_bytes()
     assert hashlib.sha256(raw).hexdigest()==record['sha']
     d=json.loads(raw); assert not d.keys()-varset
     x=np.fromiter((d.get(k,0.) for k in names),dtype=float,count=len(names));assert np.all(np.isfinite(x))
     bv=max(0.,float(np.max(lo-x)),float(np.max(x-hi)));iv=float(np.max(abs(x[integer]-np.rint(x[integer])),initial=0))
     value,violation=evaluate(x,*arrays)
     assert value is not None and violation is not None
     m.reset(1)
     m.setAttr('LB',v,x);m.setAttr('UB',v,x)
     m.update()
     m.optimize()
     ok=m.Status==gp.GRB.OPTIMAL
     a=dict(id=j,sha=record["sha"],objective64=value,violation64=violation,valid64=violation<=1e-6,status=m.Status,bound=bv,integrality=iv,expected=record['valid'])
     if m.SolCount:
      y=np.array(m.X); shift=float(np.max(np.abs(x-y)))
      a.update(shift=shift,native_violation=m.MaxVio,constr=m.ConstrVio,objective=m.ObjVal)
      a.update(cost_delta=abs(m.ObjVal-value))
      ok=ok and shift<=1e-6 and m.MaxVio<=1e-6
     else:ok=False
     a['ok']=bool(ok and max(bv,iv)<=1e-6)
     ans.append(a)
    print('AUDIT '+json.dumps(dict(case=case,results=ans),allow_nan=False),flush=True)
try:main()
except gp.GurobiError as e:
 print('Gurobi code',e.errno,flush=True)
 sys.exit(5)

