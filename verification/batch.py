"""Run a single precision checker on all archived records in each model."""
import json, os, hashlib, subprocess, sys, time, multiprocessing as mp, gc
from pathlib import Path as P
from concurrent.futures import ProcessPoolExecutor,as_completed

def sha(x):
    return hashlib.sha256(x.read_bytes()).hexdigest()

def pin(pairs):
    os.sched_setaffinity(0,pairs[(mp.current_process()._identity[0]-1)%len(pairs)])

def run(case,checker):
    start=time.monotonic()
    out=P(checker+'-out')/(case+'.json')
    if out.exists():return case, 'cached'
    t=json.loads((P('index')/(case+'.json')).read_bytes())
    meta=t['meta']
    model=P('mps')/meta['family']/case.split('-')[1]/'fixed.mps'
    assert sha(model)==meta['mps_sha256']
    files=[P('vectors')/case/(str(i)+'.json') for i in range(len(t['items']))]
    assert all(sha(f)==r['sha'] for f,r in zip(files,t['items']))
    if checker=='quad':
        result=subprocess.run(['./quad',model],text=True,input=''.join(str(f)+'\n' for f in files),
                              stdout=subprocess.PIPE,check=True)
        head,*raw=result.stdout.splitlines()
        assert list(map(int,head.split()))[:2]==[int(meta['rows']),int(meta['columns'])]
        rows=[]
        for line in raw:
            v,c,ok=line.split()
            rows.append(dict(violation=v,objective=c,valid=bool(int(ok))))
    else:
        from batch_decimal import calculate
        rows=calculate(model,files)
    assert len(rows)==len(files)
    for r,s in zip(rows,t['items']):r['sha']=s['sha']
    out.with_suffix('.part').write_text(json.dumps(rows,allow_nan=False))
    out.with_suffix('.part').replace(out)
    gc.collect()
    return case, (len(rows),sum(v['valid']!=r['valid'] for r,v in zip(t['items'],rows)),round(time.monotonic()-start,2))

if __name__=='__main__':
    assert __debug__ and P('prepared').is_file() and os.getpriority(os.PRIO_PROCESS,0)==0
    cpus=os.sched_getaffinity(0)
    pairs=sorted({tuple(map(int,P(f'/sys/devices/system/cpu/cpu{i}/topology/thread_siblings_list').read_text().split(','))) for i in cpus})
    assert len(pairs)*2==len(cpus) and all(len(p)==2 and set(p)<=cpus for p in pairs)
    checker=sys.argv[1]
    assert checker in ('decimal','quad')
    (P(checker+'-out')).mkdir(exist_ok=True)
    jobs=sorted(P('index').glob('*.json'),key=lambda f: (['UC','SCUC','WA','IP'].index(f.stem.split('-')[0]),-f.stat().st_size))
    assert len(jobs)==300
    print('workers',len(pairs),flush=True)
    with ProcessPoolExecutor(len(pairs),initializer=pin,initargs=(pairs,)) as pool:
        futures=[pool.submit(run,p.stem,checker) for p in jobs]
        for f in as_completed(futures):
            print(*f.result(),flush=True)

