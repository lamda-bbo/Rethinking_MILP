"""Index archived JSON solutions and losslessly decode the commercial solver journals."""
import csv, os, array, json, hashlib, sys, math, itertools
from collections import defaultdict, Counter
from pathlib import Path as P
from concurrent.futures import ProcessPoolExecutor
from quiet_journal import entries

def rows(file):
    with open(file, encoding="utf-8-sig",newline='') as stream:
        return list(csv.DictReader(stream))

def sha(b):
    return hashlib.sha256(b).hexdigest()

def prepare(task):
    case, group, info = task
    folder = P('vectors') / case
    folder.mkdir(exist_ok=True)
    model = P('mps') / case.split('-')[0] / case.split('-')[1] / 'fixed.mps'
    assert sha(model.read_bytes()) == info['mps_sha256']
    data = []
    def record(kind, path, blob, valid, objective, index='', offset='', rawsha='', late=False):
        assert path.is_relative_to(directory)
        assert isinstance(valid, bool)
        dest=folder/(str(len(data))+'.json')
        if not dest.exists():
            if index=='':os.link(path,dest)
            else:dest.write_bytes(blob)
        else:assert dest.read_bytes()==blob
        data.append(dict(kind=kind,archive=row['archive'],path=str(path.relative_to(directory)),index=index,
                         offset=offset,sha=sha(blob),raw_sha=rawsha,valid=valid,objective=objective,late=late))
    for row in group:
        directory = {'agent_runs.tar.zst':'agent','solver_runs.tar.zst':'solver','solver_runs_60m.tar.zst':'hour'}[row['archive']]
        assert row['mps_sha256']==info['mps_sha256']
        receipt=P(directory)/row['record_path']
        assert sha(receipt.read_bytes()) == row['checked_sha256']
        final_path=receipt.parent/'decision.json'
        if row['decision_path']:
            path=P(directory)/row['decision_path']
            assert path==final_path
            blob=path.read_bytes()
            assert sha(blob)==row['decision_sha256']
            record(directory+'_final',path,blob,row['feasible']=='True',row['objective'])
        else:
            assert row['feasible']=='False' and not final_path.exists()
        sub=receipt.parent/'improvements'
        if directory in ('hour','solver'):
            path=sub/'improvements.bin'
            names=json.loads((sub/'columns.json').read_bytes())
            assert len(names)==int(info['columns'])==len(set(names))
            with (sub/'verdicts.jsonl').open() as f:
                vs=list(map(json.loads,f))
            assert len(vs)==int(row['improvements'])
            for i,(e,v) in enumerate(zip(entries(path,len(names),row['watchdog']=='True'),vs,strict=True)):
                pos,final,t,cost,raw=e
                assert (i,pos,t,cost,sha(raw))==(v['number'],v['offset'],v['found'],v['reported'],v['sha256'])
                assert final==(v['source']=='final')
                assert set(v['reasons'])<={'after_deadline','constraint_violation','objective_mismatch'}
                assert v['valid']==(not v['reasons'])
                late=t>float(row['cutoff_s'])
                assert late==('after_deadline' in v['reasons'])
                x=array.array('d',raw)
                assert sys.byteorder=='little' and x.itemsize==8
                sparse={k:w for k,w in zip(names,x,strict=True) if w}
                blob=json.dumps(sparse,allow_nan=False,separators=(',',':')).encode()
                if str(i)==row['selected_index']:
                    assert sparse==json.loads(final_path.read_bytes())
                record(directory+'_candidate',path,blob,'constraint_violation' not in v['reasons'],v['objective'],i,pos,v['sha256'],late)
    out=P('index')/(case+'.json')
    out.write_text(json.dumps(dict(meta=info,items=data),allow_nan=False))
    return Counter(x['kind'] for x in data)

if __name__=='__main__':
    assert __debug__ and os.getpriority(os.PRIO_PROCESS,0)==0
    meta={r['case_id']:r for r in rows('solver/cases.csv')}
    group=defaultdict(list)
    for r in rows('five.csv')+rows('hour.csv'):group[r['case_id']].append(r)
    assert len(group)==300 and sum(map(len,group.values()))==14750
    for folder in ('index','vectors'):P(folder).mkdir(exist_ok=True)
    counts=Counter()
    with ProcessPoolExecutor(int(sys.argv[1])) as executor:
        for c in executor.map(prepare,sorted([(k,v,meta[k]) for k,v in group.items()],key=lambda p:-int(meta[p[0]]['columns']))):
            counts.update(c)
    print(counts)
    assert counts==dict(agent_final=8998,solver_final=3400,hour_final=900,hour_candidate=28202,solver_candidate=121925)
    P('prepared').write_text(json.dumps(counts))

