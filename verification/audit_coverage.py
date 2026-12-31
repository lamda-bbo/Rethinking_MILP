"""Prove file and journal coverage separately from feasibility and timing."""
from pathlib import Path as P
from collections import Counter
import csv, hashlib, json, itertools, math
from decimal import Decimal

def records(path):
    with open(path,encoding='utf-8-sig',newline='') as stream:
        yield from csv.DictReader(stream)

def audit():
    assert __debug__
    dest=P('evidence')
    by_kind=Counter()
    paths=set()
    final_paths=set()
    journal_count=Counter()
    counts=Counter()
    invalid=Counter()
    seen=set()
    for r in records(dest/'records.csv'):
        key=(r['archive'],r['path'],r['index'])
        assert key not in seen
        seen.add(key)
        by_kind[r['kind']]+=1
        root=r['archive'].split('_')[0] if not '60m' in r['archive'] else 'hour'
        if root=='solver':assert 'solver_run_' in r['path']
        p=P(root)/r['path']
        if r['index']:
            assert int(r['index'])==journal_count[p]
            journal_count[p]+=1
        else:
            assert p not in paths
            paths.add(p)
            if r['kind'].endswith('_final'):final_paths.add(p)
        if r['valid_decimal']=='False':
            invalid[(r['kind'],r['path'].split('/')[1],r['late'])]+=1
        if r['kind'].endswith('_final'):
            counts['final_pass' if r['valid_decimal']=='True' else 'final_fail']+=1
    finals=set()
    for folder in ('agent','solver','hour'):
        finals.update(P(folder).glob('*/**/cases/*/decision.json'))
    assert finals==final_paths
    assert paths==finals
    files={p for root in ('solver','hour') for p in P(root).glob('*/**/cases/*/improvements/improvements.bin')}
    assert len(files)==5750 and set(journal_count)<=files
    for f in files:
        n=int(json.loads((f.parent/'audit.json').read_text())['events'])
        assert journal_count[f]==n
    assert len(final_paths)==13298 and sum(by_kind.values())==163425
    print(dict(counts),dict(by_kind))
    results={'counts':dict(counts),'records':dict(by_kind),'journal_files':len(files),
             'invalid':[dict(kind=k,group=g,late=l,count=n) for (k,g,l),n in sorted(invalid.items())]}
    (dest/'coverage.json').write_text(json.dumps(results,indent=2)+'\n')

if __name__=='__main__': audit()

