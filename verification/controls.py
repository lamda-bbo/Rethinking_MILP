"""Exercise the original single-vector decimal checker on representative boundary cases."""
from pathlib import Path as P
import os, json, csv
from decimal import Decimal as D
from concurrent.futures import ProcessPoolExecutor
from decimal_check import check

def one(row):
    case, idx, q, kind = row
    model=P('mps')/case.split('-')[0]/case.split('-')[1]/'fixed.mps'
    a=check(model,P('vectors')/case/f'{idx}.json')
    assert a['valid']==q['valid'],(case,idx)
    return dict(case=case,idx=idx,kind=kind,**a)

if __name__=='__main__':
    assert __debug__
    picks={}
    for path in sorted(P('index').glob('*.json')):
        t=json.loads(path.read_bytes())
        case=path.stem
        fam=t['meta']['family']
        for idx,(r,q) in enumerate(zip(t['items'],json.loads((P('quad-out')/path.name).read_bytes()),strict=True)):
            k=(fam,r['kind'],q['valid'],r['late'])
            dist=abs(D(q['violation'])-D('1e-6'))
            if k not in picks or dist<picks[k][0]:
                picks[k]=(dist,(case,idx,q,r['kind']))
    with ProcessPoolExecutor(12) as pool:
        results=list(pool.map(one,[v[1] for v in picks.values()]))
    P('controls.json').write_text(json.dumps(results))
    print('Single-vector decimal checks:',len(results))

