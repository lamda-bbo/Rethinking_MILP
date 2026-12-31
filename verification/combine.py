"""Join four independent checks on archived records, not on distinct numeric values."""
from collections import Counter, defaultdict
from decimal import Decimal as D
from pathlib import Path as P
from hashlib import sha256
import json,csv,math,sys

def load(path):
    return json.loads(P(path).read_bytes())

def main():
    assert __debug__
    dest=P('evidence')
    dest.mkdir(exist_ok=True)
    counts=defaultdict(Counter)
    maxima=defaultdict(dict)
    files=sorted(P('index').glob('*.json'))
    assert len(files)==300
    names=['archive','path','index','offset','case_id','mps_sha256','kind','late','sha','raw_sha','valid',
           'objective','valid64','violation64','objective64','valid128','violation128','objective128',
           'valid_decimal','violation_decimal','objective_decimal','row','bound','integer',
           'valid_gp','status','gp_bound','gp_integrality','native_violation','shift','gp_objective']
    def inc(stat,key,v):
        maxima[stat][key]=max(maxima[stat].get(key,D(0)),abs(D(str(v))))
    with (dest/'records.csv').open('w',newline='') as stream, (dest/'disagreements.csv').open('w',newline='') as bad:
        w=csv.DictWriter(stream,fieldnames=names)
        b=csv.DictWriter(bad,fieldnames=names)
        w.writeheader(); b.writeheader()
        for f in files:
            cid=f.stem
            entry=load(f)
            assert entry['meta']['case_id']==cid
            gp=load('fixed/'+f.name)
            assert gp['case']==cid
            for i,(r,q,d,g) in enumerate(zip(entry['items'],load('quad-out/'+f.name),
                                            load('decimal-out/'+f.name),gp['results'],strict=True)):
                assert i==g['id'] and g['expected']==r['valid']
                assert r['sha']==g['sha']==d['sha']==q['sha']
                assert g['status'] in (2,3), (cid,i,g['status'])
                pinned=(g['status']==2 and max(g['bound'],g['integrality'],g['shift'],g['native_violation'])<=1e-6)
                assert pinned==g['ok']
                exact=D(d['violation'])
                assert (exact<=D('1e-6'))==d['valid']
                assert (g['violation64']<=1e-6)==g['valid64']
                assert (D(q['violation'])<=D('1e-6'))==q['valid']
                methods={'primary':g['valid64'],'binary128':q['valid'],'decimal':d['valid'],'bound_fixing':pinned}
                x=dict(r,case_id=cid,mps_sha256=entry['meta']['mps_sha256'],
                       valid64=g['valid64'],violation64=g['violation64'],objective64=g['objective64'],
                       valid128=q['valid'],violation128=q['violation'],objective128=q['objective'],
                       valid_decimal=d['valid'],violation_decimal=d['violation'],objective_decimal=d['objective'],
                       row=d['row'],bound=d['bound'],integer=d['integer'],valid_gp=pinned,status=g['status'],
                       gp_bound=g['bound'],gp_integrality=g['integrality'],native_violation=g.get('native_violation'),
                       shift=g.get('shift'),gp_objective=g.get('objective'))
                w.writerow(x)
                differs=len(set([*methods.values(),r['valid']]))>1
                if differs:b.writerow(x)
                for stat in [r['kind'],'all','final' if r['kind'].endswith('_final') else 'intermediate']:
                    c=counts[stat]
                    c['records']+=1
                    c['late']+=r['late']
                    c['late_invalid']+=r['late'] and not d['valid']
                    c['archive_disagreements']+=r['valid']!=g['valid64']
                    c['any_disagreement']+=differs
                    for name,ok in methods.items():
                        c[name+'_pass']+=ok
                        c[name+'_mismatch']+=ok!=g['valid64']
                    inc(stat,'abs_cost64_decimal',D(str(g['objective64']))-D(d['objective']))
                    inc(stat,'abs_cost128_decimal',D(q['objective'])-D(d['objective']))
                    inc(stat,'abs_violation64_decimal',D(str(g['violation64']))-exact)
                    if d['valid']:inc(stat,'max_pass_violation',exact)
                    if r['objective'] not in ('',None):
                        c['cost_mismatch']+=not math.isclose(g['objective64'],float(r['objective']),rel_tol=1e-10,abs_tol=1e-6)
    controls=load('controls.json')
    for r in controls:
        other=load('decimal-out/'+r['case']+'.json')[r['idx']]
        assert other['valid']==r['valid']
        for key in ('bound','integer','row','cost'):
            assert D(other['objective' if key=='cost' else key])==D(r[key])
    print('original decimal cross-check',len(controls))
    expected=load('prepared')
    assert {k:counts[k]['records'] for k in expected}==expected
    with (dest/'summary.csv').open('w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=['category',*counts['all'].keys(),*maxima['all'].keys()])
        writer.writeheader()
        for k in ('agent_final','solver_final','hour_final','final','solver_candidate','hour_candidate','intermediate','all'):
            writer.writerow(dict(category=k,**counts[k],**maxima[k]))
    for k in ('final','intermediate','all'):print(k,dict(counts[k]))
    # A disagreement is an audit finding. Keep discrepancies and validate the export.
    with (dest/'disagreements.csv').open(newline='') as stream:
        flagged=list(csv.DictReader(stream))
    assert len(flagged)==counts['all']['any_disagreement']
    for key,field in [('binary128','valid128'),('decimal','valid_decimal'),('bound_fixing','valid_gp')]:
        assert sum(r['valid64']!=r[field] for r in flagged)==counts['all'][key+'_mismatch']
    assert counts['all']['cost_mismatch']==0

if __name__=='__main__':
    from decimal import getcontext
    getcontext().prec=120
    main()

