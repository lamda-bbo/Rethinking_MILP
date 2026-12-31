"""Exact decimal substitution for the plain linear MPS subset used by the test archive."""
from decimal import Decimal as D, localcontext, Inexact
import json

# Diagnostic only. MPS input must already have passed validate128's subset checks.
def unique(pairs):
    obj = dict(pairs)
    if len(obj) != len(pairs):
        raise ValueError("Duplicate variable name")
    return obj


from pathlib import Path

def check(mps, solution):
    if not __debug__:
        raise RuntimeError("Enable validation assertions")
    with localcontext() as ctx:
        ctx.prec=120
        ctx.traps[Inexact]=True
        x=json.loads(Path(solution).read_bytes(),parse_float=D,parse_int=D,object_pairs_hook=unique)
        if not isinstance(x,dict) or any(type(v) is not D or not v.is_finite() or abs(v)>D('1e15') for v in x.values()):
            raise ValueError("Expected a dictionary of finite numeric values")
        zero=D(0)
        rows={}
        sense={}
        seen=set()
        integer=set()
        lo={}
        hi={}
        is_int=False
        section=None
        obj=None
        end=False
        with Path(mps).open('rb') as file:
            for line in file:
                if line[:1]==b'*' or not line.strip():
                    continue
                p=line.split()
                if not line[:1].isspace():
                    section=p[0]
                    if section==b'ENDATA':
                        end=True
                        break
                    assert section in (b'NAME',b'ROWS',b'COLUMNS',b'RHS',b'BOUNDS')
                    continue
                if section==b'ROWS':
                    s,r=p
                    assert r not in rows and s in (b'N',b'G',b'L',b'E')
                    if s==b'N':
                        assert obj is None
                        obj=r
                    rows[r]=zero
                    sense[r]=s
                elif section in (b'COLUMNS',b'RHS'):
                    assert len(p) in (3,5)
                    if p[1]==b"'MARKER'":
                        assert p[2] in (b"'INTORG'",b"'INTEND'")
                        is_int=p[2]==b"'INTORG'"
                        continue
                    if section==b'COLUMNS':
                        col=p[0].decode()
                        seen.add(col)
                        if is_int:
                            integer.add(col)
                        val=x.get(col,zero)
                    else:
                        val=-1
                    if val:
                        for i in range(1,len(p),2):
                            rows[p[i]]+=D(p[i+1].decode())*val
                elif section==b'BOUNDS':
                    kind=p[0]
                    c=p[2].decode()
                    assert c in seen
                    if kind==b'BV':
                        integer.add(c)
                        lo[c]=max(zero,lo.get(c,zero))
                        hi[c]=min(1,hi.get(c,1))
                    elif kind==b'FR':
                        assert c not in hi and c not in lo
                        lo[c]=D('-Infinity')
                    elif kind==b'FX':
                        lo[c]=hi[c]=D(p[3].decode())
                    elif kind==b'LO':
                        lo[c]=D(p[3].decode())
                    elif kind==b'UP':
                        hi[c]=D(p[3].decode())
                    else:
                        raise ValueError(kind)
                else:
                    raise ValueError(section)
        assert obj is not None and end and not x.keys()-seen and not is_int
        assert all(hi.get(k,2)<=1 and lo.get(k,zero)>=0 for k in integer)
        cost=rows.pop(obj)
        rv=bv=iv=zero
        for k,v in rows.items():
            s=sense[k]
            rv=max(rv,v if s==b'L' else -v if s==b'G' else abs(v))
        for k in seen:
            v=x.get(k,zero)
            bv=max(bv,lo.get(k,zero)-v)
            if k in hi:
                bv=max(bv,v-hi[k])
            if k in integer:
                iv=max(iv,abs(v-v.to_integral_value()))
        return dict(row=str(rv),bound=str(bv),integer=str(iv),cost=str(cost),valid=max(rv,bv,iv)<=D('1e-6'))

if __name__=='__main__':
    import sys
    print(json.dumps(check(*sys.argv[1:])))

