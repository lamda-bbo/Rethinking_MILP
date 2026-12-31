"""Decimal substitution with an MPS parsed once per batch. No floating-point input conversion."""
from decimal import Decimal as D, localcontext, Inexact
import json
from pathlib import Path as P

def unique(pairs):
    d=dict(pairs)
    if len(d)!=len(pairs):raise ValueError("duplicate key")
    return d

def calculate(model,files):
    assert __debug__
    with localcontext() as ctx:
        ctx.prec=120
        ctx.traps[Inexact]=True
        zero=D(0)
        col={};integer=set();lo={};hi={};rows={};sense=[];rhs=[]
        is_int=False
        end=False
        obj=None
        with P(model).open('rb') as stream:
            for line in stream:
                if line.startswith(b'*') or not line.strip():continue
                p=line.split()
                if not line[:1].isspace():
                    part=p[0]
                    if part==b'ENDATA':
                        end=True
                        break
                    assert part in (b'NAME',b'ROWS',b'COLUMNS',b'RHS',b'BOUNDS')
                elif part==b'ROWS':
                    s,r=p
                    assert r not in rows and s in (b'N',b'L',b'G',b'E')
                    if s==b'N':
                        assert obj is None
                        obj=len(rows)
                    rows[r]=len(rows)
                    sense.append(s);rhs.append(zero)
                elif part in (b'COLUMNS',b'RHS'):
                    assert len(p) in (3,5)
                    if p[1]==b"'MARKER'":
                        assert p[2] in (b"'INTORG'",b"'INTEND'")
                        is_int=p[2]==b"'INTORG'"
                        continue
                    if part==b'COLUMNS':
                        k=p[0].decode()
                        if is_int:integer.add(k)
                        entries=col.setdefault(k,[])
                        for j in range(1,len(p),2):
                            entries.append((rows[p[j]],D(p[j+1].decode())))
                    else:
                        for j in range(1,len(p),2):rhs[rows[p[j]]]-=D(p[j+1].decode())
                elif part==b'BOUNDS':
                    kind=p[0];k=p[2].decode()
                    assert k in col
                    if kind==b'BV':
                        integer.add(k)
                        lo[k]=max(zero,lo.get(k,zero))
                        hi[k]=min(D(1),hi.get(k,D(1)))
                    elif kind==b'FR':
                        assert k not in lo and k not in hi
                        lo[k]=D('-Infinity')
                    elif kind==b'FX':lo[k]=hi[k]=D(p[3].decode())
                    elif kind==b'LO':lo[k]=D(p[3].decode())
                    elif kind==b'UP':hi[k]=D(p[3].decode())
                    else:raise ValueError(kind)
                else:raise ValueError(part)
        assert end and obj is not None and not is_int
        assert all(hi.get(k,2)<=1 and lo.get(k,zero)>=0 for k in integer)
        must={k for k,v in lo.items() if v>0}|{k for k,v in hi.items() if v<0}
        del rows
        output=[]
        for file in files:
            x=json.loads(file.read_bytes(),parse_float=D,parse_int=D,object_pairs_hook=unique)
            assert isinstance(x,dict)
            act=rhs.copy()
            bv=iv=rv=zero
            for k in must:x.setdefault(k,zero)
            for k,v in x.items():
                assert type(v) is D and v.is_finite() and abs(v)<=D('1e15')
                bv=max(bv,lo.get(k,zero)-v)
                if k in hi:bv=max(bv,v-hi[k])
                if k in integer:iv=max(iv,abs(v-v.to_integral_value()))
                if not v:
                    assert k in col
                    continue
                for j,c in col[k]:act[j]+=c*v
            for s,v in zip(sense,act):
                if not v or s==b'N':continue
                z=v if s==b'L' else -v if s==b'G' else abs(v)
                if z>rv:rv=z
            violation=max(rv,bv,iv)
            output.append(dict(row=str(rv),bound=str(bv),integer=str(iv),objective=str(act[obj]),
                               violation=str(violation),valid=violation<=D('1e-6')))
        return output

