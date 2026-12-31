"""Remove reserve variables before searching over unit paths.

For each ramp-constrained unit, availability above the minimum (w) must
exceed actual production above minimum (q). There are several upper bounds
w <= H(j), each affine in arc flows and segments. This is equivalent to
q <= H(j) for every j, with an aggregate system reserve inequality for
each combination of upper bounds. Weighted averages of the bounds are also
valid. In particular the root LP multipliers give combinations that are
tight at the relaxed optimum.
"""
from problem import log
from master import diag
import numpy as np
import scipy.sparse as sp
import os
import ctypes as ct

class Projection:
    def __init__(self,B,dual):
        self.B=B
        P,D,U=B.P,B.D,B.U
        T=P.T
        ri=B.ri
        nw=len(ri)
        col=B.nc-nw
        k=B.segs.stop
        self.kk=k+nw
        self.end=self.kk+nw+2*(T-1)*len(B.ramp)+int(U.on[B.ramp].sum())
        end=self.end
        mid=B.A[self.kk:end]
        self.rj=mid[:,B.w].tocsr().indices
        assert len(self.rj)==mid.shape[0] and (mid[:,B.w].data==1).all()
        self.H=-mid[:,:col]
        self.rq=B.q[ri,:col]
        self.times=sp.csr_matrix((np.ones(nw),(ri%T,np.arange(nw))),shape=(T,nw))
        self.other=B.A[T:2*T,:col]
        self.choices=[]
        self.bs=[]
        self.prices=[]
        self.at=[]
        self.ap=[]
        self.extra=set()
        self.rootlines=-dual[B.nbase:]
        self.finite=np.zeros(len(P.c),bool)
        self.high=P.c[U.xind.reshape(-1,4)[ri,0]]>100
        self.add(B.A[:T,:col],B.lower[:T],dual[:T])
        self.add_support(dual,True)
        self.add(B.A[end:B.nbase,:col],B.lower[end:B.nbase],dual[end:B.nbase])

        # Extra reserve cuts for times at which the LP requires all capacity.
        peak=np.where(dual[T:2*T]>1e-6)[0]
        if len(peak):
            t=ri%T
            caps=D.cap[ri].tocoo()
            r,c=caps.row,caps.col
            nextstop=D.z[np.minimum(ri[r]+1,U.w.size-1),c].A1
            dlim=np.c_[U.rd,np.full(P.G,np.inf)].ravel()[ri]
            ulim=np.c_[U.ru0,U.ru].ravel()[ri]
            vcap=np.minimum(caps.data,np.where(nextstop>0,dlim[r],np.inf))
            vcap=np.minimum(vcap,np.where(t[r]==0,ulim[r],np.inf))
            def sparse_cap(val):
                return sp.csr_matrix((val,(r,c)),shape=(nw,col))
            cap0=sparse_cap(vcap)
            cap1=sparse_cap(np.minimum(vcap,ulim[r]))
            cap2=sparse_cap(np.minimum(vcap,dlim[r]))
            h1=cap1+diag(1.*(t>0))@self.rq[np.maximum(0,np.arange(nw)-1)]
            h2=cap2+diag(1.*(t<T-1))@self.rq[np.minimum(nw-1,np.arange(nw)+1)]
            weight=np.where(t==0,0.,np.where(t==T-1,1.,0.5))
            cheap=~self.high
            reserve=diag(self.high*weight)@h1+diag(self.high*(1.-weight))@h2
            for mat in (cap0,h1,h2):
                alt=diag(cheap*1.)@mat+reserve
                self.add((self.other+self.times@alt)[peak],B.lower[T+peak],times=peak)
            eidx=np.where((dual[T:2*T][t]>1e-6)&cheap)[0]
            self.add((h1-self.rq)[eidx],np.zeros(len(eidx)))
            self.add((h2-self.rq)[eidx],np.zeros(len(eidx)))

    def add(self,A,b,y=None,times=None):
        if not len(b):return
        if times is not None:
            start=sum(map(len,self.bs))
            self.at.extend(times)
            self.ap.extend(range(start,start+len(times)))
        self.choices.append(A)
        self.bs.append(b)
        self.prices.append(np.zeros(len(b)) if y is None else y)

    def add_support(self,dual,root=False):
        B=self.B
        P=B.P
        T=P.T
        ri=B.ri
        nw=len(ri)
        rj=self.rj
        mu=np.maximum(0,-dual[self.kk:self.end])
        mass=np.bincount(rj,mu,minlength=nw)
        beta=np.maximum(0,mass-dual[T:2*T][ri%T])
        frac=mu/np.maximum(1e-12,mass[rj])
        idle=mass<1e-9
        default=np.arange(nw)
        if root:
            prev=nw+np.arange(len(B.ramp)*(T-1))
            default[rj[prev]]=np.where(self.high[rj[prev]],prev,default[rj[prev]])
        frac[default[idle]]=1.
        counts=sp.csr_matrix((frac,(rj,np.arange(len(rj)))),shape=(nw,len(rj)))
        natural=counts@self.H
        tr=self.other+self.times@natural
        if root:
            self.add(tr,B.lower[T:2*T],dual[T:2*T],np.arange(T))
        else:
            for t in np.where(dual[T:2*T]>1e-7)[0]:
                row=tr.getrow(t)
                key=(t,row.indices.tobytes(),np.round(row.data,8).tobytes())
                if key not in self.extra:
                    self.extra.add(key)
                    self.add(row,B.lower[T+t:T+t+1],times=[t])
        active=np.where((beta[rj]>1e-7)&(frac>1e-9)&(np.arange(len(rj))>=nw))[0]
        active=np.array([j for j in active if j not in self.extra],dtype=int)
        self.extra.update(active)
        amin=self.H[active]-self.rq[rj[active]]
        val=beta[rj[active]]*frac[active]
        self.add(amin,np.zeros(len(active)),val if root else None)

    def account(self,used):
        # Buses at which the dispatch LP uses load shedding are explicit
        # bounded columns. For the others use a relaxation with no upper
        # limit, keeping only undominated price inequalities.
        self.finite[used]=True

    def demand_matrix(self,m,cols):
        B=self.B
        P=B.P
        times=np.searchsorted(P.d[:,0],cols,side='right')-1
        r=np.zeros((m,len(cols)))
        r[times,np.arange(len(cols))]=1.
        for j,t in zip(self.ap,self.at):
            r[j,times==t]=1.
        if B.cutid:r[-len(B.cutid):]=-B.cuts[:,cols].toarray()
        return sp.csc_matrix(r)

    def prices_for_load(self,m):
        B=self.B
        P=B.P
        T=P.T
        k=len(B.cutid)
        arrays=[];costs=[]
        for t in range(T):
            d=P.d[t]
            d=d[(P.ub[d]>0)&~self.finite[d]]
            if not len(d):continue
            flow=-B.cuts[:,d].toarray()
            # Dominance requires identical or smaller shedding cost.
            active=np.where((flow!=0).any(1))[0]
            if np.ptp(P.c[d])>0:keep=np.arange(len(d))
            elif not len(active):keep=[0]
            elif len(active)==1:keep=[flow[active[0]].argmax()]
            else:
                c=flow[active]
                keep=[]
                for j in np.argsort(-c.sum(0)):
                    if not keep or not (c[:,keep]>=c[:,j,None]).all(axis=0).any():
                        keep.append(j)
            r=np.zeros((m,len(keep)))
            r[t]=1.
            r[np.asarray(self.ap)[np.asarray(self.at)==t]]=1.
            if k:r[-k:]=flow[:,keep]
            arrays.append(r)
            costs.append(P.c[d[keep]])
        if k:
            oo=np.unique(B.net.oi[B.cutid])
            ocols=P.o.ravel()[oo]
            r=np.zeros((m,len(oo)))
            r[-k:]=-B.cuts[:,ocols].toarray()
            arrays.append(r)
            costs.append(P.c[ocols])
        if not arrays:return np.zeros((m,0)),np.empty(0)
        return np.hstack(arrays),np.concatenate(costs)

    def model(self):
        B=self.B
        P=B.P
        D=B.D
        n=D.n
        T=P.T
        col=B.nc-len(B.w)
        A=sp.vstack(self.choices+[-B.A[B.nbase:,:col]],format='csr')
        y=np.concatenate(self.prices+[self.rootlines,np.zeros(len(B.cutid)-len(self.rootlines))])
        b=np.concatenate(self.bs+[-B.upper[B.nbase:]])
        m=len(y)
        E=np.eye(m)
        Tload,cload=self.prices_for_load(m)
        R=sp.csc_matrix(np.c_[-E[:,T:],Tload,E,-E[:,:T]])
        rc=np.r_[np.zeros(m-T),cload,np.full(m+T,20000.)]
        y[T:]=np.maximum(y[T:],0.)
        if (Tload.T@y-cload).max(initial=0)>1e-7:
            y*=min(1.,np.min(cload/np.maximum(1e-8,Tload.T@y)))
        sign=B.c[:col]-A.T@y
        cost=sign[:n]+B.xlim.T@np.minimum(0,sign[n:])
        # Compute shortest paths from both ends of the graph, and obtain
        # a bound for every arc in every unit's path graph.
        q,value=D.penalty(cost,total=True)
        self.shed=np.flatnonzero(self.finite)
        self.loadmatrix=self.demand_matrix(m,self.shed)
        if len(self.shed):
            value+=P.ub[self.shed]@np.minimum(P.c[self.shed]-self.loadmatrix.T@y,0.)
        return A,y,b,R,rc,q,b@y+value

class Native:
    def __init__(self,proj):
        self.proj=proj
        self.B=B=proj.B
        self.P=P=B.P
        self.D=D=B.D
        self.lib=ct.CDLL(os.path.join(os.path.dirname(__file__),'branch.so'))
        # Forbid a status at (g,t) by removing each arc that assigns it.
        on=np.zeros(D.n,dtype=np.uint64)
        gtime,idx=D.runs[:2]
        np.bitwise_or.at(on,idx,np.left_shift(np.uint64(1),(gtime % P.T).astype(np.uint64)))
        offset=np.arange(D.nv)-D.src[np.searchsorted(D.sink,np.arange(D.nv))]
        tick=np.maximum(0,(offset-1)//3)
        tick[D.sink]=P.T
        mask=(np.uint64(1)<<tick.astype(np.uint64))-np.uint64(1)
        extent=mask[D.head]^mask[D.tail]
        assert not (on&~extent).any()
        self.on=on
        self.off=extent&~on

    def build(self,thresh,incumbent,allowed=None):
        B=self.B
        P,D=self.P,self.D
        A,y,b,R,rc,q,bound=self.proj.model()
        gap=max(0.,incumbent-bound)
        limit=min(gap+0.05,thresh)
        take=q<=limit
        if allowed is not None:take&=allowed
        a=D.order[take[D.order]]
        group=D.group[a]
        # Upper bounds identical for all paths can be handled independently
        # of the generator decisions in the dual simplex ratio test.
        lim=B.xlim[:,a]
        xs=np.where(np.diff(lim.indptr)>0)[0]
        cover=np.zeros((P.G,P.T),int)
        times=np.arange(P.T,dtype=np.uint64)
        np.add.at(cover,group,(((self.on[a]|self.off[a])[:,None]>>times)&1).astype(int))
        nonzeros=np.diff(lim.indptr)
        xl=lim.max(axis=1).toarray().ravel()
        common=((nonzeros==cover.ravel()[B.xg]) & (nonzeros>0))
        common&=(abs(lim@np.ones(len(a))-xl*nonzeros)<1e-8)
        lo=xl*common
        w=B.x[xs]
        lim=(diag(1.*~common[xs])@lim[xs,:]).tocsc()
        lim.eliminate_zeros()
        Apr=A[:,np.r_[a,w]].tocsc()
        cost=B.c[np.r_[a,w]]
        shed=self.proj.shed
        caps=lo[xs]
        if len(shed):
            Apr=sp.hstack((Apr,self.proj.loadmatrix),format='csc')
            cost=np.r_[cost,P.c[shed]]
            caps=np.r_[caps,P.ub[shed]]
        d=[np.array((P.G,P.T,D.nv,len(y),len(a),len(caps),len(rc)),np.int32),
           D.src,D.sink,D.tail[a],D.head[a],group,self.on[a],self.off[a],a,
           cost,Apr.indptr,Apr.indices,Apr.data,lim.indptr,lim.indices,lim.data,caps,
           y,b,rc,R.indptr,R.indices,R.data]
        self.bound=bound
        self.limit=limit
        log('branch model',len(a),'arcs',len(y),'prices, bound',round(bound,4),'threshold',round(limit,2))
        return [np.ascontiguousarray(x,dtype='d' if x.dtype.kind=='f' else 'Q' if x.dtype==np.uint64 else 'i') for x in d]

    def search(self,threshold,incumbent,limit,strong=1,allowed=None):
        data=self.build(threshold,incumbent,allowed)
        args=(ct.c_void_p*len(data))(*(x.ctypes.data for x in data))
        sol=np.zeros(self.D.n,np.int32)
        stats=np.zeros(4)
        status=self.lib.solve_tree(args,ct.c_double(limit),ct.c_double(incumbent),ct.c_int(strong),
            ct.c_void_p(sol.ctypes.data),ct.c_void_p(stats.ctypes.data))
        complete=(status==1)
        log('search',round(stats[0],4),int(stats[1]),'nodes',int(stats[2]),'pivots',complete)
        return sol if sol.any() else None,stats[0],complete
