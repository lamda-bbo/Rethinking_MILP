import numpy as np
import scipy.sparse as sp
from problem import log

def diag(v):
    return sp.diags(np.asarray(v).ravel(),format='csr')

def sel(j,n):
    return sp.csr_matrix((np.ones(len(j)),(np.arange(len(j)),j)),shape=(len(j),n))

class Master:
    """Combine the per-unit graphs with continuous dispatch, spinning reserve
    and operating limits. Variables are arc flows, segments and ramp-limited
    available generation above minimum. The other reserve variables project out."""
    def __init__(self,P,U,D,net):
        self.P,self.U,self.D,self.net=P,U,D,net
        G,T=P.u.shape
        W=G*T
        need=((U.w[:,1:]>U.ru+1e-8)|(U.w[:,:-1]>U.rd+1e-8)).any(1)
        need|=(U.w[:,0]>U.ru0+1e-8)|(U.rd0<0)
        self.ramp=np.where(need)[0]
        self.reg=np.where(~need)[0]
        idx=np.arange(W).reshape(G,T)
        ri=idx[need].ravel()
        self.ri=ri
        nr=len(ri)
        self.xid=U.xind[U.xind>=0]
        self.xg=np.broadcast_to(idx[:,:,None],U.xind.shape)[U.xind>=0]
        nx=self.xid.size
        nc=D.n+nx+nr
        self.nc=nc
        ind=np.arange(nc)
        self.a=ind[:D.n]
        self.x=ind[D.n:D.n+nx]
        self.w=ind[D.n+nx:]
        self.c=np.r_[D.c,P.c[self.xid],np.zeros(nr)]
        self.lb=np.zeros(nc)
        self.ub=np.full(nc,np.inf)
        self.integer=np.zeros(nc,np.uint8)
        self.integer[self.a]=1
        def pad(A):return sp.hstack([A,sp.csr_matrix((A.shape[0],nc-D.n))],format='csr')
        self.q=sp.csr_matrix((np.ones(nx),(self.xg,self.x)),shape=(W,nc))
        self.p=pad(D.pmin)+self.q
        self.available=pad(diag(np.repeat(~need,T).astype(float))@D.cap+D.pmin)+sp.csr_matrix((np.ones(nr),(ri,self.w)),shape=(W,nc))
        # Segment upper limits depend on startup and shutdown states. Each
        # status allows an ordered stack of the cheapest segments first.
        gtime,a,_,_=D.runs
        use=(U.xind[:,:,0].ravel()[gtime]>=0)
        xj=U.xind.reshape(W,-1)[gtime[use]]
        width=np.where(xj>=0,P.ub[xj],0.)
        offset=width.cumsum(1)-width
        cap=D.limit[gtime[use],a[use]].A1
        xl=np.clip(cap[:,None]-offset,0,width)
        xm=np.full(P.nuc,-1)
        xm[self.xid]=np.arange(nx)
        cols=np.broadcast_to(a[use,None],xj.shape)
        valid=xj>=0
        self.xlim=sp.csr_matrix((xl[valid],(xm[xj[valid]],cols[valid])),shape=(nx,D.n))
        self.xlim.eliminate_zeros()
        mats=[];lows=[];highs=[]
        def add(A,lb,ub):
            m=A.shape[0]
            mats.append(A)
            lows.append(np.broadcast_to(lb,(m,)))
            highs.append(np.broadcast_to(ub,(m,)))
        timeagg=sp.csr_matrix((np.ones(W),(np.arange(W)%T,np.arange(W))),shape=(T,W))
        self.balance=timeagg@self.p
        self.cap=timeagg@self.available
        self.res=P.lower[:T]
        self.demand=net.demand
        add(self.balance,self.demand,self.demand)
        add(self.cap,self.demand+self.res,np.inf)
        self.flow=slice(2*T,2*T+D.nv)
        add(pad(D.flow),D.b,D.b)
        self.segs=slice(self.flow.stop,self.flow.stop+nx)
        add(sel(self.x,nc)-pad(self.xlim),-np.inf,0.)
        # Ramp restrictions are on above-minimum production with reserve.
        avail=sel(self.w,nc)
        add(self.q[ri]-avail,-np.inf,0.)
        add(avail-pad(D.cap[ri]),-np.inf,0.)
        curr=ri.reshape(-1,T)
        up=curr[:,1:].ravel()
        dn=curr[:,:-1].ravel()
        q=self.q
        u=pad(D.u)
        y=pad(D.y)
        ru=U.ru[need].ravel()
        rd=U.rd[need].ravel()
        # Scale ramp limits with on-status and account for first-period output.
        add((self.available-pad(D.pmin))[up]-q[dn]-diag(ru)@u[up]
             +diag(np.maximum(0,ru-U.su[need,1:].ravel()))@y[up],-np.inf,0.)
        add((self.available-pad(D.pmin))[dn]-q[up]-diag(rd)@u[dn],-np.inf,0.)
        on0=np.where(need & (U.on>0))[0]
        add((self.available-pad(D.pmin))[on0*T]-diag(U.ru0[on0])@u[on0*T],-np.inf,0.)
        add(q[on0*T],-U.rd0[on0],np.inf)
        self.A=sp.vstack(mats,format='csr')
        self.lower=np.concatenate(lows)
        self.upper=np.concatenate(highs)
        self.nbase=len(self.upper)
        self.cutid=[]
        self.cuts=sp.csr_matrix((0,len(P.c)))
        self.cutbound=np.zeros(0)
        log('master',self.A.shape,self.A.nnz,'ramping units',need.sum())

    def addcuts(self,ids):
        B,h=self.net.cuts(ids)
        A=B[:,self.P.p.ravel()]@self.p
        self.A=sp.vstack([self.A,A],format='csr')
        self.lower=np.r_[self.lower,np.full(len(ids),-np.inf)]
        self.upper=np.r_[self.upper,h]
        self.cuts=sp.vstack([self.cuts,B],format='csr')
        self.cutbound=np.r_[self.cutbound,h]
        self.cutid.extend(ids)
        return A,h

    def solution(self,x):
        P=self.P
        D=self.D
        z=np.zeros(len(P.c))
        v=x[self.a]
        z[P.u.ravel()]=D.u@v
        z[P.y.ravel()]=D.y@v
        z[P.z.ravel()]=D.z@v
        z[:P.nuc]+=D.k@v
        z[P.p.ravel()]=self.p@x
        z[P.r.ravel()]=self.available@x-z[P.p.ravel()]
        z[self.xid]=x[self.x]
        return z
