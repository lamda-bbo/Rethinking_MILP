import numpy as np
import scipy.sparse as sp
from problem import log

class Paths:
    """A unit flow for each generator. Off-interval arcs end at startups.
    The arcs for online hours distinguish starting and stopping limits."""
    def __init__(self,P,U):
        self.P,self.U=P,U
        G,T=P.G,P.T
        # Pick the cheapest applicable startup category given the preceding stop.
        # A longer outage never gets a cheaper category than a shorter one.
        k=np.full((G,T,T+1),-1,dtype=int)
        if 'k' in P.i:
            M=P.M[P.j['R'],:P.nuc]
            j=P.i['k']
            rows,ix=M[:,j].nonzero()
            limited=P.lower[P.j['R'][rows]]==-np.inf
            # The selector without a recent-stop inequality is available
            # at any start. Recover the other categories from the actual
            # z coefficients in their eligibility rows.
            g,t,level=np.where(U.kind>=0)
            names=U.kind[g,t,level]
            eligible=np.ones(P.nuc,dtype=bool)
            eligible[j[ix[limited]]]=False
            m=eligible[names]
            k[g[m],t[m],:]=names[m,None]
            time_of=np.zeros(P.nuc,dtype=int)
            time_of[names]=t
            r,n=rows[limited],j[ix[limited]]
            i,z=(M[r][:,P.z.ravel()]<0).nonzero()
            dest=(z//T,time_of[n[i]],z%T)
            k[dest]=np.where((k[dest]<0)|(P.c[n[i]]<P.c[k[dest]]),n[i],k[dest])
        tail=[];head=[];group=[]
        source=[];sink=[]
        runs=[];starts=[];stops=[];ks=[]
        last=-1
        for g in range(G):
            src=last+1
            locked=U.lock[g]
            last=src+1 if locked else src+3*T+1
            source.append(src); sink.append(last)
            def arc(i,j,first=None,end=None,new=False,stop=None,start=None,cold=T):
                a=len(tail)
                tail.append(i);head.append(j);group.append(g)
                if start is not None:
                    kid=k[g,start,cold]
                    if kid>=0:ks.append((kid,a))
                if stop is not None:stops.append((g*T+stop,a))
                if new:starts.append((g*T+first,a))
                if first is not None:
                    for t in range(first,end):
                        runs.append((g*T+t,a,(t==first and new),stop==t+1))
            if locked:
                if U.on[g]:
                    arc(src,last,0,T)
                else:
                    arc(src,last)
                    if U.pmax[g].max()>0:
                        for t in range(T):
                            if U.ub[P.y[g,t]]:
                                arc(src,last,t,T,True,start=t)
                continue
            off=np.arange(src+1,last,3)
            new=off+1
            cont=off+2
            if U.on[g]:
                arc(src,cont[0])
                if U.ub[P.z[g,0]]:arc(src,off[0],stop=0)
            else:
                arc(src,last)
                for t in range(T):
                    if U.ub[P.y[g,t]]:arc(src,new[t],start=t)
            for t in range(T):
                arc(off[t],last)
                for j in range(t+U.dt[g],T):
                    if U.ub[P.y[g,j]]:
                        arc(off[t],new[j],start=j,cold=t)
                j=min(T,t+max(1,U.ut[g]-1))
                arc(new[t],cont[j] if j<T else last,t,j,True)
                arc(cont[t],cont[t+1] if t<T-1 else last,t,t+1)
                if t<T-1 and U.ub[P.z[g,t+1]]:
                    arc(cont[t],off[t+1],t,t+1,stop=t+1)
                    if U.ut[g]==1:
                        arc(new[t],off[t+1],t,t+1,True,t+1)
        self.src=np.array(source)
        self.sink=np.array(sink)
        self.group=np.array(group)
        self.tail=np.array(tail)
        self.head=np.array(head)
        self.order=self.tail.argsort(kind='stable')
        self.n=len(tail)
        self.nv=last+1
        self.b=np.zeros(self.nv)
        self.b[self.src]=1
        self.b[self.sink]=-1
        self.flow=sp.csr_matrix((np.repeat([1.,-1.],self.n),(np.r_[self.tail,self.head],
                     np.tile(np.arange(self.n),2))),shape=(self.nv,self.n))
        assert (self.tail<self.head).all()
        def ind(v,nrow=G*T):
            row,col=np.asarray(v,int).reshape(-1,2).T
            return sp.csr_matrix((np.ones(len(row)),(row,col)),shape=(nrow,self.n))
        self.y=ind(starts);self.z=ind(stops)
        self.k=ind(ks,P.nuc)
        gtime,a,ns,sd=np.asarray(runs,int).T
        self.runs=(gtime,a,ns,sd)
        def mat(data):
            m=sp.csr_matrix((data,(gtime,a)),shape=(G*T,self.n))
            m.eliminate_zeros()
            return m
        self.u=mat(np.ones(len(a)))
        self.pmin=mat(U.pmin.ravel()[gtime])
        w=U.w.ravel()[gtime]
        cap=np.where(ns,U.su.ravel()[gtime],w)
        limit=np.where(sd,np.minimum(cap,U.sd.ravel()[gtime]),cap)
        self.cap=mat(cap)
        self.limit=mat(limit)
        self.c=(self.u.T@P.c[P.u.ravel()]+self.y.T@P.c[P.y.ravel()]+
                self.z.T@P.c[P.z.ravel()]+self.k.T@P.c[:P.nuc])
        self.active=self.penalty(np.zeros(self.n))<1
        log('paths',self.n,'arcs,',self.nv,'nodes,',self.active.sum(),'reachable')

    def penalty(self,c,total=False):
        # Cost in excess of the shortest path, conditional on using an arc.
        f=np.full(self.nv,1e30)
        r=f.copy()
        f[self.src]=0.
        r[self.sink]=0.
        tail=self.tail; head=self.head
        for k in self.order:
            i=tail[k]; j=head[k]
            if f[i]+c[k]<f[j]:f[j]=f[i]+c[k]
        for k in self.order[::-1]:
            i=tail[k]; j=head[k]
            if r[j]+c[k]<r[i]:r[i]=r[j]+c[k]
        q=f[tail]+c+r[head]-r[self.src][self.group]
        return (q,r[self.src].sum()) if total else q
