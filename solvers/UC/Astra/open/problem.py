import os
import ctypes as ct
import time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as la
import highspy as hs

start=time.monotonic()
def elapsed():
    return time.monotonic()-start
def log(*args):
    print(f"{elapsed():8.3f}",*args,flush=True)

def read(path):
    lib=ct.CDLL(os.path.join(os.path.dirname(__file__),'read.so'))
    lib.read_mps.restype=ct.c_void_p
    data=(ct.c_void_p*11)()
    sizes=(ct.c_int*3)()
    ptr=lib.read_mps(os.fsencode(path),data,sizes)
    if not ptr:
        raise RuntimeError('MPS read failed')
    n,m,nz=sizes
    def ar(i,k):
        typ=ct.c_int if i in (3,6,7) else ct.c_double
        return np.ctypeslib.as_array((typ*k).from_address(data[i])).copy()
    names=ct.string_at(data[9]).decode().splitlines()
    rows=np.frombuffer(ct.string_at(data[10]),dtype='S1').view(np.uint8)
    mat=sp.csc_matrix((ar(8,nz),ar(7,nz),ar(6,n+1)),shape=(m,n)).tocsr()
    result=names,rows,ar(0,n),ar(1,n),ar(2,n),ar(3,n),ar(4,m),ar(5,m),mat
    lib.release_mps(ct.c_void_p(ptr))
    return result

class Instance:
    def __init__(self,path):
        (self.names,self.rows,self.c,self.lb,self.ub,self.integer,
         self.lower,self.upper,self.M)=read(path)
        self.kind=np.fromiter((ord(s[0]) for s in self.names),np.uint8)
        self.i={chr(k):np.flatnonzero(self.kind==k) for k in np.unique(self.kind)}
        self.j={chr(k):np.flatnonzero(self.rows==k) for k in np.unique(self.rows)}
        self.T=1+max(int(self.names[n].split(',')[1][:-1]) for n in self.i['u'])
        self.G=len(self.i['u'])//self.T
        for k in 'uyzpr':
            setattr(self,k,self.i[k].reshape(self.G,self.T))
        for k in 'fod':
            setattr(self,k,self.i[k].reshape(self.T,-1))
        self.nuc=self.f[0,0]
        log('read',self.G,self.T,self.M.shape,self.M.nnz)

class Network:
    """Eliminate flows using all cycle equations and all but one bus balance.
    Factor each distinct system once. Use transpose solves to get line cuts."""
    def __init__(self,P):
        self.P=P
        T=P.T
        B=P.j['b'].reshape(T,-1)
        V=P.j['v'].reshape(T,-1)
        F=P.f
        self.nb=B.shape[1]
        self.nf=F.shape[1]
        self.H=P.M[np.c_[B[:,1:],V].ravel()]
        self.rhs=P.upper[np.c_[B[:,1:],V]]
        self.L=P.M[P.j['l']]
        self.bound=P.upper[P.j['l']]
        self.N=self.L[:,F.ravel()].tocsr()
        L_o=self.L[:,P.o.ravel()].tocsr()
        assert (np.diff(L_o.indptr)==1).all() and (L_o.data==-1).all()
        self.oi=L_o.indices
        self.bus=P.M[B.ravel()]
        self.balance=-sp.kron(sp.eye(T),np.ones((1,self.nb)),format='csr') @ self.bus
        self.demand=-P.upper[B].sum(1)
        self.factors=[]
        self.hinj=self.H.copy()
        self.hinj.data[np.isin(self.hinj.indices,F)]=0
        self.hinj.eliminate_zeros()
        for t in range(T):
            A=self.H[t*self.nf:(t+1)*self.nf][:,F[t]].tocsc()
            if t==0 or (A!=prev).nnz:
                lu=la.splu(A)
                prev=A
            self.factors.append(lu)
        log('network',self.nb,self.nf,self.N.shape,len({id(f) for f in self.factors}),'loads',self.demand.min(),self.demand.max())
    def evaluate(self,x):
        P=self.P
        inj=self.rhs-(self.hinj@x).reshape(self.rhs.shape)
        flows=np.array([lu.solve(rhs) for lu,rhs in zip(self.factors,inj)])
        x[P.f]=flows
        violations=self.N@flows.ravel()-self.bound
        overload=np.zeros(x[P.o].size)
        np.maximum.at(overload,self.oi,violations)
        x[P.o]=overload.reshape(P.o.shape)
        return violations
    def cuts(self,ids):
        P=self.P
        rows=[]; bounds=[]
        for i in ids:
            branch=self.N.indices[self.N.indptr[i]:self.N.indptr[i+1]]
            t=branch[0]//self.nf
            b=np.zeros(self.nf)
            b[branch%self.nf]=self.N.data[self.N.indptr[i]:self.N.indptr[i+1]]
            w=self.factors[t].solve(b,trans='T')
            bounds.append(self.bound[i]-w@self.rhs[t])
            H=self.hinj[t*self.nf:(t+1)*self.nf]
            row=-(sp.csr_matrix(w[None,:]) @ H)
            row.data[abs(row.data)<1e-12]=0
            row.eliminate_zeros()
            rows.append(row)
        o=sp.csr_matrix((-np.ones(len(ids)),(np.arange(len(ids)),P.o.ravel()[self.oi[ids]])),shape=(len(ids),P.c.size))
        return sp.vstack(rows)+o,np.array(bounds)

def solve_lp(A,lower,upper,c,lb,ub,limit,integer=None,verbose=False,startsol=None,options=None):
    A=A.tocsr()
    model=hs.Highs()
    model.setOptionValue('output_flag',verbose)
    model.setOptionValue('threads',1)
    model.setOptionValue('time_limit',max(.01,limit))
    model.setOptionValue('mip_feasibility_tolerance',1e-7)
    model.setOptionValue('primal_feasibility_tolerance',1e-8)
    for k,v in (options or {}).items():model.setOptionValue(k,v)
    model.addVars(c.size,lb,ub)
    ids=np.arange(c.size,dtype=np.int32)
    model.changeColsCost(c.size,ids,c)
    if integer is not None:
        j=ids[integer>0]
        model.changeColsIntegrality(len(j),j,integer[j].astype(np.uint8))
    model.addRows(A.shape[0],lower,upper,A.nnz,A.indptr,A.indices,A.data)
    if startsol is not None:
        model.setSolution(c.size,ids,startsol)
    model.run()
    return model

def initial(P,net):
    # Keep the initial statuses and dispatch for demand and reserve.
    n=P.nuc
    ids=P.j['R']
    D=P.d.ravel()
    cols=np.r_[np.arange(n),D]
    A=sp.vstack([P.M[ids],net.balance])[:,cols]
    b=np.r_[P.upper[ids],net.demand]
    a=np.r_[P.lower[ids],net.demand]
    ub=P.ub[cols]
    ub[P.y]=ub[P.z]=0
    model=solve_lp(A,a,b,P.c[cols],P.lb[cols],ub,12)
    sol=model.getSolution()
    if sol.value_valid and model.getInfo().primal_solution_status==2:
        x=np.zeros_like(P.c)
        x[cols]=sol.col_value
        return x
    log('initial',model.getModelStatus())
    # A deep demand trough may require plants to shut down. Find a
    # schedule allowing stops in the first few periods, checking all unit
    # inequalities including the initial and shutdown ramp limits.
    early=P.z[:,:3].ravel()
    ub[early]=P.ub[early]
    integer=np.zeros(len(cols),np.uint8)
    integer[early]=P.integer[early]
    model=solve_lp(A,a,b,np.zeros(len(cols)),P.lb[cols],ub,8,integer,
                   options={'mip_max_improving_sols':1})
    if model.getInfo().primal_solution_status==2:
        x=np.zeros_like(P.c)
        x[cols]=model.getSolution().col_value
        return x
    log('early shutdown',model.getModelStatus())
