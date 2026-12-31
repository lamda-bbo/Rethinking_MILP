import time
import numpy as np
import scipy.sparse as sp
import highspy as hs
from problem import log,solve_lp

class Search:
    def __init__(self,B,out,deadline):
        self.B=B
        self.P=B.P
        self.D=B.D
        self.net=B.net
        self.out=out
        self.deadline=deadline
        self.best=None
        self.bound=-np.inf
        self.cutmap=set()
        self.dcols=np.empty(0,dtype=int)
        self.ocols=np.empty(0,dtype=int)
        self.pen=None
        self.saturated=np.empty(0,dtype=int)

    def left(self):
        return self.deadline-time.monotonic()-3

    def side(self,dcols,ocols):
        B=self.B
        P=self.P
        k=len(dcols)+len(ocols)
        t=np.searchsorted(P.d[:,0],dcols,side='right')-1
        m=sp.csr_matrix((np.ones(len(t)),(t,np.arange(len(t)))),shape=(P.T,k))
        return sp.vstack((m,m,sp.csr_matrix((B.nbase-2*P.T,k)),B.cuts[:,np.r_[dcols,ocols]]),format='csr')

    def separate(self,x):
        B=self.B
        P=self.P
        paid=x[P.o].ravel()[self.net.oi]
        viol=self.net.evaluate(x)-paid
        ids=[j for j in np.where(viol>1e-7)[0] if j not in self.cutmap]
        if not len(ids):return []
        # At most one new inequality per overloaded line and hour in one pass.
        best={}
        for i in ids:
            o=self.net.oi[i]
            if o not in best or viol[i]>viol[best[o]]:best[o]=i
        ids=list(best.values())
        self.cutmap.update(ids)
        B.addcuts(ids)
        self.ocols=np.unique(P.o.ravel()[self.net.oi[B.cutid]])
        log('new network constraints',len(ids),len(B.cutid),'total')
        return ids

    def root(self):
        P=self.P
        B=self.B
        # Start with shedding at one bus per period. The price of an omitted
        # bus is the sum of the two system multipliers and its congestion rent.
        self.dcols=P.d[np.arange(P.T),P.ub[P.d].argmax(axis=1)]
        js=self.dcols.copy()
        def fresh():
            js=np.r_[self.dcols,self.ocols]
            C=self.side(self.dcols,self.ocols)
            A=sp.hstack([B.A,C],format='csr')
            h=solve_lp(A,B.lower,B.upper,np.r_[B.c,P.c[js]],np.r_[B.lb,P.lb[js]],np.r_[B.ub,P.ub[js]],min(90,self.left()))
            return h,js
        h,js=fresh()
        for i in range(25):
            if h.getModelStatus()==hs.HighsModelStatus.kInfeasible and self.left()>10:
                # A large peak can require more shedding than is available
                # at the starting set of buses, even before congestion.
                all_shed=P.d[P.ub[P.d]>0]
                if len(all_shed)>len(self.dcols):
                    self.dcols=all_shed
                    h,js=fresh()
            if h.getModelStatus()!=hs.HighsModelStatus.kOptimal:
                log('LP',h.getModelStatus())
                return False
            sol=h.getSolution()
            v=np.array(sol.col_value)
            x=B.solution(v[:B.nc])
            x[js]=v[B.nc:]
            self.bound=h.getObjectiveValue()
            log('relaxation',self.bound)
            dual=np.array(sol.row_dual)
            d=P.d.ravel()
            price=np.repeat(dual[:P.T]+dual[P.T:2*P.T],P.d.shape[1])+B.cuts[:,d].T@dual[B.nbase:]
            extra=np.setdiff1d(d[(price>P.c[d]+1e-6)&(P.ub[d]>0)],self.dcols)
            add=self.separate(x)
            if not len(add) and not len(extra):
                self.vroot=v[:B.nc]
                self.saturated=d[(P.ub[d]>0) & (x[d]>1e-8)]
                self.dual=dual
                self.pen=self.D.penalty(np.asarray(sol.col_dual)[B.a])
                self.pen[self.vroot[B.a]>1e-6]=0
                return True
            if self.left()<10:return False
            # Extend the optimal basis with new contingency rows and the
            # associated overload variables for fast LP reoptimization.
            nr=len(add)
            if nr:
                m=sp.hstack((B.A[-nr:],B.cuts[-nr:][:,js]),format='csr')
                h.addRows(nr,B.lower[-nr:],B.upper[-nr:],m.nnz,m.indptr,m.indices,m.data)
            self.dcols=np.r_[self.dcols,extra]
            new_over=np.setdiff1d(self.ocols,js)
            more=np.r_[extra,new_over]
            if len(more):
                m=self.side(extra,new_over).tocsc()
                h.addCols(len(more),P.c[more],P.lb[more],P.ub[more],m.nnz,m.indptr,m.indices,m.data)
                js=np.r_[js,more]
            h.setOptionValue('time_limit',min(100,self.left()))
            h.run()
            if h.getModelStatus()!=hs.HighsModelStatus.kOptimal and self.left()>15:
                h,js=fresh()
        return False

    def dispatch(self,arcs,unrestricted=False):
        """Fix the schedule and solve for continuous variables, adding
        inequalities on the reconstructed flows until all lines are covered."""
        B=self.B
        P=self.P
        arcs=np.rint(arcs)
        if np.max(abs(self.D.flow@arcs-self.D.b))>1e-7:return
        xcap=B.xlim@arcs
        wcap=(self.D.cap@arcs)[B.ri]
        cols=np.r_[B.x[xcap>1e-9],B.w[wcap>1e-9]]
        ub=np.r_[xcap[xcap>1e-9],np.full((wcap>1e-9).sum(),np.inf)]
        v=np.zeros(B.nc)
        v[B.a]=arcs
        ds=self.dcols
        for i in range(10):
            js=np.r_[ds,self.ocols]
            rhs=B.A@v
            idx=np.r_[np.arange(2*P.T),np.arange(B.segs.stop,len(rhs))]
            a=sp.hstack([B.A[idx][:,cols],self.side(ds,self.ocols)[idx]],format='csr')
            cost=np.r_[B.c[cols],P.c[js]]
            h=solve_lp(a,(B.lower-rhs)[idx],(B.upper-rhs)[idx],cost,np.zeros(len(cost)),np.r_[ub,P.ub[js]],min(self.left(),10))
            if h.getModelStatus()!=hs.HighsModelStatus.kOptimal:
                if not unrestricted:
                    unrestricted=True
                    ds=P.d[P.ub[P.d]>0]
                    continue
                log('dispatch status',h.getModelStatus())
                return
            sol=h.getSolution()
            z=np.array(sol.col_value)
            vv=v.copy()
            vv[cols]=z[:len(cols)]
            x=B.solution(vv)
            x[js]=z[len(cols):]
            dual=np.array(sol.row_dual)
            if len(self.separate(x)):continue
            if not unrestricted:
                d=P.d.ravel()
                lam=dual[:P.T]+dual[P.T:2*P.T]
                price=np.repeat(lam,P.d.shape[1])+B.cuts[:,d].T@dual[len(idx)-len(B.cutid):]
                extra=np.setdiff1d(d[(price>P.c[d]+1e-6)&(P.ub[d]>0)],ds)
                if len(extra):
                    ds=np.r_[ds,extra]
                    self.dcols=ds
                    continue
            self.saturated=np.union1d(self.saturated,P.d[x[P.d]>1e-8])
            self.dualfix=np.zeros_like(B.upper)
            self.dualfix[idx]=dual
            if self.out.submit(x):
                self.best=vv
                log('gap above relaxation',self.out.cost-self.bound)
            return float(P.c@x)

    def mip(self,threshold,limit,verbose=False):
        B=self.B
        P=self.P
        use=self.pen<=threshold
        if self.best is not None:use|=self.best[B.a]>.5
        xcap=B.xlim@use.astype(float)
        wcap=(self.D.cap@use.astype(float))[B.ri]
        cols=np.r_[B.a[use],B.x[xcap>1e-9],B.w[wcap>1e-9]]
        js=np.r_[self.dcols,self.ocols]
        a=sp.hstack((B.A[:,cols],self.side(self.dcols,self.ocols)),format='csr')
        keep=(np.diff(a.indptr)>0)|(B.lower>0)|(B.upper<0)
        c=np.r_[B.c[cols],P.c[js]]
        ub=B.ub[cols]
        ub[cols<self.D.n]=1
        integer=np.r_[B.integer[cols],P.integer[js]]
        start=None
        if self.best is not None:start=np.r_[self.best[cols],self.out.best[js]]
        log('mip',threshold,'arcs',use.sum(),'limit',round(limit,1))
        h=solve_lp(a[keep],B.lower[keep],B.upper[keep],c,np.zeros(len(c)),np.r_[ub,P.ub[js]],limit,integer,
                   verbose,start,{'mip_rel_gap':1e-7})
        log('MIP result',h.getModelStatus(),h.getObjectiveValue(),h.getInfo().mip_node_count)
        if h.getInfo().primal_solution_status==2 and self.left()>0:
            arcs=np.zeros(self.D.n)
            arcs[use]=np.asarray(h.getSolution().col_value)[:use.sum()]
            self.dispatch(arcs)

    def run(self):
        if not self.root():
            # If the LP hit its own time or iteration limit, the original
            # path model and the available network cuts still define a MIP.
            self.pen=np.where(self.D.active,0.,np.inf)
            if self.left()>3:
                self.mip(1.,self.left()-1)
            return

        from project import Native,Projection
        proj=Projection(self.B,self.dual)
        proj.account(self.saturated)
        native=Native(proj)
        # Search expanding sets of arcs. A threshold covering the full
        # incumbent gap retains every potentially improving path.
        levels=[(900.,5.),(2300.,18.),(5200.,45.)]
        stalls=0
        repeated=0
        for it in range(20):
            if self.left()<3:break
            allowed=None
            mode=1
            if it<len(levels):
                threshold,lim=levels[it]
            else:
                threshold=1e10
                lim=230.
                if stalls:
                    mode=(-1,2,-2,-3,1)[(stalls-1)%5]
                    if stalls in (1,3) and self.best is not None:
                        # Include the incumbent, relaxed solution, and arcs
                        # whose cost per MW in the relaxation is low.
                        cap=self.B.U.pmax[:,0][self.D.group]
                        allowed=(self.best[self.B.a]>.5)|(self.vroot[self.B.a]>1e-7)
                        allowed|=self.pen < (8.+4.*stalls)*cap+100.
                        lim=35.
                    else:
                        lim=350.
            inc=self.out.cost
            arcs,pred,complete=native.search(threshold,inc,min(self.left()-1,lim),mode,allowed)
            accurate=True
            if arcs is not None and self.left()>0:
                z=self.dispatch(arcs)
                if z is None:
                    accurate=False
                elif abs(z-pred)>.001:
                    log('dispatch change',round(z-pred,5))
                    proj.account(self.saturated)
                    proj.add_support(self.dualfix)
                    accurate=False
            elif arcs is not None:return
            if allowed is None and accurate and complete and threshold>self.out.cost-native.bound+.001:
                if self.out.cost<=pred+.001:
                    log('tree complete')
                    return
            if it==1 and self.best is None and self.left()>5:
                self.mip(1500,min(self.left()-1,20))
            if it>=len(levels):
                if inc<=self.out.cost+.001:
                    stalls+=1
                else:
                    stalls=0
                if not accurate and inc<=self.out.cost+.001:
                    repeated+=1
                else:
                    repeated=0
                if repeated>=3:break
        if self.left()>3:
            self.mip(max(2000,self.out.cost-self.bound),self.left()-1)
