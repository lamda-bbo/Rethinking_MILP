#pragma once
#include "model.h"

// Factor a symmetric quasi-definite system, storing L below the diagonal
// and reciprocals of D on it. Leading block is negative definite.
struct DenseSystem {
    int n;
    Vec a;
    DenseSystem(int n):n(n),a(n*n){}
    double& at(int i,int j) {return a[i*n+j];}
    // Form four LDL columns at a time, then update the remaining
    // triangle in one pass. Unscaled columns go above the diagonal.
    void factor(){
        for(int k=0;k<n;k+=4){
            int stop=min(k+4,n);
            for(int t=k;t<stop;t++){
                double *u=&at(t,0);
                u[t]=1/u[t];
                for(int i=t+1;i<n;i++){
                    double *v=&at(i,0);
                    u[i]=v[t];
                    double b=v[t]*u[t];
                    for(int j=t+1;j<stop && j<=i;j++) v[j]-=b*u[j];
                    v[t]=b;
                }
            }
            if(stop>=n)break;
            const double *u=&at(k,0);
            for(int i=stop;i<n;i++){
                double * __restrict v=&at(i,0);
                double a=v[k],b=v[k+1],c=v[k+2],d=v[k+3];
                for(int j=stop;j<=min(n-1,i|3);j++) {
                    double z=v[j]-a*u[j];
                    z-=b*u[j+n];
                    z-=c*u[j+2*n];
                    v[j]=z-d*u[j+3*n];
                }
            }
        }
    }
    void solve(Vec &b){
        for(int i=0;i<n;i++){
            double v=b[i];
            double tmp=0;
            #pragma omp simd reduction(+:tmp)
            for(int j=0;j<i;j++)tmp+=at(i,j)*b[j];
            v-=tmp;
            b[i]=v;
        }
        for(int i=0;i<n;i++) b[i]*=at(i,i);
        for(int i=n-1;i>=0;i--){
            for(int j=0;j<i;j++) b[j]-=at(i,j)*b[i];
        }
    }
};

// Continuous relaxation for fixed-on, fixed-off and undecided workers.
// For each workload i put t_i = sum(x_ij) - demand_i. All its failure
// inequalities reduce to x_ij <= t_i. For worker j we use the stronger
// capacity bound sum(x_ij) <= cap_j y_j and allow 0 <= y_j <= 1.
// If j is off, the other k-1 workers cover demand after losing one
// of them, so (k-2)t_i >= demand_i. Thus the valid linear inequality
// x_ij + (1-y_j) L_ij <= t_i with L_ij = demand_i / (k-2).
//
// s and r are slacks for edge and worker capacity, u = 1-y. The dual
// prices are b and q for the two capacities, p for demand, a for x>=0,
// and Y and U for worker lower/upper bounds. Use a primal-dual path
// following method, with predictor and corrector sharing one factor.
struct Interior {
    const Model &M;
    int m,n,l;
    struct Point {
        Vec x,s,r,t,a,b,q,p,y,u,Y,U;
        Point(int m,int n,int l):
            x(l),s(l),r(n),t(m),a(l),b(l),q(n),p(m),y(n),u(n),Y(n),U(n){}
    } z,d;
    DenseSystem sys;
    Vec w, credit, rate, h, v, B, g, hx, err, b0, q0, rhs, L, av, gd, gy, y0;
    Ints open, act, freeW;
    double fixed=0;
    double mu=0, infeas=0, gap=1e30, obj=0, dual=0;
    int count=0;
    Interior(const Model& M, const Ints &status, const Vec &refund={}):
        M(M),m(M.m),n(M.n),l(M.edges.size()),z(m,n,l),d(m,n,l),sys(2*m),
        w(n),credit(n),rate(l),h(l),v(l),B(l),g(n),hx(l),err(l),b0(l),q0(n),rhs(2*m), L(l), av(l), gd(n), gy(n), y0(n) {
        // status -1 is off, 0 free, +1 fixed on
        for(int j=0;j<n;j++){
            if(status[j]<0 || M.workers[j].empty())continue;
            if(!refund.empty())credit[j]=refund[j];
            double net=M.cost[j]-credit[j]*M.cap[j];
            if(status[j]==1) fixed+=net;
            else {
                w[j]=max(1e-11,net);
                freeW.push_back(j);
            }
            z.y[j]=status[j]==1?1.:0.85;
            z.u[j]=1-z.y[j];
            z.Y[j]=0.15;
            z.U[j]=0.35;
            open.push_back(j);
            z.r[j]=M.cap[j]*0.2;
            z.q[j]=4;
            for(int e=M.workers[j][0], end=M.workers[j].back(); e<=end; e++){
                act.push_back(e); rate[e]=credit[j];
                z.x[e]=M.cap[j]*0.8/M.workers[j].size();
                z.a[e]=1; z.b[e]=0.1;
            }
        }
        for(int i=0;i<m;i++){
            z.p[i]=4; z.t[i]=0.25;
            for(int e:M.jobs[i]) z.s[e]=max(0.05,z.t[i]-z.x[e]);
        }
        for(int i=0;i<m;i++){
            int k=0;
            for(int e:M.jobs[i]) k+=(status[M.edges[e].j]>=0);
            for(int e:M.jobs[i]) if(!status[M.edges[e].j]){
                L[e]=M.demand[i]/max(1,k-2);
            }
        }
        count=2*act.size()+open.size()+2*freeW.size();
    }

    void residuals() {
        obj=dual=fixed;
        gap=0; infeas=0;
        for(int i=0;i<m;i++) dual+=M.demand[i]*z.p[i];
        for(int j:open){
            double res=w[j]-M.cap[j]*z.q[j]-z.Y[j]+z.U[j];
            if(!w[j]) dual-=M.cap[j]*z.q[j];
            else {
                dual-=z.U[j]; obj+=w[j]*z.y[j];
                gap+=z.Y[j]*z.y[j]+z.U[j]*z.u[j];
            }
            gap+=z.r[j]*z.q[j];
            double R=z.r[j]-M.cap[j]*z.y[j];
            for(int e=M.workers[j][0], end=M.workers[j].back(); e<=end; e++){
                int i=M.edges[e].i;
                R+=z.x[e];
                obj+=rate[e]*z.x[e]; res-=L[e]*z.b[e]; dual+=L[e]*z.b[e];
                gap+=z.x[e]*z.a[e]+z.s[e]*z.b[e];
                infeas=max(infeas,abs(z.x[e]+z.s[e]-z.t[i]+L[e]*z.u[j]));
                infeas=max(infeas,abs(rate[e]+z.q[j]+z.b[e]-z.a[e]-z.p[i]));
            }
            if(w[j]) infeas=max(infeas,abs(res));
            infeas=max(infeas,abs(R));
        }
        for(int i=0;i<m;i++){
            double R=-M.demand[i]-z.t[i], S=-z.p[i];
            for(int e:M.jobs[i]){
                R+=z.x[e]; S+=z.b[e];
            }
            infeas=max({infeas,abs(R),abs(S)});
        }
        mu=gap/count;
    }

    // Eliminate worker prices and all edge variables from the Newton
    // equations. Each worker gives a low-rank update on just its jobs.
    // With A=a/x, B=b/s, h=1/(A+B) and v=hB, the edge step is
    //   dx = h (dp - dq) + v (dt + L dy) + residual.
    // Eliminating dq,dy is a two by two solve with coefficients
    //   [ G   F ]    G = r/q + sum h,  F = cap - sum L v
    //   [ F  -D ]    D = Y/y + U/u + sum L^2 A v.
    // When activation is fixed, only the first row is needed.
    void assemble() {
        fill(sys.a.begin(),sys.a.end(),0);
        for(int i=0;i<m;i++){
            sys.at(i+m,i)=-1;
            sys.at(i,i)=-1e-10;
            sys.at(m+i,m+i)=1e-10;
        }
        for(int j:open){
            const Ints &E=M.workers[j];
            double G=z.r[j]/z.q[j], F=M.cap[j];
            double D=w[j]?(z.Y[j]/z.y[j]+z.U[j]/z.u[j]):0;
            for(int e=E[0]; e<=E.back(); e++){
                int i=M.edges[e].i;
                double A=z.a[e]/z.x[e];
                B[e]=z.b[e]/z.s[e];
                h[e]=1/(A+B[e]);
                v[e]=h[e]*B[e];
                G+=h[e];
                av[e]=A*v[e];
                F-=v[e]*L[e]; D+=L[e]*L[e]*av[e];
                sys.at(i,i)-=A*v[e];
                sys.at(i+m,i)+=v[e];
                sys.at(i+m,i+m)+=h[e];
            }
            g[j]=1/G;
            if(w[j]){
                double det=G*D+F*F;
                g[j]=D/det; gd[j]=F/det; gy[j]=-G/det;
            }
            for(int e=E[0]; e<=E.back(); e++){
                int i=M.edges[e].i;
                double V=v[e]*g[j]+av[e]*L[e]*gd[j], H=h[e]*g[j]-v[e]*L[e]*gd[j];
                double V2=v[e]*gd[j]+av[e]*L[e]*gy[j], H2=h[e]*gd[j]-v[e]*L[e]*gy[j];
                for(int f=E[0]; f<=E.back(); f++){
                    int k=M.edges[f].i;
                    sys.at(m+i,k)-=H*v[f]+H2*av[f]*L[f];
                    if(k<=i){
                        sys.at(i,k)-=V*v[f]+V2*av[f]*L[f];
                        sys.at(m+i,m+k)-=H*h[f]-H2*v[f]*L[f];
                    }
                }
            }
        }
        sys.factor();
    }
    template<bool correct> void direction(double target) {
        for(int i=0;i<m;i++){
            rhs[i]=z.p[i];
            rhs[i+m]=M.demand[i]+z.t[i];
        }
        for(int j:open){
            double R=M.cap[j]*z.y[j]-z.r[j];
            double Y=w[j]-M.cap[j]*z.q[j];
            if(w[j]){
                d.Y[j]=(correct?(target-d.Y[j]*d.y[j])/z.y[j]:0);
                d.U[j]=(correct?(target-d.U[j]*d.u[j])/z.u[j]:0);
                Y+=d.U[j]-d.Y[j];
            }
            double Q=(correct?(target-d.q[j]*d.r[j])/z.q[j]:0)-z.r[j];
            for(int e=M.workers[j][0], end=M.workers[j].back(); e<=end; e++){
                int i=M.edges[e].i;
                err[e]=z.t[i]-L[e]*z.u[j]-z.s[e]-z.x[e];
                b0[e]=(correct?(target-d.s[e]*d.b[e])/z.s[e]:0)-B[e]*err[e];
                double K=z.p[i]-rate[e]-z.q[j]-b0[e]+(correct?(target-d.x[e]*d.a[e])/z.x[e]:0);
                hx[e]=h[e]*K;
                Y-=L[e]*(b0[e]+v[e]*K);
                R-=z.x[e]; Q+=hx[e];
                rhs[i]-=b0[e]+v[e]*K;
                rhs[i+m]-=z.x[e]+hx[e];
            }
            q0[j]=(Q-R)*g[j]+Y*gd[j];
            y0[j]=(Q-R)*gd[j]+Y*gy[j];
            for(int e=M.workers[j][0], end=M.workers[j].back(); e<=end; e++){
                int i=M.edges[e].i;
                rhs[i]+=v[e]*q0[j]+av[e]*L[e]*y0[j];
                rhs[i+m]+=h[e]*q0[j]-v[e]*L[e]*y0[j];
            }
        }
        sys.solve(rhs);
        for(int i=0;i<m;i++){d.t[i]=rhs[i];d.p[i]=rhs[i+m];}
        for(int j:open){
            double dq=q0[j], dy=y0[j];
            for(int e=M.workers[j][0], end=M.workers[j].back(); e<=end; e++){
                int i=M.edges[e].i;
                double a=h[e]*d.p[i]+v[e]*d.t[i];
                double b=L[e]*(av[e]*d.t[i]-v[e]*d.p[i]);
                dq+=g[j]*a+gd[j]*b;
                dy+=gd[j]*a+gy[j]*b;
            }
            d.q[j]=dq;
            d.y[j]=dy;
            d.u[j]=-dy;
            if(w[j]){
                d.Y[j]-=(1+dy/z.y[j])*z.Y[j];
                d.U[j]-=(1-dy/z.u[j])*z.U[j];
            }
            double R=M.cap[j]*(z.y[j]+dy)-z.r[j];
            for(int e=M.workers[j][0], end=M.workers[j].back(); e<=end; e++){
                int i=M.edges[e].i;
                d.x[e]=hx[e]+h[e]*(d.p[i]-dq)+v[e]*(d.t[i]+L[e]*dy);
                R-=z.x[e]+d.x[e];
                d.s[e]=err[e]+d.t[i]+L[e]*dy-d.x[e];
                d.b[e]=b0[e]-z.b[e]-B[e]*(d.t[i]+L[e]*dy-d.x[e]);
                d.a[e]=rate[e]+z.q[j]+dq+z.b[e]+d.b[e]-z.p[i]-d.p[i]-z.a[e];
            }
            d.r[j]=R;
        }
    }

    pair<double,double> steps(double scale) {
        double u=-scale,vv=-scale;
        for(int e:act){
            if(d.x[e]<u*z.x[e])u=d.x[e]/z.x[e];
            if(d.s[e]<u*z.s[e])u=d.s[e]/z.s[e];
            if(d.a[e]<vv*z.a[e])vv=d.a[e]/z.a[e];
            if(d.b[e]<vv*z.b[e])vv=d.b[e]/z.b[e];
        }
        for(int j:open){
            if(d.r[j]<u*z.r[j])u=d.r[j]/z.r[j];
            if(d.q[j]<vv*z.q[j])vv=d.q[j]/z.q[j];
        }
        for(int j:freeW){
            if(d.y[j]<u*z.y[j])u=d.y[j]/z.y[j];
            if(d.u[j]<u*z.u[j])u=d.u[j]/z.u[j];
            if(d.Y[j]<vv*z.Y[j])vv=d.Y[j]/z.Y[j];
            if(d.U[j]<vv*z.U[j])vv=d.U[j]/z.U[j];
        }
        return {scale/max(scale,-u),scale/max(scale,-vv)};
    }
    // Estimate the next duality gap with an affine step. Use the
    // predicted reduction to center and correct the actual step.
    void iterate() {
        assemble();
        direction<false>(0);
        auto [xstep,ystep]=steps(1);
        double pred=0;
        for(int e:act)
            pred+=(z.x[e]+xstep*d.x[e])*(z.a[e]+ystep*d.a[e])+
                  (z.s[e]+xstep*d.s[e])*(z.b[e]+ystep*d.b[e]);
        for(int j:open)
            pred+=(z.r[j]+xstep*d.r[j])*(z.q[j]+ystep*d.q[j]);
        for(int j:freeW)
            pred+=(z.y[j]+xstep*d.y[j])*(z.Y[j]+ystep*d.Y[j])+
                  (z.u[j]+xstep*d.u[j])*(z.U[j]+ystep*d.U[j]);
        double ratio=min(max(pred/gap,0.),1.);
        direction<true>(mu*ratio*ratio*ratio);
        auto [x,y]=steps(0.995);
        for(int j:freeW){
            z.y[j]+=x*d.y[j];z.Y[j]+=y*d.Y[j];
            z.u[j]+=x*d.u[j];z.U[j]+=y*d.U[j];
        }
        for(int j:open){z.r[j]+=x*d.r[j];z.q[j]+=y*d.q[j];}
        for(int e:act){
            z.x[e]+=x*d.x[e];z.a[e]+=y*d.a[e];
            z.s[e]+=x*d.s[e];z.b[e]+=y*d.b[e];
        }
        for(int i=0;i<m;i++){z.t[i]+=x*d.t[i]; z.p[i]+=y*d.p[i];}
    }
    // Project the demand and edge prices to a valid dual solution.
    // In particular sum_j b_ij <= p_i and q_j + b_ij + rate_ij >= p_i.
    // Minimize the dual cost of each activation over its full interval.
    // The slope gives a valid penalty for fixing it to the other end.
    double lower(Vec *penalty=nullptr) const {
        Vec p(m),scale(m,1);
        double lb=fixed;
        for(int i=0;i<m;i++){
            p[i]=clamp(z.p[i],0.,1e6);
            if(!isfinite(p[i]))return -1e20;
            double b=0;
            for(int e:M.jobs[i]) b+=max(0.,z.b[e]);
            if(b>p[i]) scale[i]=p[i]/b;
            lb+=M.demand[i]*p[i];
        }
        for(int j:open){
            double q=0,l=0;
            for(int e=M.workers[j][0], end=M.workers[j].back(); e<=end; e++){
                int i=M.edges[e].i;
                double b=scale[i]*max(0.,z.b[e]);
                q=max(q,p[i]-rate[e]-b);
                l+=L[e]*b;
            }
            if(penalty && w[j]) (*penalty)[j]=w[j]-q*M.cap[j]-l;
            lb+=w[j]?min(l,w[j]-q*M.cap[j]):-q*M.cap[j];
        }
        return lb;
    }

    bool solve(double stop=1e-6, double cutoff=1e30) {
        for(int it=0;it<80;it++){
            residuals();
            if(dual>cutoff && lower()>cutoff) return false;
            if(!isfinite(gap) || dual>1e7 || gap>1e8) return false;
            if(gap<stop && infeas<1e-7) return true;
            iterate();
        }
        return false;
    }
};
