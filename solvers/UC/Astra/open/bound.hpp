#pragma once
// The pricing problem consists of a unit of flow through each unit's DAG,
// including bounded segments on arcs, plus independent continuous segments.
// An extreme dispatch and path for generator g is a single LP column, with
// all the columns of g sharing a convexity equation. The simplex basis
// eliminates one reference column per generator. Only the system rows
// remain in the inverse matrix.
#include <algorithm>
#include <cstdint>
#include <chrono>
#include <cmath>
#include <cstring>
#include <iostream>
#include <memory>
#include <numeric>
#include <vector>

using namespace std;
using VD=vector<double>;
using VI=vector<int>;
using Mask=uint64_t;

using Clock=chrono::steady_clock;
static auto startTime=Clock::now();
double seconds() {return chrono::duration<double>(Clock::now()-startTime).count();}
template<class... Args> void logv(Args... args){ cerr<<seconds(); ((cerr<<" "<<args),...); cerr<<"\n"; }
inline double dot(const VD& x,const VD& y){
    double a=0;
    for (size_t i=0;i<x.size();++i) a+=x[i]*y[i];
    return a;
}
inline void axpy(VD& x,double step,const VD& y){
    for(size_t j=0;j<x.size();++j)x[j]+=step*y[j];
}
struct Sparse {
    int *ptr,*ind;
    double *data;
    void from(void** args){
        ptr=(int*)args[0];ind=(int*)args[1];data=(double*)args[2];
    }
    double dot(int i, const VD& p) const {
        double d=0;
        for(int j=ptr[i];j<ptr[i+1];j++)d+=data[j]*p[ind[j]];
        return d;
    }
    void add(int i,VD& x,double s) const{
        for(int j=ptr[i];j<ptr[i+1];j++)x[ind[j]]+=s*data[j];
    }
};
struct Problem {
    int G,T,V,m,n,nx,nr;
    int *source,*sink,*from,*to,*group,*id;
    Mask *on,*off;
    double *cost,*width,*initial,*rhs,*raycost;
    Sparse A,L,R;
    VI freevar,first;
    // The dual direction is usually sparse even for large models.
    // Also index A by row to apply price changes without traversing
    // long arc columns. Use separate lists for independent segments.
    struct Chunk { int col; double value; };
    vector<vector<Chunk>> rmap,free;
    void init(void **p){
        auto a=(int*)p[0]; G=a[0];T=a[1];V=a[2];m=a[3];n=a[4];nx=a[5];nr=a[6];
        source=(int*)p[1];sink=(int*)p[2];from=(int*)p[3];to=(int*)p[4];group=(int*)p[5];
        on=(Mask*)p[6];off=(Mask*)p[7];id=(int*)p[8];
        cost=(double*)p[9];A.from(p+10);L.from(p+13);width=(double*)p[16];
        initial=(double*)p[17];rhs=(double*)p[18];raycost=(double*)p[19];R.from(p+20);
        for(int j=0;j<nx;j++)if(width[j]>1e-10)freevar.push_back(j);
        rmap.resize(m);free.resize(m);
        for(int j=0;j<n+nx;j++){
            auto& block=j>=n && width[j-n]>1e-10 ? free:rmap;
            for(int p=A.ptr[j];p<A.ptr[j+1];p++)
                block[A.ind[p]].push_back({j,A.data[p]});
        }
        first.resize(G+1);
        int i=0;
        for(int g=0;g<=G;g++){
            while(i<n && group[i]<g)i++;
            first[g]=i;
        }
    }
};

struct Plan {
    double cost=0;
    Mask u=0;
    VI arcs;
    VD col;
    explicit Plan(int m):col(m){}
};
using Ptr=shared_ptr<Plan>;
enum Kind {ART,RAY,VAR,ALT};
struct Extra {
    Kind kind=ART;
    int id=-1;
    Ptr plan;
};
struct Fix {
    Mask on=0,off=0;
    bool forbids(Mask act) const {return (act&off)||(~act&on);}
};
// Besides reference plans a basis stores basic slacks and extra plans.
// Columns used only to initialize at the supplied LP prices are artificial
// equalities. They have zero price slack and must end up with zero weight.
struct Basis {
    VD price,res;
    vector<VD> inv;
    vector<Ptr> ref;
    vector<Extra> extra;
    vector<int8_t> high;
    vector<Fix> fix;
    shared_ptr<VI> pool;
    double fixed=0;
    explicit Basis(const Problem& P):price(P.initial,P.initial+P.m),res(P.rhs,P.rhs+P.m),inv(P.m,VD(P.m)),ref(P.G),extra(P.m),high(P.nx),fix(P.G){
        for(int i=0;i<P.m;i++){
            if(i>=P.T && price[i]<=1e-11){
                inv[i][i]=-1.;
                extra[i]={RAY,i-P.T,{}};
            } else inv[i][i]=1.;
        }
    }
    void setref(int g,Ptr p){
        Ptr b=ref[g];
        if(b){
            axpy(res,1,b->col);
            fixed-=b->cost;
        }
        axpy(res,-1,p->col);fixed+=p->cost;ref[g]=p;
    }
    double objective() const {return fixed+dot(price,res);}
};

struct Candidate {
    Kind kind=ART;
    int id=-1;
    double step=1e50,rate=0;
    Ptr plan;
    bool consider(double slack,double den,Kind type,int j,double tol=1e-9){
        if(den<=5e-8) return false;
        double q=max(0.,slack);
        if(q>den*step+tol) return false;
        double r=q/den;
        if(rate && (r-step)*rate>=-tol && den<=rate)return false;
        kind=type;id=j;step=r;rate=den;
        return true;
    }
};
struct Simplex {
    Problem &P;
    int n,m,G;
    VD profit,del,dist,slope,theta,sum,dir,u,d,aval,ader;
    VI pred,invar,inray,arcs,multi,xactive,xmark;
    VD arcval; int xtime=0; VI diffx,nonzero;
    int pivots=0;
    double deadline=1e50;
    explicit Simplex(Problem& p):P(p),n(p.n),m(p.m),G(p.G),profit(n+p.nx),del(n+p.nx),
        dist(P.V),slope(P.V),theta(m),sum(G),dir(m),u(m),d(m),aval(G),ader(G),
        pred(P.V),invar(p.nx),inray(p.nr),xmark(p.nx),arcval(p.n){}
    // Build the active arc mask from the status restrictions of a node.
    bool activate(const Basis& b){
        arcs.clear();multi.clear();
        xactive.clear();++xtime;
        int last=-1;
        auto offer=[&](int i){
            int g=P.group[i];
            auto f=b.fix[g];
            if(!(P.on[i]&f.off) && !(P.off[i]&f.on)){
                arcs.push_back(i);
                if(g!=last){multi.push_back(g);last=g;}
                for(int l=P.L.ptr[i];l<P.L.ptr[i+1];l++){
                    int j=P.L.ind[l];
                    if(xmark[j]!=xtime){xactive.push_back(n+j);xmark[j]=xtime;}
                }
            }
        };
        if(b.pool)for(int i:*b.pool)offer(i);
        else for(int i=0;i<n;i++)offer(i);
        fill(invar.begin(),invar.end(),0);
        fill(inray.begin(),inray.end(),0);
        for(auto &x:b.extra){
            if(x.kind==VAR)invar[x.id]=1;
            if(x.kind==RAY)inray[x.id]=1;
        }
        return true;
    }
    void prices(const Basis& b){
        for(int j:arcs)profit[j]=P.A.dot(j,b.price)-P.cost[j];
        for(int j:xactive)profit[j]=P.A.dot(j,b.price)-P.cost[j];
        for(int k:P.freevar)profit[n+k]=P.A.dot(n+k,b.price)-P.cost[n+k];
    }
    void derivatives(){
        fill(del.begin(),del.end(),0.);
        diffx.clear();
        nonzero.clear();
        for(int i=0;i<m;i++)if(abs(dir[i])>2e-15){
            double coeff=dir[i];
            nonzero.push_back(i);
            for(auto& e:P.rmap[i])del[e.col]+=coeff*e.value;
            for(auto& e:P.free[i]){
                if(!del[e.col])diffx.push_back(e.col-n);
                del[e.col]+=coeff*e.value;
            }
        }
        // If two contributions cancel exactly, a variable may occur more
        // than once in diffx. It is safe to repeat its ratio test.
    }
    // Optimal arc path at p+step*dir. Each segment has its own
    // upper bound conditional on the selected arc.
    void oracle(double step){
        fill(dist.begin(),dist.end(),-1e50);
        for(int g=0;g<G;g++){dist[P.source[g]]=slope[P.source[g]]=0.;}
        for(int a:arcs){
            int i=P.from[a],j=P.to[a];
            double s=dist[i]+profit[a],h=slope[i]+del[a];
            for(int l=P.L.ptr[a];l<P.L.ptr[a+1];++l){
                int k=n+P.L.ind[l];
                double q=P.L.data[l];
                if(profit[k]+step*del[k]>0){s+=q*profit[k];h+=q*del[k];}
            }
            if(s+step*h>dist[j]+step*slope[j]){
                dist[j]=s;slope[j]=h;pred[j]=a;
            }
        }
    }
    Ptr extract(int g,double step){
        auto p=make_shared<Plan>(m);
        int node=P.sink[g];
        if(dist[node]<-1e35)return {};
        while(node!=P.source[g]){
            int a=pred[node];
            p->arcs.push_back(a);
            p->u|=P.on[a];
            p->cost+=P.cost[a];
            P.A.add(a,p->col,1);
            for(int l=P.L.ptr[a];l<P.L.ptr[a+1];l++){
                int k=n+P.L.ind[l];
                double q=P.L.data[l];
                if(profit[k]+step*del[k]>0){
                    P.A.add(k,p->col,q);
                    p->cost+=P.cost[k]*q;
                }
            }
            node=P.from[a];
        }
        return p;
    }
    void flip(Basis& b,int j){
        double dx=(b.high[j]?-1.:1.)*P.width[j];
        b.high[j]^=1;
        P.A.add(n+j,b.res,-dx);
        b.fixed+=P.cost[n+j]*dx;
    }
    bool begin(Basis& b){
        activate(b);
        prices(b);
        fill(del.begin(),del.end(),0.);
        oracle(0.);
        for(int g=0;g<G;g++){
            auto p=extract(g,0);
            if(!p)return false;
            b.setref(g,p);
        }
        for(int j:P.freevar)if(profit[n+j]>0)flip(b,j);
        return true;
    }

    // A dual bound for a path using each arc. Keep the union of paths
    // which can still improve the incumbent in this subtree.
    void reduce(Basis& b,double gap){
        gap+=1e-4;
        auto v=make_shared<VI>();
        v->reserve(arcs.size());
        fill(dist.begin(),dist.end(),-1e50);
        fill(slope.begin(),slope.end(),-1e50);
        for(int g:multi){dist[P.source[g]]=0;slope[P.sink[g]]=0;}
        for(int a:arcs){
            double z=profit[a];
            for(int j=P.L.ptr[a];j<P.L.ptr[a+1];j++)
                z+=max(profit[n+P.L.ind[j]],0.)*P.L.data[j];
            arcval[a]=z;
            int i=P.from[a],j=P.to[a];
            dist[j]=max(dist[j],dist[i]+z);
        }
        for(auto it=arcs.rbegin();it!=arcs.rend();++it){
            int a=*it;
            int i=P.from[a],j=P.to[a];
            slope[i]=max(slope[i],slope[j]+arcval[a]);
        }
        for(int a:arcs){
            int i=P.from[a],j=P.to[a],g=P.group[a];
            if(dist[i]+arcval[a]+slope[j]+min(gap,1.e9)>=dist[P.sink[g]] && !(P.first[g+1]-P.first[g]==1 && P.L.ptr[a]==P.L.ptr[a+1]))
                v->push_back(a);
        }
        b.pool=move(v);
    }
    // Exchange the reference trajectory for another basic trajectory.
    void swapRef(Basis& b,int i){
        auto &x=b.extra[i];
        int g=x.id;
        auto old=b.ref[g];
        b.setref(g,x.plan);
        x.plan=old;
        for(int k=0;k<m;k++)
            if(k!=i && b.extra[k].kind==ALT && b.extra[k].id==g)
                axpy(b.inv[i],1.,b.inv[k]);
        for(double &a:b.inv[i])a=-a;
    }
    bool restrict(Basis& b,int g,Mask on,Mask off){
        b.fix[g].on|=on; b.fix[g].off|=off;
        if(b.fix[g].forbids(b.ref[g]->u)){
            for(int i=0;i<m;i++){
                auto &x=b.extra[i];
                if(x.kind==ALT && x.id==g && !b.fix[g].forbids(x.plan->u)){
                    swapRef(b,i);
                    break;
                }
            }
        }
        for(int i=0;i<m;i++){
            auto &x=b.extra[i];
            if(x.kind==ALT && x.id==g && b.fix[g].forbids(x.plan->u))
                x={};
        }
        if(b.fix[g].forbids(b.ref[g]->u)){
            activate(b);
            prices(b);
            fill(del.begin(),del.end(),0.);
            oracle(0.);
            auto p=extract(g,0.);
            if(!p)return false;
            b.setref(g,p);
        }
        return true;
    }
    // Dual steepest edge, with explicit tests for reference columns
    // (one constraint sum(weights)=1 per generator).
    int choose(Basis& b){
        fill(sum.begin(),sum.end(),0);
        int best=-1,sgn=-1,sw=-1;
        double bestq=1e-18;
        for(int i=0;i<m;i++){
            const Extra &x=b.extra[i];
            double t=theta[i]=dot(b.inv[i],b.res);
            if(x.kind==ALT)sum[x.id]+=t;
            double violation=-t;
            if(x.kind==ART)violation=abs(t);
            if(x.kind==VAR)violation=max(-t,t-1);
            if(violation<=1e-8)continue;
            double q=violation*violation/(1e-15+dot(b.inv[i],b.inv[i]));
            if(q>bestq){
                bestq=q;best=i;sgn=t>0?1:-1;
            }
        }
        for(int g=0;g<G;g++)if(sum[g]>1.+1e-8){
            double v=sum[g]-1.;
            int k=-1;
            fill(u.begin(),u.end(),0.);
            for(int i=0;i<m;i++)if(b.extra[i].kind==ALT && b.extra[i].id==g){
                axpy(u,1.,b.inv[i]);
                if(k<0||theta[i]>theta[k])k=i;
            }
            double q=v*v/(1e-15+dot(u,u));
            if(q>bestq) {bestq=q;best=k;sw=k;sgn=-1;}
        }
        if(best<0)return -1;
        if(sw>=0)swapRef(b,sw);
        if(b.extra[best].kind==VAR && sgn>0){
            flip(b,b.extra[best].id);
            for(double& x:b.inv[best])x=-x;
            sgn=-1;
        }
        double norm=0;
        for(double v:b.inv[best])norm=max(norm,abs(v));
        for(int i=0;i<m;++i)dir[i]=b.inv[best][i]*sgn/norm;
        return best;
    }
    Candidate ratio(Basis& b){
        derivatives();
        Candidate best;
        for(int j=0;j<P.nr;j++)if(!inray[j]){
            double r=P.R.dot(j,dir);
            if(r>5e-8)best.consider(P.raycost[j]-P.R.dot(j,b.price),r,RAY,j);
        }
        for(int j:diffx)if(!invar[j]){
            double s=b.high[j]?-1.:1.;
            best.consider(-profit[n+j]*s,del[n+j]*s,VAR,j);
        }
        for(int g:multi){
            auto& plan=*b.ref[g];
            aval[g]=dot(plan.col,b.price)-plan.cost;
            double h=0.;
            for(int j:nonzero)h+=plan.col[j]*dir[j];
            ader[g]=h;
        }
        // Find the first point along the dual direction where a competing
        // path matches a reference path. At each trial point the longest
        // path gives an affine piece and hence an upper bound on the step.
        double trial=best.step;
        for(int iter=0;iter<40;iter++){
            oracle(trial);
            int which=-1;
            for(int g:multi){
                int j=P.sink[g];
                double dr=slope[j]-ader[g];
                if(dr<5e-8)continue;
                double z=aval[g]-dist[j];
                if(best.consider(z,dr,ALT,g,3e-9))which=g;
            }
            if(which>=0)best.plan=extract(which,trial);
            // At zero, use the right derivative to break multiple ties.
            if(best.step<1e-13 || trial-best.step<=1e-11)break;
            trial=best.step;
        }
        return best;
    }
    bool pivot(Basis& b,int row,Candidate& en){
        if(en.kind==ART||!isfinite(en.step)||en.step>1e25)return false;
        auto &x=b.extra[row];
        if(x.kind==VAR)invar[x.id]=0;
        if(x.kind==RAY)inray[x.id]=0;
        fill(u.begin(),u.end(),0.);
        if(en.kind==ALT){
            auto& p=*en.plan;
            auto& r=*b.ref[en.id];
            for(int i=0;i<m;i++)u[i]=p.col[i]-r.col[i];
        }else if(en.kind==RAY){
            inray[en.id]=1;
            P.R.add(en.id,u,1.);
        }else {
            invar[en.id]=1;
            P.A.add(n+en.id,u,(b.high[en.id]?-1.:1.)*P.width[en.id]);
        }
        for(int i=0;i<m;++i)d[i]=dot(b.inv[i],u);
        if(!isfinite(d[row])||abs(d[row])<1e-12)return false;
        for(double &a:b.inv[row])a/=d[row];
        for(int k=0;k<m;k++)if(k!=row && d[k]!=0)
            axpy(b.inv[k],-d[k],b.inv[row]);
        x={en.kind,en.id,en.plan};
        axpy(b.price,en.step,dir);
        for(int j:arcs)profit[j]+=en.step*del[j];
        for(int j:xactive)profit[j]+=en.step*del[j];
        for(int k:P.freevar)profit[n+k]+=en.step*del[n+k];
        return true;
    }
    double check(Basis& b){
        VD saved=profit;
        prices(b);
        fill(del.begin(),del.end(),0.);
        oracle(0.);
        double err=0;
        for(int g:multi){
            double d=dist[P.sink[g]] - (dot(b.ref[g]->col,b.price)-b.ref[g]->cost);
            if(d>err)err=d;
        }
        for(int j:P.freevar){
            double v=profit[n+j]*(b.high[j]?-1.:1.);
            if(v>err)err=v;
        }
        for(int j=0;j<P.nr;j++)err=max(err,P.R.dot(j,b.price)-P.raycost[j]);
        for(int i=0;i<m;i++){
            auto &x=b.extra[i];
            if(x.kind==ART)continue;
            double gap=0;
            if(x.kind==VAR)gap=profit[n+x.id];
            if(x.kind==RAY)gap=P.R.dot(x.id,b.price)-P.raycost[x.id];
            if(x.kind==ALT)gap=dist[P.sink[x.id]]-(dot(x.plan->col,b.price)-x.plan->cost);
            err=max(err,abs(gap));
        }
        return err;
    }
    int optimize(Basis& b,int limit,double cutoff){
        activate(b);
        prices(b);
        for(int k=0;k<limit;k++){
            if(b.objective()>cutoff)return 0;
            if((k&31)==0 && seconds()>=deadline)return -3;
            int i=choose(b);
            if(i<0)return isfinite(b.objective())?1:-1;
            auto cand=ratio(b);
            if(!pivot(b,i,cand))return -1;
            pivots++;
        }
        return -2;
    }
    struct Branch {
        int g,t;
        double value;
    };
    vector<Branch> branches(Basis& b){
        vector<Branch> br;
        VI usegroup;
        for(int i=0;i<m;i++) if(b.extra[i].kind==ALT && theta[i]>1e-8 && b.extra[i].plan->u!=b.ref[b.extra[i].id]->u)
            usegroup.push_back(b.extra[i].id);
        sort(usegroup.begin(),usegroup.end());
        usegroup.erase(unique(usegroup.begin(),usegroup.end()),usegroup.end());
        for(int g:usegroup){
            double frac[64]={};
            Mask use=0;
            for(int i=0;i<m;i++){
                auto& x=b.extra[i];
                if(x.kind!=ALT || x.id!=g || theta[i]<1e-8)continue;
                Mask diff=b.ref[g]->u^x.plan->u;
                use|=diff;
                while(diff){
                    int t=__builtin_ctzll(diff);
                    frac[t]+=theta[i];
                    diff&=diff-1;
                }
            }
            while(use){
                int t=__builtin_ctzll(use);
                double v=frac[t]; if((b.ref[g]->u>>t)&1)v=1.-v;
                if(v>1e-7 && v<1-1e-7)br.push_back({g,t,v});
                use&=use-1;
            }
        }
        return br;
    }
};
