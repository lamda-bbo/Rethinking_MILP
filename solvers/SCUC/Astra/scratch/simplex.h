#pragma once
#include "model.h"

// Vectors used in sparse triangular solves and pricing.
struct Scatter {
    vector<double> x;
    vector<unsigned char> seen;
    vector<int> ids;
    void init(int n){x.assign(n,0);seen.assign(n,0);ids.clear();ids.reserve(n);}
    void clear(){for(int i:ids){x[i]=0;seen[i]=0;}ids.clear();}
    void mark(int i){if(!seen[i]){seen[i]=1;ids.push_back(i);}}
    void add(int i,double v){mark(i);x[i]+=v;}
    void compact(double eps=1.e-11){
        int k=0;
        for(int i:ids)if(abs(x[i])>eps)ids[k++]=i;
        else {seen[i]=0;x[i]=0;}
        ids.resize(k);
    }
};
struct LPVar {
    double lo,hi,c,x=0,rc=0;
    int pos=-1,side=1;
};
using Sparse=vector<Term>;

// Sparse LU of a basis with product-form updates between factorizations.
struct Factor {
    using Mat=vector<Sparse>;
    Mat upper,lower,ut,lt;
    vector<double> inv;
    vector<int> order,perm,top,mark;
    vector<int> degree,head,prev,next;
    int m;
    struct Update{int row,first,last;double inv;};
    vector<Update> eta;
    vector<Term> eterms;
    vector<Sparse> influence;
    vector<int> tainted;
    vector<double> adj;
    void clearUpdates(){
        for(int i:tainted)influence[i].clear();
        tainted.clear();adj.clear();eta.clear();eterms.clear();
    }
    vector<int> tmpBasis;

    void init(int m_){
        m=m_;
        upper.resize(m);lower.resize(m);ut.resize(m);lt.resize(m);
        inv.resize(m);perm.resize(m);mark.assign(m,0);
        top.reserve(m);order.reserve(m);tmpBasis.reserve(m);
        degree.resize(m);head.resize(m+1);prev.resize(m);next.resize(m);
        clearUpdates();influence.resize(m);
    }
    void link(int i,int d){
        degree[i]=d;
        prev[i]=-1;next[i]=head[d];
        if(next[i]>=0)prev[next[i]]=i;
        head[d]=i;
    }
    void unlink(int i){
        if(prev[i]>=0)next[prev[i]]=next[i];
        else head[degree[i]]=next[i];
        if(next[i]>=0)prev[next[i]]=prev[i];
    }
    static void remove(Sparse& v,int i){
        for(auto &e:v)if(e.i==i){
            e=v.back();v.pop_back();return;
        }
        throw runtime_error("missing matrix entry");
    }
    static void setValue(Sparse& v,int i,double x){
        for(auto &e:v)if(e.i==i){e.a=x;return;}
        throw runtime_error("missing matrix value");
    }

    // All basic identity columns are eliminated first. The remaining
    // factorization uses sparse rows of minimum length and threshold pivots.
    bool build(vector<LPVar>& vs,vector<int>& basis,const Mat& cols,const vector<int>& slack){
        clearUpdates();influence.resize(m);order.clear();
        fill(head.begin(),head.end(),-1);
        for(int i=0;i<m;i++){
            upper[i].clear();lower[i].clear();ut[i].clear();lt[i].clear();
            perm[i]=-1;
        }
        for(int i=0;i<m;i++){
            int p=vs[slack[i]].pos;
            if(p>=0){perm[p]=i;inv[i]=1;order.push_back(i);}
        }
        for(int p=0;p<m;p++)if(perm[p]<0){
            int j=basis[p];
            for(auto [i,a]:cols[j]){
                upper[i].push_back({p,a});
                if(vs[slack[i]].pos<0)lower[p].push_back({i,a});
            }
        }
        for(int i=0;i<m;i++)if(vs[slack[i]].pos<0)link(i,upper[i].size());
        while(int(order.size())<m){
            if(head[0]>=0)return false;
            int d=1;while(head[d]<0)d++;
            int r=head[d];
            auto &u=upper[r];
            int p=-1,low=m+1;
            double piv=0,mx=0;
            for(auto e:u)mx=max(mx,abs(e.a));
            for(auto [c,a]:u)if(abs(a)>=.12*mx && (int(lower[c].size())<low || (int(lower[c].size())==low && abs(a)>abs(piv)))){
                low=lower[c].size();p=c;piv=a;
            }
            if(!isfinite(piv)||abs(piv)<1e-12)return false;
            perm[p]=r;inv[r]=1/piv;order.push_back(r);
            auto &l=lower[p];
            unlink(r);
            remove(u,p);remove(l,r);
            for(auto [j,a]:u)remove(lower[j],r);
            for(auto &t:l){
                int i=t.i;t.a*=inv[r];
                unlink(i);
                Sparse& y=upper[i];
                remove(y,p);
                for(auto [j,a]:u){
                    double x=-t.a*a;
                    bool found=false;
                    for(auto &e:y)if(e.i==j){
                        found=true;x+=e.a;
                        if(abs(x)<1e-13){
                            e=y.back();y.pop_back();remove(lower[j],i);
                        }else{
                            e.a=x;setValue(lower[j],i,x);
                        }
                        break;
                    }
                    if(!found && abs(x)>1e-13){
                        y.push_back({j,x});
                        lower[j].push_back({i,x});
                    }
                }
                link(i,y.size());
            }
        }
        tmpBasis=basis;
        for(int p=0;p<m;p++){
            int i=perm[p],j=tmpBasis[p];
            basis[i]=j;vs[j].pos=i;
            // lt is indexed by pivot rows, lower is still indexed by old
            // column positions. Swap into a separate matrix after the loop.
            lt[i].swap(lower[p]);
            for(auto &e:upper[i]){
                e.i=perm[e.i];ut[e.i].push_back({i,e.a});
            }
        }
        lower.swap(lt);
        for(int i=0;i<m;i++)for(auto e:lower[i])lt[e.i].push_back({i,e.a});
        return true;
    }

    void visit(const Mat& a,int i){
        mark[i]=1;
        for(auto [j,v]:a[i])if(!mark[j])visit(a,j);
        top.push_back(i);
    }
    template<bool divide> void sweep(const Mat& a,Scatter &b){
        top.clear();
        for(int i:b.ids)if(!mark[i])visit(a,i);
        for(int k=int(top.size())-1;k>=0;k--){
            int i=top[k];
            mark[i]=0;
            double v=b.x[i];
            if(!v)continue;
            b.mark(i);
            if(divide)b.x[i]=v*=inv[i];
            for(auto [j,w]:a[i])b.x[j]-=v*w;
        }
        b.compact(1.e-13);
    }
    void forward(Scatter &b){
        sweep<false>(lower,b);sweep<true>(ut,b);
        for(auto &e:eta){
            double f=b.x[e.row];if(!f)continue;
            b.x[e.row]=f*=e.inv;
            for(int k=e.first;k<e.last;k++)b.add(eterms[k].i,-f*eterms[k].a);
        }
        b.compact(2e-12);
    }
    void backward(Scatter &b){
        fill(adj.begin(),adj.end(),0.);
        for(int j:b.ids)for(auto [i,a]:influence[j])adj[i]+=b.x[j]*a;
        for(int i=int(eta.size())-1;i>=0;i--){
            auto &e=eta[i];
            double old=b.x[e.row],f=(old-adj[i])*e.inv;
            double diff=f-old;
            if(diff){
                b.mark(e.row);b.x[e.row]=f;
                auto &q=influence[e.row];
                for(auto [j,a]:q){if(j>=i)break;adj[j]+=diff*a;}
            }
        }
        b.compact(1.e-13);
        sweep<true>(upper,b);sweep<false>(lt,b);
    }
    // Full solves, used after refactorization.
    void primal(vector<double>& b)const{
        for(int i:order)if(b[i])for(auto [j,w]:lower[i])b[j]-=w*b[i];
        for(int k=m-1;k>=0;k--){
            int i=order[k];
            for(auto [j,w]:upper[i])b[i]-=w*b[j];
            b[i]*=inv[i];
        }
        for(auto &e:eta){
            double f=(b[e.row]*=e.inv);
            for(int k=e.first;k<e.last;k++)b[eterms[k].i]-=f*eterms[k].a;
        }
    }
    void dual(vector<double>& b)const{
        for(int i:order){
            b[i]*=inv[i];
            if(b[i])for(auto [j,w]:upper[i])b[j]-=w*b[i];
        }
        for(int k=m-1;k>=0;k--){
            int i=order[k];
            for(auto [j,w]:lower[i])b[i]-=w*b[j];
        }
    }
    void pivot(int r,const Scatter &a){
        int first=eterms.size();
        adj.push_back(0);
        for(int i:a.ids)if(i!=r){
            eterms.push_back({i,a.x[i]});
            if(influence[i].empty())tainted.push_back(i);
            influence[i].push_back({int(eta.size()),a.x[i]});
        }
        eta.push_back({r,first,int(eterms.size()),1/a.x[r]});
    }
};

struct Infeasible {
    vector<int> heap,where;
    vector<double> val;
    void reset(int n){
        heap.clear();heap.reserve(n);
        where.assign(n,-1);val.assign(n,0);
    }
    void push(int i,double x){
        int k=where[i];
        if(k<0){
            if(!x)return;
            k=heap.size();heap.push_back(i);
        }else if(x==0){
            int j=heap.back();heap.pop_back();where[i]=-1;val[i]=0;
            if(j==i)return;
            i=j;x=val[i];
        }
        val[i]=x;
        while(k>0){
            int p=(k-1)>>1, j=heap[p];if(val[j]>=x)break;
            where[j]=k;heap[k]=j;k=p;
        }
        int n=heap.size();
        while(2*k+1<n){
            int child=2*k+1;
            if(child+1<n&&val[heap[child+1]]>val[heap[child]])++child;
            int j=heap[child];if(val[j]<=x)break;
            where[j]=k;heap[k]=j;k=child;
        }
        heap[k]=i;where[i]=k;
    }
};

// Bounded-variable dual simplex. All rows have a unit slack whose bounds
// are the negated row bounds. New dispatch problems change only bounds.
struct LP {
    vector<LPVar> v;
    vector<Sparse> col,row;
    vector<int> slack,basis;
    Factor fac;
    Scatter work,price,aj,flips;
    vector<double> w,scratch;
    vector<int> dirty;
    Infeasible infeas;
    int m=0,n=0;
    long long total=0;int nreset=0;
    bool ready=false;
    static constexpr double ptol=3.e-8,dtol=8.e-9;
    vector<Sparse> active;
    vector<unsigned char> entered;
    int activeN=0;
    bool listed(int j)const{
        return v[j].pos<0&&(v[j].lo<v[j].hi||(!col[j].empty()&&slack[col[j][0].i]==j));
    }
    void include(int j){
        entered[j]=1;
        for(auto [i,a]:col[j])active[i].push_back({j,a});
    }
    void exclude(int j){
        entered[j]=0;
        for(auto [i,a]:col[j])Factor::remove(active[i],j);
    }
    void updateActive(){
        if(activeN!=n){
            activeN=n;
            active.resize(m);entered.assign(n,0);
            for(auto &r:active)r.clear();
            for(int j=0;j<n;j++)if(listed(j))include(j);
        }else for(int j:dirty){
            if(listed(j)!=entered[j]){
                if(entered[j])exclude(j);
                else include(j);
            }
        }
    }
    int variable(double lo,double hi,double cost=0){
        int j=v.size();
        v.push_back({lo,hi,cost});col.emplace_back();return j;
    }
    int constraint(double lo,double hi){
        int i=row.size();row.emplace_back();
        slack.push_back(variable(-hi,-lo));coef(i,slack.back(),1);return i;
    }
    void coef(int i,int j,double a){
        if(!a)return;
        row[i].push_back({j,a});col[j].push_back({i,a});
    }
    void bounds(int j,double lo,double hi){
        auto &q=v[j];
        if(lo!=q.lo||hi!=q.hi){q.lo=lo;q.hi=hi;dirty.push_back(j);}
    }
    void range(int i,double lo,double hi){bounds(slack[i],-hi,-lo);}
    double x(int j)const{return v[j].x;}
    double dual(int i)const{return v[slack[i]].c-v[slack[i]].rc;}
    double obj()const{double o=0;for(auto &q:v)o+=q.c*q.x;return o;}
    void update(int i){
        auto &q=v[basis[i]];
        double d=max(q.lo-q.x,q.x-q.hi);
        infeas.push(i,d>ptol?d*d/w[i]:0.);
    }
    void init(){
        m=row.size();n=v.size();
        fac.init(m);work.init(m);price.init(n);aj.init(m);flips.init(m);
        w.assign(m,1);scratch.resize(m);
        for(auto &q:v){q.c+=1e-5*(1+rand01());}
        for(int j:slack)v[j].c=0;
        reset();
    }
    void reset(){
        for(auto &q:v){q.pos=-1;q.side=1;}
        basis=slack;
        for(int i=0;i<m;i++)v[slack[i]].pos=i;
        fill(w.begin(),w.end(),1);
        ready=false;activeN=0;nreset++;
    }
    double atBound(LPVar &q){
        if((q.rc<-dtol && q.hi<Inf)||q.lo<=-Inf)q.side=-1;
        else if((q.rc>dtol && q.lo> -Inf)||q.hi>=Inf)q.side=1;
        return q.side==1?q.lo:q.hi;
    }
    void refresh(){
        fill(scratch.begin(),scratch.end(),0);
        for(int j=0;j<n;j++)if(v[j].pos<0){
            auto &q=v[j];q.x=atBound(q);
            if(q.x)for(auto [i,a]:col[j])scratch[i]-=a*q.x;
        }
        fac.primal(scratch);
        infeas.reset(m);
        for(int i=0;i<m;i++){
            v[basis[i]].x=scratch[i];update(i);
        }
        dirty.clear();
    }
    bool refactor(){
        for(int i=0;i<m;i++)scratch[i]=w[i];
        if(!fac.build(v,basis,col,slack)){reset();return false;}
        for(int i=0;i<m;i++)w[fac.perm[i]]=scratch[i];
        for(int i=0;i<m;i++)scratch[i]=v[basis[i]].c;
        fac.dual(scratch);
        for(int j=0;j<n;j++){
            auto &q=v[j];
            if(q.pos>=0){q.rc=0;continue;}
            double c=q.c;
            for(auto [i,a]:col[j])c-=a*scratch[i];
            q.rc=c;
        }
        refresh();ready=true;
        return true;
    }
    void apply(){
        if(dirty.empty())return;
        work.clear();
        for(int j:dirty){
            auto &q=v[j];if(q.pos>=0){update(q.pos);continue;}
            if(q.lo<q.hi){
                double c=q.c;
                for(auto [i,a]:col[j])c-=a*dual(i);
                q.rc=c;
            }
            double x=atBound(q),d=x-q.x;
            if(d){
                q.x=x;
                for(auto [i,a]:col[j])work.add(i,-d*a);
            }
        }
        work.compact(1e-12);
        if(!work.ids.empty()){
            fac.forward(work);
            for(int i:work.ids){
                v[basis[i]].x+=work.x[i];update(i);
            }
        }
        dirty.clear();
    }
    struct Ratio {double ratio,piv;int j;};
    vector<Ratio> candidates;
    vector<int> flip;
    int ratioTest(double dir,double gap){
        candidates.clear();flip.clear();
        double upper=Inf;
        for(int j:price.ids){
            auto &q=v[j];if(q.pos>=0||q.lo==q.hi)continue;
            double a=-price.x[j]*dir*q.side;
            if(a>2.e-9&&q.rc*q.side<upper*a){
                double ratio=max(q.rc*q.side,0.)/a;
                if(a*(q.hi-q.lo)>gap)upper=ratio+dtol/a;
                candidates.push_back({ratio,a,j});
            }
        }
        sort(candidates.begin(),candidates.end(),[](const Ratio &x,const Ratio &y){
            return x.ratio<y.ratio || (x.ratio==y.ratio&&x.piv>y.piv);
        });
        int nc=candidates.size();
        for(int i=0;i<nc;i++){
            auto &e=candidates[i];auto &q=v[e.j];
            double step=(q.hi-q.lo)*e.piv;
            if(step<gap-1e-10&&i+1<nc){gap-=step;continue;}
            int k=i;
            // Harris second pass over near ties.
            double lim=e.ratio+dtol/e.piv;
            for(int h=i+1;h<nc && candidates[h].ratio<=lim;h++){
                auto &t=candidates[h];
                if(t.piv>candidates[k].piv)k=h;
                lim=min(lim,t.ratio+dtol/t.piv);
            }
            for(int h=0;h<i;h++)flip.push_back(candidates[h].j);
            return candidates[k].j;
        }
        return -1;
    }

    double dualBound=0;
    bool cutoffReached=false;
    bool pivot(int l){
        int leave=basis[l];auto &q=v[leave];
        int dir=(q.x<q.lo)?1:-1;
        double target=dir==1?q.lo:q.hi;
        work.clear();work.add(l,1);
        fac.backward(work);
        double norm=0;
        for(int i:work.ids)norm+=work.x[i]*work.x[i];
        if(norm>8*w[l]&&infeas.heap.size()>1){
            w[l]=norm;update(l);return true;
        }
        price.clear();
        for(int i:work.ids){
            double f=work.x[i];
            for(auto [j,a]:active[i])price.add(j,a*f);
        }
        int j=ratioTest(dir,abs(target-q.x));
        if(j<0){fprintf(stderr,"NO CAND %d %d gap %g\n",l,leave,target-q.x);return false;}
        aj.clear();
        for(auto [i,a]:col[j])aj.add(i,a);
        fac.forward(aj);
        double p=aj.x[l];
        if(abs(p)<1e-10||abs(price.x[j]-p)>max(1.e-7*abs(p),1.e-9)){fprintf(stderr,"piv mismatch %.10g %.10g %d etas\n",price.x[j],p,int(fac.eta.size()));return false;}

        flips.clear();
        if(!flip.empty()){
            for(int f:flip){
                auto &a=v[f];double dx=a.side*(a.hi-a.lo);
                for(auto [i,b]:col[f])flips.add(i,dx*b);
                dualBound+=dx*a.rc;
                a.side*=-1;a.x+=dx;
            }
            fac.forward(flips);
        }
        auto &enter=v[j];
        double mult=enter.rc/p;
        for(int f:price.ids)v[f].rc-=mult*price.x[f];
        q.rc=-mult;q.side=dir;q.pos=-1;
        double step=(q.x-target-flips.x[l])/p;
        dualBound+=step*mult*p;
        enter.rc=0;enter.pos=l;enter.x+=step;
        q.x=target;basis[l]=j;
        double neww=max(1.e-9,norm/(p*p));
        w[l]=neww;
        for(int i:flips.ids)if(i!=l){
            v[basis[i]].x-=flips.x[i];
            if(!aj.seen[i])update(i);
        }
        for(int i:aj.ids){
            if(i!=l){
                v[basis[i]].x-=step*aj.x[i];
                w[i]=max(w[i],neww*aj.x[i]*aj.x[i]);
            }
            update(i);
        }
        exclude(j);if(listed(leave))include(leave);
        fac.pivot(l,aj);total++;
        return true;
    }
    // A bound change preserves dual feasibility at the new nonbasic
    // bounds. Until primal feasibility is restored the objective at
    // this basis can still rule a candidate out.
    bool solve(int limit=80000,double cutoff=Inf){
        cutoffReached=false;
        updateActive();if(ready)apply();
        dualBound=ready&&cutoff<Inf?obj():0;
        int nr=nreset;
        for(int k=0;k<limit;k++){
            if((k&127)==0&&remaining()<.6)return false;
            if(nreset>nr+2)return false;
            if(!ready||fac.eta.size()>=450||fac.eterms.size()>=80000){
                if(!refactor()){updateActive();continue;}
                dualBound=cutoff<Inf?obj():0;
            }
            if(dualBound>cutoff){cutoffReached=true;return false;}
            if(infeas.heap.empty())return true;
            int l=infeas.heap[0];
            if(!pivot(l)){
                if(!fac.eta.empty()){ready=false;continue;}
                return false;
            }
        }
        return false;
    }
};
