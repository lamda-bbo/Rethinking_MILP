#pragma once
#include "price.hpp"
#include "util/HFactor.h"

// Small changes to the schedule alter only bounds and the offset of
// the dispatch LP. Retain its optimal dual basis and use sparse dual
// simplex pivots to estimate the cost of a candidate. Each trial resets
// to the incumbent basis. HiGHS still solves any promising schedule.
struct SparseVec {
    Vec val;
    vector<int> list;
    vector<unsigned char> marked;
    void init(int n){
        val.assign(n,0.);
        list.clear();list.reserve(n);
        marked.assign(n,0);
    }
    void clear(){
        for(int j:list)val[j]=0,marked[j]=0;
        list.clear();
    }
    void inc(int j,double v){
        if(!marked[j])marked[j]=1,list.push_back(j);
        val[j]+=v;
    }
    void add(const Terms& a,double v){
        for(auto [j,d]:a)inc(j,v*d);
    }
    void get(Terms &a,double scale,double eps=1.e-11){
        a.clear();
        for(int i:list)if(abs(val[i])>eps)a.emplace_back(i,scale*val[i]);
        clear();
    }
};
struct DualProbe {
    int m,n,N;
    bool ready=false;
    struct Pivot{
        int row;
        Terms direction,w;
    };
    vector<Pivot> eta;
    vector<Terms> cinv,rinv,arow,acol,mod;
    struct Data{
        Vec x,rc,lo,hi,weight;
        vector<int> basic;
        vector<signed char> move;
        void init(int k,int m){
            x.resize(k);rc.resize(k);lo.resize(k);hi.resize(k);
            weight.resize(m);
            basic.resize(m);move.resize(k);
        }
    } base,run;
    vector<int> locate;
    vector<pair<double,int>> heap;
    SparseVec work,row,alpha,rhs;
    Terms w;
    Decisions original;
    const Economic* lp;
    double offset,value,best;
    struct Break{int j;double rate,piv;};
    vector<Break> cand;
    vector<int> modified;
    int iter,flips;
    int totIter=0,ntest=0,nfail=0,ncut=0;
    int nzero=0;
    double dt=0;
    bool init(const Economic& ec,bool verbose=false){
        lp=&ec;
        original=ec.dec;
        return factor(ec,verbose);
    }
    bool factor(const LP& ec,bool verbose=false){
        ready=false;
        double t=elapsed();
        auto &l=ec.hs.getLp();auto &a=l.a_matrix_;
        m=l.num_row_;n=l.num_col_;N=m+n;
        auto &sol=ec.hs.getSolution();
        auto &bas=ec.hs.getBasis();
        if(!bas.valid || a.format_!=MatrixFormat::kColwise)return false;
        base.init(N,m);
        acol.resize(N);arow.resize(m);rinv.resize(m);cinv.resize(m);
        for(auto&v:acol)v.clear();
        for(auto&v:arow)v.clear();
        for(auto&v:cinv)v.clear();
        int count=0;
        bool good=true;
        for(int j=0;j<N;j++){
            bool col=j<n;
            if(col){
                for(int k=a.start_[j];k<a.start_[j+1];k++){
                    int i=a.index_[k];double v=a.value_[k];
                    acol[j].emplace_back(i,v);
                    arow[i].emplace_back(j,v);
                }
            }else{
                acol[j].emplace_back(j-n,1.);arow[j-n].emplace_back(j,1.);
            }
            base.lo[j]=col?l.col_lower_[j]:-l.row_upper_[j-n];
            base.hi[j]=col?l.col_upper_[j]:-l.row_lower_[j-n];
            base.x[j]=col?sol.col_value[j]:-sol.row_value[j-n];
            double z=col?sol.col_dual[j]:-sol.row_dual[j-n];
            base.rc[j]=z;
            auto status=col?bas.col_status[j]:bas.row_status[j-n];
            if(status==HighsBasisStatus::kBasic){
                base.basic[count++]=j;base.move[j]=0;
            }else{
                if(base.lo[j]==base.hi[j])base.move[j]=z>=0?1:-1;
                else base.move[j]=abs(base.x[j]-base.lo[j])<1.e-7?1:-1;
                if(base.lo[j]!=base.hi[j] && base.move[j]*z<-1.e-6)good=false;
            }
        }
        if(count!=m||!good)return false;
        HFactor lu;
        lu.setup(a,base.basic);
        if(lu.build())return false;
        HVector col;
        col.setup(m);
        locate.assign(N,-1);
        size_t nnz=0;
        int maxi=0;
        for(int i=0;i<m;i++){
            locate[base.basic[i]]=i;
            auto& v=rinv[i];v.clear();
            col.clear();
            col.array[i]=1.;col.index[0]=i;col.count=1;
            lu.btranCall(col,.001);
            double weight=0;
            if(col.count<0)col.reIndex();
            for(int k=0;k<col.count;k++){
                int r=col.index[k];double x=col.array[r];
                if(abs(x)<1.e-11)continue;
                v.emplace_back(r,x);
                cinv[r].emplace_back(i,x);
                weight+=x*x;
            }
            nnz+=v.size();maxi=max(maxi,(int)v.size());
            if(nnz>2200000)return false;
            base.weight[i]=max(.01,weight);
        }
        mod.resize(m);
        work.init(m);row.init(m);alpha.init(N);rhs.init(m);
        if(verbose)logmsg("Basis %.4fs  %d x %d inverse nnz %zu max %d",elapsed()-t,m,n,nnz,maxi);
        offset=l.offset_;best=ec.obj();
        ready=true;
        return true;
    }
    void modify(int j,double lo,double hi){
        auto &b=run;
        if(lo==b.lo[j] && hi==b.hi[j])return;
        b.lo[j]=lo;b.hi[j]=hi;
        if(b.move[j]){
            double v=b.move[j]==1?lo:hi;
            double d=v-b.x[j];
            b.x[j]=v;
            if(d!=0){
                value+=d*b.rc[j];
                rhs.add(acol[j],-d);
            }
        }else modified.push_back(locate[j]);
    }
    void violation(int i){
        int j=run.basic[i];double x=run.x[j];
        double v=max(run.lo[j]-x,x-run.hi[j]);
        if(v>2.e-7){
            heap.emplace_back(v*v/run.weight[i],i);
            push_heap(heap.begin(),heap.end());
        }
    }
    void beginTrial(){
        iter=0;flips=0;
        for(auto& a:mod)a.clear();
        work.clear();row.clear();alpha.clear();rhs.clear();
        heap.clear();
        modified.clear();
        run=base;value=best;
    }
    void start(const Decisions& d){
        beginTrial();
        Zones<Day<double>> load{};
        Day<double> ur{},dr{};
        for(int j=0;j<B;j++)if(original.start[j]!=d.start[j]){
            for(int s:{original.start[j],d.start[j]}){
                auto& b=job[j];
                double sign=s==original.start[j]?-1:1;
                for(int t=s;t<s+b.dur;t++){
                    double diff=sign*b.load[s][t];
                    load[b.z][t]+=diff;ur[t]+=b.upRate*diff;dr[t]+=b.downRate*diff;
                }
            }
        }
        for(int g=0;g<G;g++){
            const auto &a=original.on[g],&b=d.on[g];
            if(a==b)continue;
            auto &u=gen[g];
            double len[]={u.res,u.knee-u.pm-u.res,u.cap-u.knee-u.res,u.res};
            value+=u.cost(b)-u.cost(a);
            int active=0;
            for(int t=0;t<T;t++){
                active+=b[t]-a[t];load[u.z][t]-=u.pm*(b[t]-a[t]);
                int old=a[t] && (t?a[t-1]:u.initial) && (t==T-1 || a[t+1]);
                int now=b[t] && (t?b[t-1]:u.initial) && (t==T-1 || b[t+1]);
                if(old==now)continue;
                ur[t]-=u.res*(now-old);
                for(int k=0;k<4;k++)modify(lp->seg[g][t][k],0,now*len[k]);
            }
            value+=.25*u.fuel(u.pm)*active;
        }
        for(int t=0;t<T;t++){
            for(int z=0;z<Z;z++)if(abs(load[z][t])>1.e-10){
                int j=n+lp->balance[z][t];
                double v=base.lo[j]-load[z][t];
                modify(j,v,v);
            }
            for(int k:{0,1}){
                int j=n+(k?lp->dnRow[t]:lp->upRow[t]);
                modify(j,-INF,base.hi[j]-(k?dr[t]:ur[t]));
            }
        }
        initPrimal();
    }
    void initPrimal(){
        for(int i:rhs.list)if(abs(rhs.val[i])>1.e-10)work.add(cinv[i],rhs.val[i]);
        for(int i:work.list){
            run.x[run.basic[i]]+=work.val[i];
            violation(i);
        }
        for(int i:modified)violation(i);
        work.clear();
    }
    void ftran(SparseVec& v){
        for(int k=0;k<iter;k++){
            auto &e=eta[k];double x=v.val[e.row];
            if(abs(x)>1.e-12)v.add(e.direction,x);
        }
    }
    // false means abandon this estimate and fall back on HiGHS.
    bool step(int p){
        auto &b=run;
        int r=b.basic[p];
        int s=b.x[r]<b.lo[r]?1:-1;
        double need=s==1?b.lo[r]-b.x[r]:b.x[r]-b.hi[r];
        row.add(rinv[p],1.);
        for(auto [k,scale]:mod[p])row.add(eta[k].w,scale);
        row.get(w,1.);
        if(w.empty())return false;
        alpha.clear();
        double norm=0;
        for(auto [i,a]:w){
            norm+=a*a;
            alpha.add(arow[i],a);
        }
        if(abs(alpha.val[r]-1)>1.e-6)return false;
        cand.clear();
        double maxRate=INF;
        for(int j:alpha.list){
            double a=alpha.val[j];
            if(abs(a)<1.e-9 || !b.move[j] || b.hi[j]==b.lo[j])continue;
            double eff=-s*a*b.move[j];
            if(eff>0){
                double v=max(0.,b.move[j]*b.rc[j])/eff;
                if(v>maxRate)continue;
                cand.push_back({j,v,eff});
                if(eff*(b.hi[j]-b.lo[j])>=need)maxRate=v;
            }
        }
        if(cand.empty())return false;
        if(cand.size()>80)erase_if(cand,[&](auto t){return t.rate>maxRate;});
        sort(cand.begin(),cand.end(),[](auto a,auto b){
            return a.rate<b.rate || (a.rate==b.rate && a.piv>b.piv);
        });
        int q=-1;
        rhs.clear();
        for(auto &e:cand){
            int j=e.j;
            double span=b.hi[j]-b.lo[j];
            if(span*e.piv>=need-1.e-9){
                q=j;break;
            }
            need-=span*e.piv;
            double dx=span*b.move[j];
            rhs.add(acol[j],-dx);
            value+=b.rc[j]*dx;
            b.x[j]+=dx;b.move[j]=-b.move[j];
            ++flips;
        }
        if(q<0)return false;
        double piv=alpha.val[q];double theta=b.rc[q]/piv;
        if(abs(piv)<1.e-8 || s*theta>1.e-5 || !isfinite(theta))return false;
        value-=s*need*theta;
        for(int j:alpha.list)b.rc[j]-=theta*alpha.val[j];
        b.rc[q]=0.;b.rc[r]=-theta;
        if(rhs.list.size()){
            for(int i:rhs.list)if(abs(rhs.val[i])>1.e-10)work.add(cinv[i],rhs.val[i]);
            ftran(work);
            for(int i:work.list){
                b.x[b.basic[i]]+=work.val[i];
                if(i!=p)violation(i);
            }
            work.clear();
        }
        for(auto [i,a]:acol[q])work.add(cinv[i],a);
        ftran(work);
        if(abs(piv-work.val[p])>1.e-7*max(1.,abs(piv)))return false;
        if(iter>=eta.size())eta.emplace_back();
        auto &e=eta[iter];
        e.row=p;e.direction.clear();
        e.w=w;
        double dx=-s*need/piv;
        double weight=norm/(piv*piv);
        for(int i:work.list){
            double a=work.val[i];
            if(abs(a)<1.e-11)continue;
            double shift=(double(i==p)-a)/piv;
            if(abs(shift)>1.e-12){
                e.direction.emplace_back(i,shift);
                mod[i].emplace_back(iter,shift);
            }
            if(i!=p){
                b.x[b.basic[i]]-=dx*a;
                b.weight[i]=max(b.weight[i],a*a*weight);
                violation(i);
            }
        }
        work.clear();
        b.x[q]+=dx;
        b.x[r]=s==1?b.lo[r]:b.hi[r];
        b.move[q]=0;b.move[r]=s;
        b.basic[p]=q;
        b.weight[p]=max(.01,weight);
        violation(p);
        ++iter;
        return true;
    }
    bool pivotLoop(double limit,int maxiter){
        if(!isfinite(value))return false;
        while(!heap.empty() && value<limit){
            int i=heap[0].second;
            pop_heap(heap.begin(),heap.end());heap.pop_back();
            int j=run.basic[i];
            if(run.x[j]>=run.lo[j]-2.e-7 && run.x[j]<=run.hi[j]+2.e-7)continue;
            if(iter>=maxiter || !step(i))return false;
        }
        return isfinite(value);
    }
    bool query(const Decisions& d,Price& pr,double limit,int maxiter=600){
        if(!ready)return false;
        double t=elapsed();
        start(d);
        bool ok=pivotLoop(limit,maxiter);
        dt+=elapsed()-t;totIter+=iter;ntest++;
        if(!ok){nfail++;return false;}
        if(value>limit)ncut++;
        for(int t=0;t<T;t++){
            for(int z=0;z<Z;z++)pr.p[z][t]=-run.rc[n+lp->balance[z][t]];
            pr.r[t]=max(0.,-run.rc[n+lp->upRow[t]]);
            pr.d[t]=max(0.,-run.rc[n+lp->dnRow[t]]);
        }
        return true;
    }
    void report(){
        logmsg("Sparse dual simplex %d probes %d pivots %d skips %d cut, %.3fs %.2fus/pivot",ntest,totIter,nfail,ncut,dt,dt*1.e6/max(1,totIter));
    }
};
