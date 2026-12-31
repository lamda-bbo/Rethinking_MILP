#pragma once
#include "pool.hpp"
#include "pairs.hpp"
#include <thread>

// Score a choice of three bins by the remaining room for splitting
// the other items. Larger remaining sets give exponentially more splits.
// If the split moves by d in a resource, there is a free interval
// followed by linear cost. Integrate those intervals over a simplex.
struct Triple {
    int i,j,k;
    double lower,rank;
    int n;
    V free;
    void rate(double time) {
        double work=.0029*exp2((n-40)*.5);
        double desired=ldexp(work/max(.001,time)/40,-min(n,46));
        double a=free[0]*free[1]*free[2],b=free[0]*free[1]+free[1]*free[2]+free[2]*free[0],c=free.sum()*.5;
        double left=0,right=cbrt(desired*6);
        for(int step=0;step<14;step++){
            double r=(left+right)*.5;
            if(a+r*(b+r*(c+r/6))<desired) left=r;
            else right=r;
        }
        rank=lower+right;
    }
};
inline void finish(Balance& p, Pool& pool, PairSolver& solver,double end,int maxBins=3500){
    auto &bins=pool.bins;
    if(seconds()>end || p.best<p.floorError+1e-13) return;
    sort(bins.begin(),bins.end(),[](const Bin& a,const Bin& b){return a.mask<b.mask;});
    bins.erase(unique(bins.begin(),bins.end(),[](const Bin& a,const Bin& b){return a.mask==b.mask;}),bins.end());
    shuffle(bins.begin(),bins.end(),solver.rng);
    sort(bins.begin(),bins.end(),[&](const Bin&a,const Bin&b){
        auto rank=[&](const Bin& b){
            return p.error((V()-b.x).cmax(b.x*.48),b.plus);
        };
        return rank(a)<rank(b);
    });
    int n=min<int>(bins.size(),maxBins);
    if(maxBins>4000 && bins.size()>40000) bins.resize(40000);
    vector<Triple> trips;
    vector<int> adj;
    auto split=[&](const Bin& u,const Bin&v,const Bin&w){
        return Split(p,u.x+v.x+w.x,(V()-u.x).cmax(V()-v.x).cmax(V()-w.x),
                u.plus+v.plus+w.plus,p.all^(u.mask|v.mask|w.mask));
    };
    double start=seconds(),best=p.best;
    for(int i=0;i<n;i++){
        if((i&31)==0 && (seconds()-start>(end-start)*.2 || trips.size()>1400000)) break;
        auto& u=bins[i];
        adj.clear();
        for(int j=i+1;j<n;++j) if(!(u.mask&bins[j].mask)) adj.push_back(j);
        int len=adj.size();
        for(int y=0;y<len;++y){
            int j=adj[y];
            auto& v=bins[j];
            for(int z=y+1;z<len;++z){
                int k=adj[z];
                auto& w=bins[k];
                if(v.mask&w.mask) continue;
                auto s=split(u,v,w);
                if(s.lower>=best-1e-13) continue;
                V free=s.free;
                for(int d=0;d<3;d++)free[d]=min(free[d],abs(p.avg[d]-s.center[d])+1e-5);
                trips.push_back({i,j,k,s.lower,0,countBits(s.rest),free});
            }
            if(trips.size()>1400000) break;
        }
    }
    if(trips.empty()) return;
    for(auto& t:trips) t.rate(end-seconds());
    sort(trips.begin(),trips.end(),[](const Triple&a,const Triple&b){return a.rank < b.rank;});
    cerr<<"Triples "<<trips.size()<<" first "<<1e6*trips[0].rank<<" @ "<<seconds()<<"\n";
    atomic<size_t> at{0};
    atomic<int> tries{0};
    auto run=[&](PairSolver& pairs) {
        for(;;){
            auto idx=at.fetch_add(1,memory_order_relaxed);
            if(idx>=trips.size() || seconds()>end || p.best<p.floorError+1e-13)break;
            const auto& t=trips[idx];
            if(t.lower>=p.best-1e-13) continue;
            auto& u=bins[t.i]; auto& v=bins[t.j];auto& w=bins[t.k];
            auto s=split(u,v,w);
            pairs.trySplit({u.mask,v.mask,w.mask},s,max(t.rank*2.5,1e-7));
            ++tries;
        }
    };
    if(maxBins>4000){
        PairSolver solver2(p);
        solver2.rng.seed(solver.rng());
        thread other(run,ref(solver2));
        run(solver);
        other.join();
    }else run(solver);
    cerr<<"Iterations "<<tries<<" @ "<<seconds()<<"\n";
}
