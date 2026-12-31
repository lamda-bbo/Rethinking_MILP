// Assign large items first, using a divisible relaxation for all other bins.
// Find candidate bins by meeting subsets of the remaining items, combine
// disjoint candidates, then optimize the last two bins jointly.
#include "bulk.hpp"
#include "triples.hpp"

// Near ties in the relaxation can favor quite different residual
// packing problems. Estimate the extra error for the tight resources.
double likelyCost(const Instance& in,const Anchor& a) {
    V avg=a.state.remaining/in.m, slack=a.state.worst.cmax(avg)-avg;
    double lo=0,hi=.001;
    for(int it=0;it<40;it++) {
        double r=(lo+hi)*.5,vol=1;
        for(int k=0;k<3;k++) vol*=max(r,min(slack[k],abs(avg[k])));
        if(vol<1.4e-18) lo=r;
        else hi=r;
    }
    return a.cost+(V(hi)-slack).pos().dot(in.c);
}
Anchor chooseAnchor(const Instance& in,double end) {
    AnchorSearch search(in,end);
    auto best=search.solve();
    if(in.m==5 && best.cost!=INF && seconds()<end && !search.stopped) {
        double expected=likelyCost(in,best);
        if(expected-best.cost>1e-5) {
            auto candidates=search.alternatives(expected-best.cost,min(end,seconds()+.25));
            for(auto& a:candidates) if(likelyCost(in,a)<expected-1e-10) {
                expected=likelyCost(in,a);
                best=a;
            }
        }
    }
    return best;
}

void five(Balance& p,double end) {
    Pool pool(p);
    PairSolver solver(p);
    int n=p.ids.size();
    auto done=[&]{return p.best<=p.floorError+1e-13 || seconds()>=end;};
    // Get complete assignments at successively finer resolutions.
    pool.batch(max(32,n-64),6,round(n*.2),1800000,end);
    finish(p,pool,solver,min(end,seconds()+.6));
    if(done())return;
    pool.batch(max(35,n-64),7,round(n*.2-.25),45000000,end);
    finish(p,pool,solver,min(end,seconds()+.7));
    int tight=0;
    for(int k=0;k<3;k++) tight+=min(p.slack[k],abs(p.avg[k]))<1e-6;
    if(tight<2) {
        for(int i=0;i<3 && !done() && seconds()<end-2;i++) {
            pool.batch(max(38+(i>0),n-64),7,round(n*.2)-int(i==1),38000000,end);
            finish(p,pool,solver,min(end,seconds()+1.4),8000);
        }
    }
    // Generate complementary subsets with a larger fingerprint table.
    // Allocate a separate time allowance to the final two-bin splits.
    for(int pass=0;!done() && end-seconds()>30 && pass<5;pass++) {
        double now=seconds(),left=end-now;
        bool large=left>=92;
        int L=large?44:40, K=large?9:8;
        int low=clamp(int(round(n*.2))-K-2,6,9);
        int high=min(10,low+3);
        double reserve=large?20:5;
        double probes=clamp((left-reserve)*5.5e7,2e8,1.35e10);
        double deadline=now+left*(large?.70:.66);
        bulk::batch(pool,L,K,low,high,probes,deadline,reserve);
        if(done())return;
        finish(p,pool,solver,end,20000);
    }
}

// For other bin counts, optimize one pair at a time. The next
// assignment minimizes squared deviations, so it can move even when
// the worst deficit is on a different pair.
void rebalance(Balance& p,double end) {
    int m=p.in.m;
    if(m<2 || int(p.packing.size())!=m)return;
    PairSolver pairs(p);
    vector<Mask> bins=p.packing;
    int last=-1;
    for(int step=0;seconds()<end && p.best>1e-13;++step){
        if(m>2 && step && step%(4*m)==0){
            bins=p.packing;
            for(int j=0;j<m;++j){
                int a=pairs.rng()%m,b=pairs.rng()%m;
                if(a!=b && countBits(bins[a])>1) {
                    uint32_t r=pairs.rng()%countBits(bins[a]);
                    Mask t=bins[a];
                    while(r--) t&=t-1;
                    Mask x=bitFor(firstBit(t));
                    bins[a]^=x;
                    bins[b]|=x;
                }
            }
        }
        int a=0,b=1;
        double priority=-1;
        vector<V> load;
        for(auto mask:bins) load.push_back(p.sum(mask)-p.target);
        for(int i=0;i<m;i++) for(int j=i+1;j<m;j++){
            if(m>2 && last==i*m+j) continue;
            V d=load[i]-load[j];
            double merit=(1e-13+d.dot(d))*(8+pairs.rng()%40);
            if(merit>priority) {priority=merit;a=i;b=j;}
        }
        last=a*m+b;
        V total,mx;
        double extra=0;
        vector<Mask> chosen;
        for(int i=0;i<m;i++) if(i!=a && i!=b) {
            chosen.push_back(bins[i]);
            total+=load[i];
            mx=mx.cmax(V()-load[i]);
            extra+=p.extra(load[i]);
        }
        Mask rest=bins[a]|bins[b];
        Split split(p,total,mx,extra,rest);
        if(m==2 && step%2){
            pairs.trySplit(chosen,split,p.best);
        } else {
            pairs.trySplit(chosen,split,p.best,&bins[a]);
            bins[b]=rest^bins[a];
        }
        if(m==2 && step>=12 && countBits(rest)<=46)break;
    }
}

int main(int argc,char**argv) {
    Instance in;
    if(!in.read()) return 1;
    double end=argc>1?atof(argv[1]):290;
    Anchor a=chooseAnchor(in,end*.25);
    if(a.cost==INF) return 1;
    Balance p(in,a);
    cerr<<"Anchor "<<a.cost<<" max "<<a.state.worst<<" avg "<<p.avg<<" slack "<<p.slack<<"\n";
    p.initial();
    if(in.m==5 && p.ids.size()>=70 && p.ids.size()<=104) five(p,end);
    else rebalance(p,end);
}
