#include "model.h"
using Bits = __uint128_t;
static mt19937_64 rng(1293451);
static Bits bit(int i) {return Bits(1)<<i;}
static int first(Bits x) {
    return uint64_t(x)?__builtin_ctzll((uint64_t)x):64+__builtin_ctzll(uint64_t(x>>64));
}
struct Fill {
    V added;
    Bits ids=0;
};

// A plan fixes the bins that contain a large item. The other bins
// have a common mean shortage. Using this mean in both terms of the
// objective gives a lower bound on the cost of completing a plan.
struct Plan {
    vector<Fill> f;
    double score;
    V peak,mean;
    Plan(): f(a.h) {calc();}
    void calc() {
        V x=a.target*a.bins-a.total,mx,sd;
        for(int i=0;i<a.h;i++) {
            V d=a.target-a.x[a.large[i]]-f[i].added;
            x=x-d; sd=sd+d.pos(); mx=mx.vmax(d);
        }
        mean=x*(1./a.m);
        peak=mx;
        score=a.price.dot(sd+x.pos())+a.mxprice.dot(mx.vmax(mean));
    }
    Bits occupied(int except=-1) const {
        Bits occ=0;
        for(int i=0;i<a.h;i++) if(i!=except) occ|=f[i].ids;
        return occ;
    }
    Solution bins() const {
        Solution s(a.bins);
        for(int i=0;i<a.h;i++) {
            s[i].push_back(a.large[i]);
            for(Bits y=f[i].ids;y;y&=y-1) s[i].push_back(first(y));
        }
        return s;
    }
    vector<int> bulk() const {
        vector<int> list;
        Bits used=occupied();
        for(int i:a.small) if(!(used&bit(i))) list.push_back(i);
        return list;
    }
};
// Obtain a good initial upper bound for the relaxed plan search by
// repeatedly changing the complementary set in one bin at a time.
static vector<Fill> options;
void init() {
    options.push_back({});
    for(int i:a.small) {
        options.push_back({a.x[i],bit(i)});
        for(int j:a.small) if(j<i) {
            V v=a.x[i]+a.x[j];
            if(v.sum()>0.40) continue;
            options.push_back({v,bit(i)|bit(j)});
            for(int k:a.small) if(k<j && v.sum()+a.x[k].sum()<0.31)
                options.push_back({v+a.x[k],bit(i)|bit(j)|bit(k)});
        }
    }
}
Plan improve(Plan p, bool diversify) {
    vector<int> order(a.h);
    iota(order.begin(),order.end(),0);
    for(int pass=0;pass<20;pass++) {
        shuffle(order.begin(),order.end(),rng);
        bool moved=false;
        for(int b:order) {
            Bits used=p.occupied(b);
            V x=a.target*a.bins-a.total,mx,sd;
            for(int i=0;i<a.h;i++) if(i!=b) {
                V d=a.target-a.x[a.large[i]]-p.f[i].added;
                x=x-d; sd=sd+d.pos(); mx=mx.vmax(d);
            }
            V need=a.target-a.x[a.large[b]];
            double low=1e100;
            Fill bf;
            for(auto& g:options) if(!(g.ids&used)) {
                V d=need-g.added;
                V rem=x-d;
                double cost=a.mxprice.dot(mx.vmax(d).vmax(rem*(1./a.m)))+a.price.dot(d.pos()+rem.pos());
                if(diversify && pass==0) cost+=rng()*(6.0/18446744073709551616.);
                if(cost<low) {low=cost; bf=g;}
            }
            if(p.f[b].ids!=bf.ids) moved=true;
            p.f[b]=bf;
        }
        if(!moved && pass) break;
    }
    p.calc();
    return p;
}

// Keep large items and their complements fixed. Balance the other bins
// by a greedy construction followed by a descent on average squared error.
void local(const Plan& p) {
    Solution s=p.bins();
    vector<int> list=p.bulk();
    shuffle(list.begin(),list.end(),rng);
    if(rng()%2) sort(list.begin(),list.end(),[](int i,int j){return a.x[i].sum()>a.x[j].sum();});
    vector<V> err(a.bins,p.mean-a.target);
    for(int i:list) {
        int j=a.h;
        for(int k=a.h+1;k<a.bins;k++) if(err[k].dot(a.x[i])<err[j].dot(a.x[i])) j=k;
        err[j]=err[j]+a.x[i];
        s[j].push_back(i);
    }
    for(int pass=0;pass<500;pass++) {
        double delta=-1.e-20;
        int u=-1,v=-1,b1=-1,b2=-1;
        for(int j=a.h;j<a.bins;j++) for(int k=j+1;k<a.bins;k++) {
            V diff=err[j]-err[k];
            for(int y=-1;y<(int)s[k].size();y++) {
                V w=(y<0? V{}:a.x[s[k][y]]);
                for(int x=(y<0?0:-1);x<(int)s[j].size();x++) {
                    V t=w-(x<0? V{}:a.x[s[j][x]]);
                    double test=t.dot(diff+t);
                    if(test<delta) { delta=test; u=x; v=y; b1=j; b2=k; }
                }
            }
        }
        if(b1<0) break;
        auto transfer=[&](int j,int k,int x){
            if(x<0) return;
            int i=s[j][x];
            s[j].erase(s[j].begin()+x); s[k].push_back(i);
            err[j]=err[j]-a.x[i]; err[k]=err[k]+a.x[i];
        };
        transfer(b1,b2,u); transfer(b2,b1,v);
    }
    offer(s);
}

#include "anchor.h"
#include "bulk.h"
#include "general.h"
int main(int argc,char** argv) {
    if(argc!=4) return 2;
    // The wrapper includes reading, initialisation and writing in the
    // budget. Leave a margin for process startup and the final write.
    deadline=startTime+atof(argv[3])-1.5;
    input.read(argv[1],argv[2]);
    if(!a.extract(input)) {
        generalSearch(deadline);
        return 0;
    }

    Plan p;
    local(p);
    if(best>=1e99) generalSearch(min(deadline,now()+1.));
    init();
    for(int run=0;run<100 && !done();run++) {
        Plan trial=improve(Plan(),run>0);
        if(trial.score<p.score) p=trial;
        if(run<4) local(p);
    }
    {
        Enum search(p);
        search.run(min(deadline,now()+25));
        p=search.winner;
        cerr<<"plan "<<p.score<<" mean "<<p.mean<<" max "<<p.peak
            <<" enumeration_complete "<<!search.stopped<<"\n";
    }

    local(p);
    if(a.m==5 && best<1e99) Bulk(p).run();
    else generalSearch(deadline);
    cerr<<"best plan "<<p.score<<" best solution "<<best<<"\n";
    return 0;
}
