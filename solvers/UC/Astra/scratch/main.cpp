#include "search.h"

// A conservative dispatch independent of the search. Allocate reserve
// before filling the energy stack. Keeping extra MW plus reserve within
// both ramp limits also makes adjacent hours compatible.
VD initial(const Problem &p,const Plan &a){
    const auto &d=p.d;
    const auto &m=d.m;
    VD sol(m.vars.size());
    for(int i=0;i<p.n;i++)p.gens[i].populate(a[i],sol);
    for(int t=0;t<T;t++){
        double demand=d.load[t],reserve=d.res[t];
        vector<pair<double,int>> bids;
        VD head(d.ng);
        for(int i=0;i<d.ng;i++)if(on(a[i],t)){
            auto &g=p.gens[i];auto &s=g.u.h[t];
            auto &o=g.offer(a[i],t);
            double lo=o.lo-s.lo;
            double hi=min({o.cap-s.lo,s.up,s.down});
            double r=min(reserve,max(0.,hi-lo));reserve-=r;
            sol[s.r]=r;sol[s.p]=o.lo;demand-=o.lo;
            head[i]=max(0.,min(o.top-o.lo,hi-lo-r));
            for(int v:s.x){
                sol[v]=min(m.vars[v].hi,lo);lo-=sol[v];
                bids.emplace_back(m.vars[v].c,v);
            }
        }
        sort(bids.begin(),bids.end());
        for(auto [c,v]:bids){
            int i=m.vars[v].i;
            double add=max(0.,min({m.vars[v].hi-sol[v],head[i],demand}));
            sol[v]+=add;sol[d.g[i].h[t].p]+=add;head[i]-=add;demand-=add;
        }
        if(reserve>1e-7||demand< -1e-7)return {};
        if(demand>0){
            double available=0;
            for(int v:d.shed[t])available+=m.vars[v].hi;
            if(available<demand-1e-7)return {};
            if(available>0)for(int v:d.shed[t])sol[v]=m.vars[v].hi*demand/available;
        }
    }
    return sol;
}

void seed(const Problem &p,Incumbent &best){
    Plan a=p.init();
    auto attempt=[&](){
        VD sol=initial(p,a);
        if(sol.empty())return false;
        p.net.fillNetwork(sol);
        return best.publish(p.m,p.m.validate(sol),a,sol);
    };
    if(attempt())return;

    // A low-load hour may require shutdowns. Start instead from the
    // minimum required commitment, adding units with ample headroom.
    vector<pair<double,int>> reserve;
    for(int i=0;i<p.n;i++){
        auto &g=p.gens[i];auto &s=g.u.h[0];
        a[i]=g.u.mustOn;
        if(g.u.initMin>0)a[i]|=1;
        double r=min(s.hi-s.lo,s.down);
        if(r>0&&a[i]!=full)reserve.emplace_back((s.lo+.001)/r,i);
    }
    if(attempt())return;
    sort(reserve.begin(),reserve.end());
    for(auto [ratio,i]:reserve){
        Mask old=a[i];a[i]=full;
        bool room=true;
        for(int t=0;t<T;t++){
            double need=p.d.load[t];
            for(int j=0;j<p.n;j++)need-=p.gens[j].offer(a[j],t).lo;
            if(need<0){room=false;break;}
        }
        if(!room)a[i]=old;
        else if(attempt())return;
    }
}

int main(int argc,char **argv) {
    if(argc!=3)return 2;
    // Linux steady_clock and the supplied deadline share CLOCK_MONOTONIC.
    if(auto e=getenv("MEB_CASE_DEADLINE"))deadline=atof(e)-1.5;
    Model m; m.read(argv[1]);
    Data d(m);
    Network net(d);
    Problem prob(net);
    Incumbent best(argv[2]);
    seed(prob,best);
    Search search(prob,best);
    search.sync();
    search.run();
}
