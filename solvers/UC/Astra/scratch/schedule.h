#pragma once
#include "network.h"
// Element i is a bit set of the hours when generator i runs.
using Plan=vector<Mask>;
struct Segment {
    double c,w;
    int var;
};
struct Offer {
    double lo=0,cap=0,top=0,fixed=0;
    vector<Segment> seg;
    double priced(double price,double capacity)const{
        double c=fixed-price*lo-capacity*cap;
        for(auto &piece:seg){
            if(piece.c>=price)break;
            c+=(piece.c-price)*piece.w;
        }
        return c;
    }
};
using OCost=array<array<double,5>,T>;
struct Choice {
    double value;
    Mask mask;
};
struct Support {
    double budget;
    Mask canOn=0,canOff=0,canStart=1,canStop=1;
    void allow(Mask mask){
        canOn|=mask;canOff|=full^mask;
        canStart|=mask&~(mask<<1);
        canStop|=(full^mask)&(mask<<1);
    }
};
struct Generator {
    const Unit &u;
    const Model &m;
    int bus,id=-1;
    bool locked,constant,ramp=false;
    // Mode 0 is off. On modes use 1 plus 1 for a start and 2 if this
    // hour is the last before a stop. These five cases suffice for the
    // per-hour constraints, leaving the time links to dispatch.
    array<array<Offer,5>,T> opt{};
    array<array<double,T+1>,T> startup{};
    Generator(const Unit &g,const Model &model):u(g),m(model),bus(g.bus){
        locked=(u.cannotStop&suffix(1))==suffix(1);
        constant=u.mustOn==full||!u.h[0].hi;
        for(int t=0;t<T;t++){
            auto &s=u.h[t];
            if((t&&s.up<s.hi-s.lo-1e-9)||s.down<s.hi-s.lo-1e-9)ramp=true;
            for(int j=0;j<=t;j++){
                int k=startType(s,j?bit(j-1):0);
                startup[t][j]=m.vars[s.y].c+(k<0?0:m.vars[k].c);
            }
            for(int j=1;j<=4;j++){
                Offer &o=opt[t][j];
                bool starts=(j-1)&1,stops=(j-1)&2;
                double minX=t?0:u.initMin;
                o.lo=s.lo+minX;
                o.fixed=s.onlineCost;
                o.cap=s.hi-(starts?s.sy:0);
                if(t==0||starts)o.cap=min(o.cap,s.lo+s.up);
                if(stops)o.cap=min(o.cap,s.lo+s.down);
                double maxX=max(minX,min(o.cap,s.hi-(stops?s.sz:0))-s.lo);
                o.top=o.lo;
                for(int v:s.x){
                    auto &x=m.vars[v];
                    double lo=min(x.hi,minX),hi=min(x.hi,maxX);
                    if(hi-lo>1e-10){o.seg.push_back({x.c,hi-lo,v});o.top+=hi-lo;}
                    o.fixed+=lo*x.c;
                    minX-=lo;maxX-=hi;
                }
            }
        }
    }
    int startType(const Slot &s,Mask history)const {
        int k=-1;
        for(int j=0;j<(int)s.k.size();j++)
            if((s.allow[j]==full||(s.allow[j]&history)) && (k<0 || m.vars[s.k[j]].c<m.vars[k].c))k=s.k[j];
        return k;
    }
    int mode(Mask mask,int t)const {
        if(!on(mask,t))return 0;
        bool y=!(t?on(mask,t-1):u.init);
        bool z=t+1<T&&!on(mask,t+1);
        return 1+y+2*z;
    }
    const Offer &offer(Mask mask,int t)const{return opt[t][mode(mask,t)];}
    Mask starts(Mask mask)const{return mask&~((mask<<1)|u.init);}
    Mask stops(Mask mask)const{return full&~mask&((mask<<1)|u.init);}
    double startCost(Mask mask)const{
        Mask z=stops(mask);
        double c=0;
        for(Mask y=starts(mask);y;y&=y-1){
            int t=__builtin_ctzll(y);
            Mask h=z&(bit(t)-1);
            c+=startup[t][h?64-__builtin_clzll(h):0];
        }
        return c;
    }
    void populate(Mask mask,VD &sol)const{
        auto y=starts(mask),z=stops(mask);
        for(int t=0;t<T;t++){
            auto &s=u.h[t];
            sol[s.u]=on(mask,t);
            sol[s.z]=on(z,t);
            sol[s.y]=on(y,t);
            if(on(y,t)){
                int k=startType(s,z);
                if(k>=0)sol[k]=1;
            }
        }
    }
    // Find a minimum-cost path through alternating runs of on and off
    // hours. c excludes start-up costs. Prefix sums give O(1) interval
    // costs and the last stop determines the cheapest eligible start.
    // For a unit that cannot shut down, scan the possible start times.
    Choice best(const OCost &c,Mask must=0,Mask forbid=0,Support *support=nullptr,
                Mask noStart=0,Mask noStop=0)const {
        must|=u.mustOn;
        if(locked){
            double tail=0,head=0,choices[T+1];
            for(int t=0;t<T;t++)head+=c[t][0];
            Choice ret{must?INF:head,0};
            if(support)choices[T]=ret.value;
            int first=forbid?64-__builtin_clzll(forbid):0;
            for(int t=T-1;t>=first;t--){
                head-=c[t][0];
                if(support)choices[t]=INF;
                if((must&(bit(t)-1))==0&&!on(noStart,t)){
                    double v=tail+head;
                    if(!t && u.init)v+=c[t][1];
                    else v+=c[t][2]+startup[t][t&&u.init?1:0];
                    if(support)choices[t]=v;
                    if(v<ret.value)ret={v,suffix(t)};
                }
                tail+=c[t][1];
            }
            if(support)for(int t=first;t<=T;t++)if(choices[t]<=ret.value+support->budget)support->allow(suffix(t));
            return ret;
        }
        double cost[T+1]={},off[T+1]={};
        for(int t=0;t<T;t++){
            cost[t+1]=cost[t]+c[t][1];
            off[t+1]=off[t]+c[t][0];
        }
        Choice start[T],stop[T+1],ret{INF,0};
        for(int t=0;t<=T;t++){
            Mask prefix=bit(t)-1;
            auto &st=stop[t];st={INF,0};
            if(t==T||!on(u.cannotStop|noStop,t)){
                if(u.init&&!(forbid&prefix)){
                    double v=cost[t]+((t&&t<T)?c[t-1][3]-c[t-1][1]:0);
                    st={v,prefix};
                }
                int last=(t==T?t-1:t-u.h[t].upTime);
                for(int b=last;b>=0;b--){
                    Mask run=prefix&suffix(b);
                    if(run&forbid)break;
                    double v=start[b].value;
                    if(t==b+1&&t<T)v+=c[b][4];
                    else {
                        v+=c[b][2]+cost[t]-cost[b+1];
                        if(t<T)v+=c[t-1][3]-c[t-1][1];
                    }
                    if(v<st.value)st={v,start[b].mask|run};
                }
                double v=st.value+off[T]-off[t];
                if(!(must&suffix(t))&&v<ret.value)ret={v,st.mask};
            }
            if(t==T)break;
            auto &a=start[t];a={INF,0};
            if(!u.init&&!(must&prefix)){
                a={off[t]+startup[t][0],0};
                if(!(must&suffix(t))&&off[T]<ret.value)ret={off[T],0};
            }
            if(!on(forbid|noStart,t)){
                for(int b=t-u.h[t].downTime;b>=0;b--){
                    if(must&(prefix&suffix(b)))break;
                    double v=stop[b].value+off[t]-off[b]+startup[t][b+1];
                    if(v<a.value)a={v,stop[b].mask};
                }
            }else a.value=INF;
        }
        if(support&&ret.value<INF/2){
            // Back-propagate admissible prefix costs through the same
            // interval graph. This recovers the union of possible states
            // in every hour without enumerating all on/off sequences.
            double ls[T+1],la[T+1],limit=ret.value+support->budget;
            for(int t=0;t<=T;t++){
                ls[t]=la[t]=-INF;
                if(!(must&suffix(t))&&stop[t].value+off[T]-off[t]<=limit){
                    ls[t]=limit-off[T]+off[t];
                    support->canOff|=suffix(t);
                }
            }
            if(!u.init&&!must&&off[T]<=limit)support->allow(0);
            for(int t=T;t>=0;t--){
                Mask prefix=bit(t)-1;
                if(t<T&&la[t]>-INF/2&&!on(forbid|noStart,t)){
                    support->canStart|=bit(t);
                    if(!u.init&&!(must&prefix)&&off[t]+startup[t][0]<=la[t])support->canOff|=prefix;
                    for(int b=t-u.h[t].downTime;b>=0;b--){
                        auto interval=prefix&suffix(b);
                        if(must&interval)break;
                        double v=la[t]-off[t]+off[b]-startup[t][b+1];
                        if(stop[b].value<=v){
                            ls[b]=max(ls[b],v);
                            support->canOff|=interval;
                        }
                    }
                }
                if(ls[t]<=-INF/2)continue;
                if(t<T)support->canStop|=bit(t);
                if(u.init&&!(forbid&prefix)){
                    double v=cost[t]+((t&&t<T)?c[t-1][3]-c[t-1][1]:0);
                    if(v<=ls[t])support->canOn|=prefix;
                }
                int last=t==T?t-1:t-u.h[t].upTime;
                for(int b=last;b>=0;b--){
                    Mask interval=prefix&suffix(b);
                    if(forbid&interval)break;
                    double v=ls[t];
                    if(t==b+1&&t<T)v-=c[b][4];
                    else {
                        v-=c[b][2]+cost[t]-cost[b+1];
                        if(t<T)v-=c[t-1][3]-c[t-1][1];
                    }
                    if(start[b].value<=v){
                        la[b]=max(la[b],v);
                        support->canOn|=interval;
                    }
                }
            }
        }
        return ret;
    }
};
struct Problem {
    const Network &net;
    const Data &d;
    const Model &m;
    vector<Generator> gens;
    VI change,moveOn;
    int n;
    Problem(const Network &network):net(network),d(net.d),m(d.m),n(d.ng){
        gens.reserve(n);
        for(int i=0;i<n;i++){
            auto &g=gens.emplace_back(d.g[i],m);g.id=i;
            if(!g.constant)change.push_back(i);
            if(!g.constant&&!g.locked)moveOn.push_back(i);
        }
    }
    Plan init()const{
        Plan a(n);
        for(int i=0;i<n;i++)a[i]=d.g[i].init?full:0;
        return a;
    }
};
