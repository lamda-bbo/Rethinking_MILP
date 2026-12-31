#pragma once
#include "price.hpp"

using BitMask=__uint128_t;
inline BitMask ones(int n){return (BitMask(1)<<n)-1;}
inline BitMask interval(int a,int b){return ones(b)^ones(a);}
inline int bitcount(BitMask v){return __builtin_popcountll(v)+__builtin_popcountll(v>>64);}
inline int bottom(BitMask v){return uint64_t(v)?__builtin_ctzll(v):64+__builtin_ctzll(v>>64);}
inline BitMask mask(const Day<int>& a){
    BitMask v=0;
    for(int i=T-1;i>=0;i--)v=(v<<1)+a[i];
    return v;
}
inline Day<int> arrayOf(BitMask v){
    Day<int>a;
    for(int i=0;i<T;i++)a[i]=(v>>i)&1;
    return a;
}
struct Pattern {
    BitMask bits=0;
    int nr=0;
    struct Run {short s,e;};
    array<Run,16> run{};
    double fees=0;
    bool init(int g,BitMask v){
        auto&u=gen[g];
        int prev=-T;
        nr=0;fees=0;bits=v;
        if(u.initial && !(v&1))return false;
        while(v){
            int s=bottom(v),e;
            e=bottom(~(v|ones(s)));
            if(nr==run.size())return false;
            run[nr++]={(short)s,(short)e};
            if(s==0 && u.initial){
                if(e<T && u.p0-u.pm>e*u.ramp+1.e-7)return false;
            }else{
                if((e-s<u.mint && e!=T) || s-prev<u.mind)return false;
                fees+=s-prev<u.window?u.hot:u.cold;
            }
            if(e<T)fees+=u.stop;
            prev=e;
            v&=~ones(e);
        }
        return true;
    }
    double value(const ThermalPrice& c)const{
        double val=fees;
        for(int i=0;i<nr;i++){
            auto [s,e]=run[i];
            val+=(!s && c.u->initial?c.initial[e]:c.val[s][e])-(e<T?c.u->stop:0.);
        }
        return val;
    }
};
struct OfferSet{
    vector<Pattern> opt;
    BitMask outage=0;
    BitMask must=0;
    map<BitMask,int> idx;
    int g;
    int add(BitMask v){
        if(v&outage || (v&must)!=must)return -1;
        auto it=idx.find(v);if(it!=idx.end())return it->second;
        Pattern p;
        if(!p.init(g,v))return -1;
        int i=opt.size();opt.push_back(p);
        return idx[v]=i;
    }
    void build(int g_,const Day<int>&start){
        g=g_;
        auto&u=gen[g];
        for(int t=0;t<T;t++){
            if(u.fixed[t]==0)outage|=BitMask(1)<<t;
            if(u.fixed[t]==1)must|=BitMask(1)<<t;
        }
        if(add(mask(start))<0)throw runtime_error("invalid initial decision");
        if(u.mint==24){
            int k=outage?bottom(outage):T;
            int e=k;
            while(e<T && ((outage>>e)&1))++e;
            for(int s=3;s<=k;s++)add(ones(s));
            for(int s=max(3,k-4);s<=k;s++)for(int t=e;t<T;t++)add(ones(s)|interval(t,T));
        }
        else if(u.initial){
            for(int s=2;s<=T;s++){
                add(ones(s));
                if(s>2 && s%4)continue;
                for(int t=s+u.mind;t<T;t+=4){
                    add(ones(s)|interval(t,T));
                    if(t<=76)add(ones(s)|interval(t,92));
                }
            }
        }else{
            add(0);
            for(int s=0;s<T;s++){
                add(interval(s,T));
                if(s%4)continue;
                for(int e=s+u.mint;e<T;e+=4)add(interval(s,e));
            }
        }
    }
    void nearby(int i){
        Pattern p=opt[i];
        for(int a=0;a<p.nr;a++){
            auto[s,e]=p.run[a];
            auto base=p.bits^interval(s,e);
            add(base);
            for(int b=max(0,s-8);b<min(int(e),s+9);b++)add(base|interval(b,e));
            for(int b=max(s+1,e-8);b<=min(T,e+8);b++)add(base|interval(s,b));
            for(int k:{-4,-2,-1,1,2,4})if(s+k>=0 && e+k<=T)add(base|interval(s+k,e+k));
        }
    }
};

constexpr int N=G+B;
using State=array<int,N>;
struct Library{
    array<OfferSet,G> units;
    array<Day<BitMask>,B> span{};
    State init(const Decisions& d){
        State s{};
        for(int g=0;g<G;g++){
            units[g].build(g,d.on[g]);
            units[g].nearby(0);
        }
        for(int j=0;j<B;j++){
            s[G+j]=d.start[j];
            for(int k=job[j].first;k<=job[j].last;k++)span[j][k]=interval(k,k+job[j].dur);
        }
        return s;
    }
    Decisions get(const State& s)const{
        Decisions d;
        for(int g=0;g<G;g++)d.on[g]=arrayOf(units[g].opt[s[g]].bits);
        for(int j=0;j<B;j++)d.start[j]=s[G+j];
        return d;
    }
};
// For fixed multipliers, all candidate patterns of a generator can
// be priced from one interval DP. A support is the sum of these conditional
// minima and the job prices, plus the contribution from the rest of the
// dispatch LP. The maximum of the supports screens proposed changes.
struct Support {
    Price price;
    double constant;
    array<Vec,N> cost;
    double eval(const State& s)const{
        double v=constant;
        for(int g=0;g<N;g++)v+=cost[g][s[g]];
        return v;
    }
    void add(const Library& lib){
        ThermalPrice tp;
        for(int g=0;g<G;g++){
            auto &list=lib.units[g].opt;auto& c=cost[g];
            if(c.size()>=list.size())continue;
            tp.init(g,price);tp.compute();
            int i=c.size();c.resize(list.size());
            for(;i<list.size();i++)c[i]=list[i].value(tp);
        }
    }
    void init(const Economic&lp,const Library&lib,const State& s){
        price.read(lp);
        finish(lp.obj(),lib,s);
    }
    void finish(double obj,const Library&lib,const State&s){
        constant=0;
        for(int j=0;j<B;j++){
            auto& c=cost[G+j];c.assign(T,0);
            for(int t=job[j].first;t<=job[j].last;t++)c[t]=price.batchValue(j,t);
        }
        add(lib);
        constant=obj-eval(s);
    }
};
