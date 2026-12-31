#pragma once
#include "schedule.h"
// The uncongested merit order provides a quick score for a plan and
// estimates of the cost of changing one unit. Prefix sums of quantity
// and cost allow a trial offer to be inserted without re-sorting.
struct Stack {
    double fixed=0,need=0,slack=0,avail=0,price=1000,pen=2000;
    vector<Segment> seg;
    VD q,c;
    void build(double load,double res,double cost){
        fixed=0;need=load;slack=-res;avail=0;price=cost;seg.clear();
    }
    void add(const Offer &o){
        fixed+=o.fixed;need-=o.lo;slack+=o.cap-o.lo;avail+=o.top-o.lo;
        for(auto &piece:o.seg)seg.push_back(piece);
    }
    void finish(){
        sort(seg.begin(),seg.end(),[](auto &a,auto &b){return a.c<b.c;});
        q.resize(seg.size()+1);c.resize(q.size());
        q[0]=0;c[0]=0;
        for(int j=0;j<(int)seg.size();j++){
            q[j+1]=q[j]+seg[j].w;c[j+1]=c[j]+seg[j].w*seg[j].c;
        }
    }
    double mc(double demand)const{
        if(demand<=0)return 0;
        if(demand>=avail)return c.back();
        auto it=lower_bound(q.begin(),q.end(),demand);
        int i=it-q.begin()-1;
        if(i>=(int)seg.size())return c.back();
        return c[i]+(demand-q[i])*seg[i].c;
    }
    double eval(const Offer &o)const{
        double left=need-o.lo,free=slack+o.cap-o.lo;
        double sum=avail+o.top-o.lo;
        double take=max(0.,min({left,free,sum}));
        double base=fixed+o.fixed+max(0.,left-take)*price+pen*(max(0.,-left)+max(0.,-free));
        for(auto &s:o.seg){
            if(take<=0)break;
            int k=lower_bound(seg.begin(),seg.end(),s.c,[](auto &a,double c){return a.c<c;})-seg.begin();
            if(q[k]>=take)break;
            double used=min(take-q[k],s.w);
            base+=used*s.c;take-=used;
        }
        return base+mc(take);
    }
};
struct Merit {
    const Problem &p;
    const Data &d;
    array<Stack,T> stack;
    Merit(const Problem &p):p(p),d(p.d){}
    void build(const Plan &a,int skip=-1){
        for(int t=0;t<T;t++)stack[t].build(d.load[t],d.res[t],d.m.vars[d.shed[t][0]].c);
        for(int i=0;i<p.n;i++)if(i!=skip)for(Mask bits=a[i];bits;bits&=bits-1){
            int t=__builtin_ctzll(bits);
            stack[t].add(p.gens[i].offer(a[i],t));
        }
        for(auto &s:stack)s.finish();
    }
    double score(const Plan &a){
        build(a);double cost=0;
        for(auto &s:stack)cost+=s.eval(Offer());
        for(int i=0;i<p.n;i++)cost+=p.gens[i].startCost(a[i]);
        return cost;
    }
    double improve(Plan &a,int i){
        build(a,i);
        auto &g=p.gens[i]; OCost cost{};
        double before=g.startCost(a[i]);
        for(int t=0;t<T;t++){
            for(int j=0;j<(g.locked?3:5);j++)cost[t][j]=stack[t].eval(g.opt[t][j]);
            before+=cost[t][g.mode(a[i],t)];
        }
        auto ch=g.best(cost);
        if(before>ch.value+1e-6){
            a[i]=ch.mask;
            return before-ch.value;
        }
        return 0;
    }
};
