#pragma once
#include "market.h"
#include "tableau.h"
struct GridCut {
    int t,id,over;
    double rhs,fee;
    mutable double hint=0;
    VD h;
    VI buses;
    GridCut(const Network &net,int t,int id):t(t),id(id),h(net.nb){
        auto &l=net.lim[t][id];
        over=l.o;
        rhs=-l.excess(net.base[t]);
        fee=net.m.vars[net.d.ov[t][over]].c;
        for(int b=0;b<net.nb;b++){
            h[b]=l.value(net.H[b]);
            if(net.m.vars[net.d.shed[t][b]].hi>0)buses.push_back(b);
        }
        sort(buses.begin(),buses.end(),[&](int i,int j){return h[i]<h[j];});
    }
};
struct Grid {
    const Problem &p;
    const Data &d;
    const Network &net;
    vector<GridCut> cuts;
    vector<VI> watched;
    Plan activate;
    Grid(const Problem &p):p(p),d(p.d),net(p.net),watched(T),activate(p.n){
        for(int i:p.moveOn){
            auto &g=p.gens[i];
            if(g.ramp&&!g.u.h[0].x.empty()&&p.m.vars[g.u.h[0].x.back()].c>33)activate[i]=full;
        }
    }
    bool watch(int t,int j){
        for(int k:watched[t])if(cuts[k].id==j)return false;
        watched[t].push_back(cuts.size());
        cuts.emplace_back(net,t,j);
        return true;
    }
    int check(int t,const VD &inj,double margin=0){
        auto f=net.flows(t,inj);
        auto &ls=net.lim[t];
        VD viol(d.nf,-margin);
        VI ids(d.nf,-1);
        for(int k=0;k<(int)ls.size();k++){
            auto &l=ls[k]; double v=l.excess(f);
            if(v>viol[l.o])viol[l.o]=v,ids[l.o]=k;
        }
        int add=0;
        for(int k:ids)if(k>=0&&watch(t,k))add++;
        return add;
    }
    int check(const VD &sol,double margin=0){
        int n=0;
        for(int t=0;t<T;t++){
            VD inj(d.nb);
            for(auto &u:d.g)inj[u.bus]+=sol[u.h[t].p];
            for(int b=0;b<d.nb;b++)inj[b]+=sol[d.shed[t][b]];
            n+=check(t,inj,margin);
        }
        return n;
    }
};
// Fix the binary variables and solve economic dispatch. Ramp and spinning
// reserve constraints are separated at candidate dispatches. For a given
// output trajectory the individual reserve has three upper bounds. The sum
// of their minima is the maximum reserve available to the operator.
struct Dispatch {
    Grid &grid;
    const Problem &p;
    const Data &d;
    const Model &m;
    const Plan &a;
    Tableau lp;
    struct Column {
        int k,v,i,bus;
    };
    array<vector<Column>,T> cols;
    array<VI,T> shedding;
    array<double,T> fixed{},cap{};
    vector<VD> production;
    VD x;
    double cost=INF;
    Dispatch(Grid &grid,const Plan &plan):grid(grid),p(grid.p),d(p.d),m(d.m),a(plan),production(T,VD(p.n)){}
    void setup(){
        lp.value=0;
        for(int i=0;i<p.n;i++)if(a[i])lp.value+=p.gens[i].startCost(a[i]);
        for(int t=0;t<T;t++){
            Stack s;
            s.build(d.load[t],d.res[t],m.vars[d.shed[t][0]].c);
            for(int i=0;i<p.n;i++)if(on(a[i],t)){
                const auto &g=p.gens[i];
                const auto &o=g.offer(a[i],t);
                s.add(o);
                fixed[t]+=o.lo;cap[t]+=o.cap;
            }
            s.finish();
            double marginal=s.price;
            if(s.need<=1e-8)marginal=0;
            else for(int j=0;j<(int)s.seg.size();j++)if(s.q[j+1]>=s.need-1e-8){marginal=s.seg[j].c;break;}
            lp.value+=s.fixed+s.need*marginal;
            for(auto &v:s.seg){
                int k=lp.variable(v.c-marginal,v.w);
                int i=m.vars[v.var].i;
                cols[t].push_back({k,v.var,i,p.gens[i].bus});
            }
            VI bus;
            if(grid.watched[t].empty()){
                bus.resize(d.nb);iota(bus.begin(),bus.end(),0);
                partial_sort(bus.begin(),bus.begin()+min(16,d.nb),bus.end(),[&](int i,int j){return d.demand[t][i]>d.demand[t][j];});
                double quantity=0;
                for(int k=0;k<min(16,d.nb);k++)quantity+=m.vars[d.shed[t][bus[k]]].hi;
                int count=min(16,d.nb);
                double target=d.load[t]+d.res[t]-cap[t]+200.;
                while(count<d.nb&&quantity<target)quantity+=m.vars[d.shed[t][bus[count++]]].hi;
                bus.resize(count);
            }else{
                for(int j:grid.watched[t]){
                    auto &l=grid.cuts[j];double left=max(200.,d.load[t]-cap[t]+d.res[t]+100.);
                    for(int b:l.buses){
                        bus.push_back(b);left-=m.vars[d.shed[t][b]].hi;
                        if(left<0)break;
                    }
                }
                sort(bus.begin(),bus.end());bus.erase(unique(bus.begin(),bus.end()),bus.end());
            }
            for(int b:bus){
                int v=d.shed[t][b];auto &var=m.vars[v];
                if(!var.hi)continue;
                int k=lp.variable(var.c-marginal,var.hi);
                cols[t].push_back({k,v,-1,b});shedding[t].push_back(k);
            }
        }
        for(int t=0;t<T;t++){
            VD row(lp.n,0.);
            for(auto &j:cols[t])row[j.k]=1;
            lp.constraint(move(row),d.load[t]-fixed[t],true);
        }
        map<pair<int,int>,int> over;
        for(auto &l:grid.cuts){
            int t=l.t;
            auto [it,insert]=over.emplace(make_pair(t,l.over),lp.n);
            if(insert)lp.variable(l.fee);
            VD row(lp.n);
            for(auto &j:cols[t])row[j.k]=l.h[j.bus];
            row[it->second]=-1;
            double rhs=l.rhs;
            for(int i=0;i<p.n;i++)if(on(a[i],t)){
                const auto &g=p.gens[i];
                rhs-=l.h[g.bus]*g.offer(a[i],t).lo;
            }
            lp.constraint(move(row),rhs);
        }
    }
    double extra(int i,int t)const{
        return production[t][i]-(on(a[i],t)?d.g[i].h[t].lo:0);
    }
    void putX(VD &row,double &rhs,int i,int t,double c)const{
        if(!on(a[i],t))return;
        if(!t)rhs-=c*d.g[i].initMin;
        for(auto &j:cols[t])if(j.i==i)row[j.k]+=c;
    }
    bool solve(){
        setup();
        for(int it=0;it<50;it++){
            if(!lp.optimize(2000))return false;
            x=lp.point();
            for(int t=0;t<T;t++){
                for(int i=0;i<p.n;i++)if(on(a[i],t))production[t][i]=p.gens[i].offer(a[i],t).lo;
                for(auto &j:cols[t])if(j.i>=0)production[t][j.i]+=x[j.k];
            }
            bool change=false;
            for(int t=0;t<T;t++){
                double deficit=d.load[t]+d.res[t]-cap[t];
                for(int k:shedding[t])deficit-=x[k];
                vector<pair<int,int>> limited;
                for(int i:p.moveOn)if(p.gens[i].ramp&&on(a[i],t)){
                    auto &s=d.g[i].h[t];
                    double mx=p.gens[i].offer(a[i],t).cap-s.lo;
                    double bound=mx;
                    int b=t;
                    if(t&&extra(i,t-1)+s.up<bound)bound=extra(i,t-1)+s.up,b=t-1;
                    if(t+1<T&&extra(i,t+1)+s.down<bound)bound=extra(i,t+1)+s.down,b=t+1;
                    if(b!=t){
                        limited.emplace_back(i,b);deficit+=mx-bound;
                        if(extra(i,t)>bound+1e-7){
                            grid.activate[i]|=bit(b);
                            double rhs=b<t?s.up:s.down;
                            VD row(lp.n);
                            putX(row,rhs,i,t,1);
                            putX(row,rhs,i,b,-1);
                            lp.constraint(move(row),rhs);change=true;
                        }
                    }
                }
                if(deficit>1e-7){
                    VD row(lp.n);
                    for(int k:shedding[t])row[k]=-1;
                    double rhs=cap[t]-d.load[t]-d.res[t];
                    for(auto [i,b]:limited){
                        grid.activate[i]|=bit(b);
                        auto &s=d.g[i].h[t];
                        rhs+=(b<t?s.up:s.down)+s.lo-p.gens[i].offer(a[i],t).cap;
                        putX(row,rhs,i,b,-1);
                    }
                    lp.constraint(move(row),rhs);change=true;
                }
            }
            if(change)continue;
            cost=lp.value;
            return true;
        }
        return false;
    }
    VD output()const{
        VD sol(m.vars.size());
        for(int i=0;i<p.n;i++){
            auto &g=p.gens[i];
            g.populate(a[i],sol);
            if(!on(a[i],0))continue;
            double lo=g.u.initMin;
            for(int j:g.u.h[0].x){sol[j]=min(m.vars[j].hi,lo);lo-=sol[j];}
        }
        for(int t=0;t<T;t++){
            double res=d.res[t];
            for(int i=0;i<p.n;i++)if(on(a[i],t)){
                auto &g=p.gens[i];auto &s=g.u.h[t];
                sol[s.p]=production[t][i];
                double mx=g.offer(a[i],t).cap-production[t][i];
                if(t)mx=min(mx,s.up+extra(i,t-1)-extra(i,t));
                if(t+1<T)mx=min(mx,s.down+extra(i,t+1)-extra(i,t));
                sol[s.r]=max(0.,min(mx,res));res-=sol[s.r];
            }
            for(auto &j:cols[t])sol[j.v]+=x[j.k];
        }
        return sol;
    }
};
