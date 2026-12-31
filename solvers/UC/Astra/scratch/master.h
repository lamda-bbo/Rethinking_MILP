#pragma once
#include <memory>
#include "simplex.h"
#include "planes.h"

struct Domain {
    Mask must=0,ban=0,noStart=0,noStop=0;
    bool ok(Mask a)const{
        return !(a&ban)&&!(~a&must)&&!(a&~(a<<1)&noStart)&&!(~a&(a<<1)&noStop);
    }
};
using Box=vector<Domain>;
constexpr double scaleCost=1000;
// Mode costs recur at the same marginal prices across the search tree.
// Keep a bounded cache for the current instance. Adjacent-hour adjustments
// affect only a few generators and can be applied after the lookup.
struct Rates {
    using Key=tuple<int,int,double,double,double>;
    using Table=vector<array<double,4>>;
    const Grid &grid;
    const Problem &p;
    map<Key,Table> index;
    array<Table,T> rows;
    Rates(const Grid &grid):grid(grid),p(grid.p){
        for(auto &r:rows)r.resize(p.n);
    }
    void accumulate(const Plane &l,int t,double weight,bool first){
        auto &r=rows[t];
        if(l.table){
            auto &v=*l.table;
            if(first)for(int i=0;i<p.n;i++)for(int k=0;k<4;k++)r[i][k]=weight*v[i][k];
            else for(int i=0;i<p.n;i++)for(int k=0;k<4;k++)r[i][k]+=weight*v[i][k];
            return;
        }
        Key key{t,l.beta==0?-1:l.line,l.price,l.mu,l.beta};
        if(index.size()>=6000)index.clear();
        auto [it,ins]=index.try_emplace(key);
        auto &v=it->second;
        if(ins){
            v.resize(p.n);
            for(int i:p.change){
                auto &g=p.gens[i];auto &a=v[i];
                double pi=l.at(grid,g.bus);
                for(int k=1;k<=(g.locked?2:4);k++)a[k-1]=g.opt[t][k].priced(pi,l.mu);
            }
        }
        if(first){
            if(weight==1.)r=v;
            else for(int i=0;i<p.n;i++)for(int k=0;k<4;k++)r[i][k]=weight*v[i][k];
        }
        else for(int i=0;i<p.n;i++)for(int k=0;k<4;k++)r[i][k]+=weight*v[i][k];
        for(auto &a:l.adj){
            int i=a.i;auto &g=p.gens[i];
            for(int k=1;k<=4;k++)r[i][k-1]+=weight*(l.at(grid,g,t,k)-v[i][k-1]);
        }
    }
};
// Dantzig-Wolfe relaxation over complete unit schedules. Each unit's
// anchor schedule carries the residual weight after its alternative
// columns. Column prices come from the per-unit dynamic programs.
//
// The first T variables bound the extra dispatch cost above a reference
// affine function. At the current fractional solution, solve the hourly
// dispatch problems and add violated Benders inequalities. For ramping
// units the master also has continuous variables shared by neighboring
// hours. The reduced costs of the inequality slacks supply the weights
// for pricing the next batch of schedules.
struct Master {
    Grid &grid;
    const Problem &p;
    Pricing dispatch;
    Simplex lp;
    Plan anchor;
    Box box;
    struct Column {int col;Mask mask;double cost;};
    struct Cut {int slack;Plane l;};
    array<Plane,T> base;
    array<vector<Cut>,T> cuts;
    map<int,int> links;
    vector<vector<Column>> columns;
    VI convex;
    Mix mix;
    shared_ptr<Rates> rates;
    array<double,T> ref;
    VD improvement;
    Plan best;
    double bound=-INF,bestBound=-INF,constantCost=0;
    int iteration=0;bool ramp=false;
    Master(Grid &grid,const Plan &a,bool fresh=false):grid(grid),p(grid.p),dispatch(grid),anchor(a),box(p.n),
        columns(p.n),convex(p.n,-1),mix(p.n),rates(make_shared<Rates>(grid)),improvement(p.n),best(p.n){
        for(int i=0;i<p.n;i++)mix[i].emplace_back(a[i],1.);
        dispatch.assemble(mix);
        for(int t=0;t<T;t++){
            base[t]=dispatch.evaluate(t).l;
            if(fresh){
                double price=clamp(base[t].price,15.,100.);
                base[t]=Plane();
                base[t].price=price;
                base[t].rhs=price*p.d.load[t];
            }
            ref[t]=reference(base[t],t);
            lp.add(1);
            lp.value+=base[t].rhs/scaleCost;
        }
        for(int i=0;i<p.n;i++){
            auto &g=p.gens[i];
            lp.value+=g.startCost(a[i])/scaleCost;
            for(int t=0;t<T;t++)lp.value+=base[t].at(grid,g,t,g.mode(a[i],t))/scaleCost;
        }
        constantCost=lp.value;
    }
    double reference(const Plane &l,int t)const{
        double v=l.rhs;
        for(int i=0;i<p.n;i++)if(on(anchor[i],t)){
            auto &g=p.gens[i];
            v+=l.at(grid,g,t,g.mode(anchor[i],t));
        }
        return v;
    }
    double diff(int i,int t,int a,int b,const Plane &l)const{
        auto &g=p.gens[i];
        return (l.at(grid,g,t,a)-l.at(grid,g,t,b))/scaleCost;
    }
    bool add(int i,Mask mask){
        if(mask==anchor[i])return false;
        auto &g=p.gens[i];
        for(auto &c:columns[i])if(c.mask==mask)return false;
        if(convex[i]<0)convex[i]=lp.row(VD(lp.n),1);
        vector<pair<int,double>> terms{{convex[i],1}};
        double price=(g.startCost(mask)-g.startCost(anchor[i]))/scaleCost;
        for(int t=0;t<T;t++){
            int a=g.mode(mask,t),b=g.mode(anchor[i],t);
            if(a==b)continue;
            double db=diff(i,t,a,b,base[t]);
            price+=db;
            for(auto &cut:cuts[t]){
                double v=diff(i,t,a,b,cut.l)-db;
                if(abs(v)>1e-14)terms.emplace_back(cut.slack,v);
            }
        }
        int j=lp.column(price,terms);
        columns[i].push_back({j,mask,price});
        return true;
    }
    void plane(int t,const Plane &l){
        double rhs=(ref[t]-reference(l,t))/scaleCost;
        auto link=[&](int i,int t){
            auto [it,b]=links.emplace(i*T+t,lp.n);
            if(b){
                int k=lp.add();VD a(lp.n);a[k]=1;
                auto &slot=p.d.g[i].h[t];
                double high=0;
                if(t){auto &r=p.d.g[i].h[t-1];high=max(high,r.hi-r.lo-r.down);}
                if(t+1<T){auto &r=p.d.g[i].h[t+1];high=max(high,r.hi-r.lo-r.up);}
                lp.row(move(a),min(slot.hi-slot.lo,high)/linkScale);
            }
            return it->second;
        };
        for(auto &r:l.adj){
            if(r.low>0)link(r.i,t);
            if(r.other>=0&&l.mu+r.high>0)link(r.i,r.other);
        }
        VD a(lp.n);a[t]=-1;
        for(auto &r:l.adj){
            if(r.low>0)a[link(r.i,t)]+=linkScale*r.low/scaleCost;
            if(r.other>=0&&l.mu+r.high>0)a[link(r.i,r.other)]-=linkScale*(l.mu+r.high)/scaleCost;
        }
        for(int i:p.change)if(convex[i]>=0){
            auto &g=p.gens[i];int b=g.mode(anchor[i],t);
            for(auto c:columns[i]){
                int k=g.mode(c.mask,t);
                if(k!=b)a[c.col]=diff(i,t,k,b,l)-diff(i,t,k,b,base[t]);
            }
        }
        int slack=lp.row(move(a),rhs);
        cuts[t].push_back({slack,l});
    }
    // Recompute the master objective and each convexity equation from
    // the original columns. A failed check requests a new basis instead
    // of letting pivot error affect pricing or propagate to descendants.
    bool update(const VD &x){
        double objective=constantCost;
        for(int t=0;t<T;t++)objective+=x[t];
        for(int j=0;j<lp.n;j++){
            if(!isfinite(x[j])||!isfinite(lp.rc[j])||x[j]<-5e-7)return false;
            if(lp.fixed[j]?x[j]>5e-7:lp.rc[j]<-1e-6)return false;
        }
        for(int i=0;i<p.n;i++)if(convex[i]>=0){
            auto &v=mix[i];v.clear();
            double z=1;
            for(auto [j,mask,cost]:columns[i]){
                objective+=cost*x[j];
                if(x[j]>1e-10){
                    v.emplace_back(mask,x[j]);z-=x[j];
                }
            }
            if(abs(z-x[convex[i]])>1e-6)return false;
            if(z>1e-10)v.emplace_back(anchor[i],z);
        }
        return abs(objective-lp.value)<5e-5;
    }
    int separate(int z){
        auto x=lp.point();
        if(!update(x))return -1;
        dispatch.assemble(mix,ramp?&links:nullptr,&x);
        if(z>=11)return 0;
        int count=0;
        for(int t=0;t<T;t++){
            auto r=dispatch.best(t);
            double q=ref[t]+scaleCost*x[t];
            for(int i:p.change)if(convex[i]>=0){
                auto &g=p.gens[i];int b=g.mode(anchor[i],t);
                for(auto [a,w]:mix[i]){
                    int v=g.mode(a,t);
                    if(v!=b)q+=w*scaleCost*diff(i,t,v,b,base[t]);
                }
            }
            if(r.value>q+(z>4?.05:.002)){
                bool duplicate=false;
                for(auto &c:cuts[t])if(abs(c.l.price-r.l.price)<1e-6&&abs(c.l.mu-r.l.mu)<1e-6&&abs(c.l.beta-r.l.beta)<1e-6&&
                         c.l.line==r.l.line&&c.l.adj.size()==r.l.adj.size()){
                    duplicate=true;
                    for(size_t j=0;j<c.l.adj.size();j++){
                        auto &a=c.l.adj[j];auto &b=r.l.adj[j];
                        if(a.i!=b.i||a.other!=b.other||abs(a.low-b.low)>1e-6||abs(a.high-b.high)>1e-6){duplicate=false;break;}
                    }
                    if(duplicate)break;
                }
                if(!duplicate){plane(t,r.l);count++;}
            }
        }
        return count;
    }
    void prices(){
        for(int t=0;t<T;t++){
            double wt=1;
            bool first=true;
            for(auto &c:cuts[t]){
                double w=lp.rc[c.slack];
                if(abs(w)<1e-12)continue;
                rates->accumulate(c.l,t,w,first);first=false;
                wt-=w;
            }
            if(first||abs(wt)>1e-12)rates->accumulate(base[t],t,wt,first);
        }
        OCost rc{};
        double limited=lp.value*scaleCost;
        for(int i:p.change){
            auto &g=p.gens[i];
            if((box[i].must|box[i].ban)==full){improvement[i]=0;continue;}
            for(int t=0;t<T;t++){
                auto &c=rates->rows[t][i];
                rc[t][1]=c[0];rc[t][2]=c[1];rc[t][3]=c[2];rc[t][4]=c[3];
            }
            Choice ch=g.best(rc,box[i].must,box[i].ban,nullptr,box[i].noStart,box[i].noStop);
            double contrib=g.startCost(anchor[i]);
            for(Mask z=anchor[i];z;z&=z-1){
                int t=__builtin_ctzll(z);contrib+=rc[t][g.mode(anchor[i],t)];
            }
            if(convex[i]>=0)contrib-=lp.rc[convex[i]]*scaleCost;
            best[i]=ch.mask;
            improvement[i]=max(0.,contrib-ch.value);
            limited-=improvement[i];
        }
        bound=limited;bestBound=max(bestBound,bound);
    }
    // A bound from the master prices is separable across units. A unit
    // schedule costing more than the remaining gap above its minimum
    // cannot participate in a better integer solution.
    void reduce(double cutoff){
        const double budget=cutoff-bound+.25;
        if(budget<0||budget>30000)return;
        OCost c{};
        for(int i:p.change){
            auto &g=p.gens[i];auto &b=box[i];
            if((b.must|b.ban)==full)continue;
            for(int t=0;t<T;t++){
                auto &v=rates->rows[t][i];
                c[t][1]=v[0];c[t][2]=v[1];c[t][3]=v[2];c[t][4]=v[3];
            }
            Support supp{budget};
            g.best(c,b.must,b.ban,&supp,b.noStart,b.noStop);
            for(auto [mask,w]:mix[i])if(w>1e-8)supp.allow(mask);
            if((supp.canOn|supp.canOff)!=full)continue;
            b.must|=full^supp.canOff;
            b.ban|=full^supp.canOn;
            b.noStart|=full^supp.canStart;
            b.noStop|=full^supp.canStop;
            if(convex[i]>=0){
                if(!b.ok(anchor[i]))lp.fixed[convex[i]]=1;
                for(auto &col:columns[i])if(!b.ok(col.mask))lp.fixed[col.col]=1;
            }
        }
    }
    int expand(int maxAdd){
        vector<pair<double,int>> order;
        for(int i:p.change){
            double rc=improvement[i];
            if(rc>5e-5)order.emplace_back(-rc,i);
        }
        sort(order.begin(),order.end());
        int count=0;
        for(auto [neg,i]:order){
            if(add(i,best[i])&&++count>=maxAdd)break;
        }
        return count;
    }
    void compact(int level=0){
        VI keep(lp.n,1),basic(lp.n);
        auto x=lp.point();
        for(auto &r:lp.rows)basic[r.base]=1;
        for(int t=0;t<T;t++){
            vector<Cut> v;
            int spare=0;
            for(auto &c:cuts[t]){
                int j=c.slack;
                if(basic[j]&&(x[j]>(level?.001:0.05)||++spare>2))keep[j]=0;
                else v.push_back(c);
            }
            cuts[t]=move(v);
        }
        for(int i:p.change)if(convex[i]>=0){
            vector<Column> v;
            for(auto &c:columns[i]){
                int j=c.col;
                if(!basic[j]&&(lp.fixed[j]||lp.rc[j]>(level?.001:.3)))keep[j]=0;
                else v.push_back(c);
            }
            columns[i]=move(v);
            if(columns[i].empty()&&basic[convex[i]]&&box[i].ok(anchor[i])){
                keep[convex[i]]=0;convex[i]=-1;
            }
        }
        auto map=lp.shrink(keep);
        for(auto &v:cuts)for(auto &c:v)c.slack=map[c.slack];
        for(int i:p.change)if(convex[i]>=0){
            convex[i]=map[convex[i]];
            for(auto &c:columns[i])c.col=map[c.col];
        }
        for(auto &[k,j]:links)j=map[j];
    }
    bool restrict(int i,int t,bool on){
        if(on)box[i].must|=bit(t);else box[i].ban|=bit(t);
        if(!box[i].ok(anchor[i]))lp.fixed[convex[i]]=1;
        for(auto &c:columns[i])if(!box[i].ok(c.mask))lp.fixed[c.col]=1;
        return lp.dual(1000);
    }
    // If P and Q are two lower affine cost estimates in one hour and
    // Q-P=delta>0 at a reference choice of modes, a third valid estimate
    // at integer choices is P+delta-sum_i clamp(g_i,0,delta), where g_i
    // is the decrease in Q-P due to changing mode i from the reference.
    // If any g_i reaches delta, this is at most P. Otherwise it is at
    // most Q. Search the corners near the current fractional solution.
    bool strengthen(int budget){
        struct Fraction {
            int i,m;
            double weight[5]{},diff[5]{};
        };
        struct Candidate {double gain;int t;Plane a,b;VI mode;};
        vector<Candidate> selected;
        int used=0;
        for(int t=0;t<T;t++)for(auto &c:cuts[t])used+=bool(c.l.table);
        if(used>24)return false;
        VI vary;
        for(int i:p.change)if(mix[i].size()>1)vary.push_back(i);
        if(vary.empty())return false;
        for(int t=0;t<T;t++){
            vector<const Plane*> basis;
            if(lp.rc[t]>1e-7)basis.push_back(&base[t]);
            for(auto &c:cuts[t])if(lp.rc[c.slack]>1e-7&&c.l.adj.empty())basis.push_back(&c.l);
            if(basis.size()<2)continue;
            vector<Fraction> frac;
            for(int i:vary){
                Fraction v{i,0};
                for(auto [x,w]:mix[i])v.weight[p.gens[i].mode(x,t)]+=w;
                v.m=max_element(v.weight,v.weight+5)-v.weight;
                if(v.weight[v.m]<1-1e-6)frac.push_back(v);
            }
            if(frac.empty())continue;
            double bestGain=.05;
            Candidate best{};
            for(int a=0;a<(int)basis.size();a++)for(int b=a+1;b<(int)basis.size();b++){
                const Plane &P=*basis[a],&Q=*basis[b];
                auto delta=[&](int i,int k){return Q.at(grid,p.gens[i],t,k)-P.at(grid,p.gens[i],t,k);};
                double expected=0;
                for(auto &v:frac)for(int k=0;k<5;k++)if(v.weight[k]>0){
                    v.diff[k]=delta(v.i,k);
                    expected+=v.weight[k]*v.diff[k];
                }
                auto evaluate=[&](){
                    double sum=-expected;
                    for(auto &v:frac)sum+=v.diff[v.m];
                    double mag=abs(sum),sgn=sum>0?1.:-1.;
                    double gain=mag;
                    if(mag<bestGain)return;
                    for(auto &v:frac)for(int k=0;k<5;k++)if(v.weight[k]>0)
                        gain-=v.weight[k]*clamp(sgn*(v.diff[v.m]-v.diff[k]),0.,mag);
                    if(gain>bestGain){
                        bestGain=gain;best={gain,t,P,Q,VI(p.n)};
                        for(int i=0;i<p.n;i++)best.mode[i]=p.gens[i].mode(mix[i].empty()?anchor[i]:mix[i].front().first,t);
                        for(auto &v:frac)best.mode[v.i]=v.m;
                    }
                };
                evaluate();
                for(auto &v:frac){
                    int m=v.m;
                    for(int k=0;k<5;k++)if(k!=m&&v.weight[k]>0){v.m=k;evaluate();}
                    v.m=m;
                }
            }
            if(best.gain>0)selected.push_back(move(best));
        }
        if(selected.empty())return false;
        sort(selected.begin(),selected.end(),[](auto &a,auto &b){return a.gain>b.gain;});
        int made=0;
        for(auto &sel:selected){
            auto &P=sel.a;auto &Q=sel.b;int t=sel.t;
            auto delta=[&](int i,int k){return Q.at(grid,p.gens[i],t,k)-P.at(grid,p.gens[i],t,k);};
            double d=Q.rhs-P.rhs;
            for(int i=0;i<p.n;i++)d+=delta(i,sel.mode[i]);
            if(d<0){swap(P,Q);d=-d;}
            if(d<.02)continue;
            Plane l;l.rhs=P.rhs+d;l.price=-INF;
            auto tab=make_shared<Rates::Table>(p.n);
            for(int i=0;i<p.n;i++){
                double u=delta(i,sel.mode[i]),off=clamp(u,0.,d);
                l.rhs-=off;
                for(int k=1;k<=4;k++)(*tab)[i][k-1]=P.at(grid,p.gens[i],t,k)+off-clamp(u-delta(i,k),0.,d);
            }
            l.table=move(tab);
            plane(t,l);
            if(++made>=budget)break;
        }
        return made>0;
    }
    bool solve(bool verbose=false,double cutoff=INF){
        int rounds=0;
        for(iteration=0;iteration<100&&remaining()>2;iteration++){
            if(lp.n>3500||!lp.primal(1200))return false;
            for(int k=0;;k++){
                int added=separate(k);
                if(!added)break;
                if(added<0||lp.n>3500||!lp.dual(1600))return false;
            }
            prices();
            if(bestBound>=cutoff)return true;
            int n=expand(iteration>12?4:8);
            if(verbose)fprintf(stderr,"%.3f  round %d master v %.3f lb %.3f (+%d) %d pivots %zu x %d\n",elapsed(),iteration,scaleCost*lp.value,bound,n,lp.pivots,lp.rows.size(),lp.n);
            if(!n){
                if(ramp&&rounds<1&&strengthen(4)){
                    rounds++;
                    if(!lp.dual(1000))return false;
                    continue;
                }
                reduce(cutoff);
                return true;
            }
        }
        return false;
    }
    int watch(double margin=0.0){
        int count=0;
        for(int t=0;t<T;t++){
            auto &s=dispatch.supply[t];
            VD inj(p.d.nb);
            for(auto &v:s.fix)inj[v.b]+=v.w;
            sort(s.seg.begin(),s.seg.end(),[](auto &a,auto &b){return a.c<b.c;});
            double left=p.d.load[t]-s.lo;
            for(auto &v:s.seg)if(left>0){
                double take=min(left,v.w);
                inj[v.b]+=take;left-=take;
            }
            count+=grid.check(t,inj,margin);
        }
        return count;
    }
    struct Split {
        int i=-1,t=0;
        double fraction=0.,score=0.;
    };
    struct History {
        struct Record {
            double sum[2]{};
            int n[2]{};
            void add(bool up,double gain,double dist){
                if(dist>1e-4){
                    n[up]++;
                    sum[up]+=clamp(gain,0.,10000.)/max(.1,dist);
                }
            }
            double ratio(double unit)const{
                double r=1;
                for(int j=0;j<2;j++){
                    double base=unit*4+5;
                    r*=clamp((sum[j]+base*2)/((n[j]+2)*base),.01,10.);
                }
                return r;
            }
        };
        vector<array<Record,T>> v;
        History(int n):v(n){}
    };
    Split branch(History *hist=nullptr)const{
        Split winner;
        double tight[T];
        for(int t=0;t<T;t++){
            auto &s=dispatch.supply[t];
            double h=p.d.load[t]-s.lo,k=s.cap-p.d.load[t]-p.d.res[t];
            tight[t]=1+1/(1+max(0.,h)/60)+1.2/(1+max(0.,k)/60);
        }
        for(int i:p.change)if(mix[i].size()>1){
            auto &g=p.gens[i];
            double total=0,mid=0;
            double weight[T]{};
            for(int t=0;t<T;t++){
                for(auto [a,w]:mix[i])if(on(a,t))weight[t]+=w;
                total+=max(0.,weight[t]*(1-weight[t]));
                mid+=t*max(0.,weight[t]*(1-weight[t]));
            }
            for(int t=0;t<T;t++){
                if(weight[t]<1e-6||weight[t]>1-1e-6||on(box[i].must|box[i].ban,t))continue;
                double score=weight[t]*(1-weight[t])*pow(total,.28)*pow(g.u.h[t].hi,1.25);
                score*=tight[t]/(1+.02*abs(t-mid/total));
                if(hist){
                    auto &r=hist->v[i][t];
                    score*=pow(r.ratio(g.u.h[t].hi),.37);
                }
                if(score>winner.score)winner={i,t,weight[t],score};
            }
        }
        return winner;
    }
    double estimate()const{
        double v=0;
        for(int i:p.change)if(mix[i].size()>1){
            auto &g=p.gens[i];
            double e=0;
            for(int t=0;t<T;t++){
                double w=0;
                for(auto [m,k]:mix[i])if(on(m,t))w+=k;
                e+=max(0.,w*(1-w));
            }
            v+=pow(e,.62)*(g.u.h[0].hi*.85+20);
        }
        return v;
    }
    void release(){
        for(auto &s:dispatch.supply){s.seg={};s.fix={};s.seg.shrink_to_fit();s.fix.shrink_to_fit();}

    }
    Plan round()const{
        Plan a=anchor;
        for(int i=0;i<p.n;i++){
            double mx=0;
            for(auto [mask,w]:mix[i])if(w>mx)mx=w,a[i]=mask;
        }
        return a;
    }
};
