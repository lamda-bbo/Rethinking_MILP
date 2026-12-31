#pragma once
#include <memory>
#include "dispatch.h"
// Link[t] is the part of generation (above the minimum output)
// at hour t used to support a ramp in an adjacent hour. Link variables
// are created in the master only for prices at which the ramp matters.
constexpr double linkPenalty=2000.,linkScale=30.;
struct RampPrice {
    int i,other;
    double low,high,limit;
};
struct Plane {
    shared_ptr<vector<array<double,4>>> table;
    vector<RampPrice> adj;
    double price=0,mu=0,beta=0,rhs=0;
    int line=-1;
    // Positive mu rewards available capacity. Positive beta penalizes
    // flow toward a congested line.
    double at(const Grid &grid,int bus)const{
        return line<0?price:price-beta*grid.cuts[line].h[bus];
    }
    double at(const Grid &grid,const Generator &g,int t,int mode)const{
        if(!mode)return 0;
        if(table)return (*table)[g.id][mode-1];
        const auto &o=g.opt[t][mode];
        double pi=at(grid,g.bus);
        if(g.ramp)for(auto &a:adj)if(a.i==g.id){
            double p=pi+a.low-a.high;
            double upper=min(o.cap,a.limit);
            return o.priced(p,mu)+(p-pi)*o.lo+a.high*(o.lo-o.cap)+(mu+a.high)*(o.cap-upper);
        }
        return o.priced(pi,mu);
    }
};
using Mix=vector<vector<pair<Mask,double>>>;
struct Supply {
    double c0,lo,cap;
    struct S {
        double c,w;
        int b;
    };
    vector<S> seg,fix;
    struct Limit {
        int i,bus,other;
        double q,lim,last,next,coupled;
    };
    vector<Limit> bounds;
};
struct Pricing {
    const Grid &grid;
    const Problem &p;
    const Data &d;
    array<Supply,T> supply;
    Pricing(const Grid &grid):grid(grid),p(grid.p),d(grid.d){}

    void assemble(const Mix &mix,const map<int,int> *links=nullptr,const VD *point=nullptr){
        for(auto &s:supply){s.c0=s.lo=s.cap=0;s.seg.clear();s.fix.clear();s.bounds.clear();}
        auto get=[&](int i,int t){
            auto it=links->find(i*T+t);
            return it==links->end()?0.:max(0.,(*point)[it->second]*linkScale);
        };
        for(int i=0;i<p.n;i++){
            auto &g=p.gens[i];
            bool ramp=g.ramp&&links&&grid.activate[i];
            for(auto [mask,w]:mix[i])if(w>1e-11)for(Mask z=mask;z;z&=z-1){
                int t=__builtin_ctzll(z);
                auto &s=supply[t];
                auto &o=g.offer(mask,t);
                s.lo+=o.lo*w;s.c0+=o.fixed*w;
                if(o.lo)s.fix.push_back({0,o.lo*w,g.bus});
                if(!ramp){
                    s.cap+=o.cap*w;
                    for(auto &piece:o.seg)s.seg.push_back({piece.c,piece.w*w,g.bus});
                }
            }
            if(!ramp)continue;
            VD widths;
            array<double,T> q{};
            for(int t=0;t<T;t++)q[t]=get(i,t);
            for(int t=0;t<T;t++){
                auto &s=supply[t];
                auto &slot=g.u.h[t];
                double cap=0,lo=0,bup=0,bdn=0;
                double up=slot.lo+slot.up,dn=slot.lo+slot.down;
                widths.assign(slot.x.size(),0.);
                for(auto [mask,w]:mix[i])if(on(mask,t)&&w>1e-11){
                    auto &o=g.offer(mask,t);
                    cap+=w*o.cap;
                    lo+=w*o.lo;
                    bup+=w*min(up,o.cap);
                    bdn+=w*min(dn,o.cap);
                    int k=0;
                    for(auto &piece:o.seg){
                        while(slot.x[k]!=piece.var)k++;
                        widths[k]+=piece.w*w;
                    }
                }
                if(cap==0&&q[t]==0)continue;
                int other=-1;
                double lim=INF,coupled=0;
                auto link=[&](int k,double b,double h){
                    if(!on(grid.activate[i],k))return;
                    double diff=q[k]+(!k?g.u.initMin:0.);
                    if(cap>b+diff+1e-9){
                        cap=b+diff;lim=h;other=k;coupled=diff;
                    }
                };
                if(t)link(t-1,bup,up);
                if(t+1<T)link(t+1,bdn,dn);
                s.cap+=cap;
                s.c0+=q[t]*linkPenalty;
                double rem=max(0.,cap-lo),need=q[t];
                double last=-INF,next=INF;
                for(int j=0;j<(int)slot.x.size();j++){
                    double c=p.m.vars[slot.x[j]].c;
                    double w=min(rem,widths[j]),discount=min(w,need);
                    if(discount){s.seg.push_back({c-linkPenalty,discount,g.bus});last=c;}
                    if(w>discount)s.seg.push_back({c,w-discount,g.bus});
                    if(w<widths[j]-1e-9)next=min(next,c);
                    need-=discount;rem-=w;
                }
                if(need>1e-8)last=INF;
                if(other>=0||q[t]>1e-9)s.bounds.push_back({i,g.bus,other,q[t],lim,last,next,coupled});
            }
        }
    }
    struct Block {double c,w,h;};
    vector<Block> pieces;
    struct Result {Plane l; double value,flow;};
    // Weighted quickselect. Only the marginal price, generation costs
    // and monitored flow are needed, not the order of all segments.
    double marginal(double need,double &flow,double &cost){
        auto *lo=pieces.data(),*hi=lo+pieces.size();
        for(;;){
            if(hi-lo<=12){
                sort(lo,hi,[](Block a,Block b){return a.c<b.c;});
                while(lo<hi){
                    double take=min(need,lo->w);
                    flow+=take*lo->h;
                    cost+=take*lo->c;
                    need-=take;
                    if(need<=1e-9)return lo->c;
                    lo++;
                }
                return (hi-1)->c;
            }
            double a=lo->c,b=(lo+(hi-lo)/2)->c,c=(hi-1)->c;
            double pivot=max(min(a,b),min(c,max(a,b)));
            Block *l=lo,*r=hi;
            double sum=0.,expense=0.,f=0.;
            while(l<r){
                auto x=*l;
                if(x.c<pivot){sum+=x.w;expense+=x.w*x.c;f+=x.w*x.h;l++;}
                else{--r;*l=*r;*r=x;}
            }
            if(sum>=need){hi=l;continue;}
            flow+=f;cost+=expense;need-=sum;
            for(auto j=l;j<hi;j++)if(j->c==pivot){
                double take=min(need,j->w);
                flow+=take*j->h;cost+=take*pivot;need-=take;
                if(need<=1e-9)return pivot;
                swap(*l,*j);l++;
            }
            if(l==hi)return pivot;
            lo=l;
        }
    }
    Result evaluate(int t,int j=-1,double beta=0){
        auto &s=supply[t];
        double load=d.load[t],need=load-s.lo,reserve=d.res[t],fee=p.m.vars[d.shed[t][0]].c;
        double mand=max(0.,load+reserve-s.cap);
        Plane l;
        l.beta=beta;l.line=j;
        pieces.clear();
        const GridCut *cut=j>=0?&grid.cuts[j]:nullptr;
        auto h=[&](int i){return cut?cut->h[i]:0.;};
        double flow=0;
        if(cut){
            flow-=cut->rhs;
            for(auto &v:s.fix)flow+=v.w*h(v.b);
        }
        double high=-INF,total=0;
        double cost=s.c0+beta*flow;
        for(auto &v:s.seg){
            double c=v.c+beta*h(v.b);
            pieces.push_back({c,v.w,h(v.b)});
            high=max(high,c);total+=v.w;
        }
        // First allocate the cheapest curtailment required by the reserve
        // constraint. Merge any additional curtailment with the supply stack.
        int idx=0;
        double used=0,last=fee;
        auto nextLoad=[&](){
            if(!cut)return Block{fee,INF,0};
            if(idx>=(int)cut->buses.size())return Block{INF,INF,0};
            int b=cut->buses[idx];
            return Block{fee+beta*h(b),p.m.vars[d.shed[t][b]].hi-used,h(b)};
        };
        if(mand>1e-9){
            double left=mand;
            while(left>1e-10){
                auto x=nextLoad();
                if(x.c>=INF)break;
                double take=min(left,x.w);
                last=x.c; flow+=take*x.h;cost+=take*x.c;left-=take;used+=take;
                if(take>=x.w)idx++,used=0;
            }
        }
        double remain=need-mand;
        if(remain>1e-9){
            double left=remain;
            while(left>0){
                auto v=nextLoad();
                if(v.c>=INF||(v.c>=high&&total>=remain))break;
                total+=v.w;left-=v.w;
                pieces.push_back(v);
                used=0;idx++;
            }
            l.price=pieces.empty()?fee:marginal(remain,flow,cost);
        }else l.price=remain< -1e-8?-100000.:-linkPenalty;
        if(mand>1e-9)l.mu=max(0.,last-l.price);
        l.rhs=l.price*load+l.mu*(load+reserve);
        if(cut){
            l.rhs-=beta*cut->rhs;
            for(int b:cut->buses){
                double z=fee+beta*h(b)-l.price-l.mu;
                if(z>=0)break;
                l.rhs+=z*p.m.vars[d.shed[t][b]].hi;
            }
        }else l.rhs+=min(0.,fee-l.price-l.mu)*load;
        double value=cost;
        if(remain<=1e-9){
            value=l.rhs+s.c0-s.lo*l.price-s.cap*l.mu;
            if(cut)for(auto &v:s.fix)value+=v.w*beta*h(v.b);
            for(auto &v:pieces)value+=v.w*min(0.,v.c-l.price);
        }
        for(auto &r:s.bounds){
            double pi=l.at(grid,r.bus);
            double low=clamp(r.last-pi,0.,linkPenalty);
            double high=max(0.,pi+low-r.next);
            if(low>0||high>0||(r.other>=0&&l.mu>0)){
                l.adj.push_back({r.i,r.other,low,high,r.lim});
                if(r.other==0)l.rhs-=(l.mu+high)*d.g[r.i].initMin;
            }
        }
        return {move(l),value,flow};
    }
    Result best(int t){
        if(grid.watched[t].empty())return evaluate(t);
        Result ans;
        bool init=false;
        for(int j:grid.watched[t]){
            auto &l=grid.cuts[j];
            auto v=evaluate(t,j,0);
            if(!init||v.value>ans.value){ans=v;init=true;}
            if(v.flow<1e-7)continue;
            double lo=0,hi=l.fee;
            if(l.hint>0&&l.hint<hi){
                auto mid=evaluate(t,j,l.hint);
                if(mid.value>ans.value)ans=mid;
                if(mid.flow<0)hi=l.hint;
                else lo=l.hint,v=move(mid);
            }
            auto w=evaluate(t,j,hi);
            if(w.value>ans.value)ans=w;
            // At each endpoint the optimal dispatch gives a tangent to
            // the concave value function in the line price. Intersect the
            // two tangents to locate the next candidate breakpoint.
            for(int k=0;k<28&&w.flow<0&&v.flow>0;k++){
                double x=(w.value-v.value+lo*v.flow-hi*w.flow)/(v.flow-w.flow);
                if(x<=lo||x>=hi||v.value+(x-lo)*v.flow<=ans.value+1e-6)break;
                auto r=evaluate(t,j,x);
                if(r.value>ans.value)ans=r;
                if(r.flow<0)hi=x,w=move(r);
                else lo=x,v=move(r);
            }
        }
        if(ans.l.line>=0&&ans.l.beta>0)grid.cuts[ans.l.line].hint=ans.l.beta;
        return ans;
    }
};
