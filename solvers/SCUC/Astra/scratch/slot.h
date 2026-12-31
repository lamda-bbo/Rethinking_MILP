#pragma once
#include "screen.h"
#include "simplex.h"

struct Envelope {
    int state[G][T];
    Zones<Curve> demand;
    Curve up;
    void init(const Plan &p){
        demand=grid.load;up=grid.up;
        for(auto &h:hyd)for(int t=0;t<T;t++)demand[h.z][t]-=h.maxpg[t];
        for(int j=0;j<J;j++){
            auto &b=job[j];int s=p.start[j];
            for(int k=0;k<b.len;k++){
                demand[b.z][s+k]+=b.power[k];up[s+k]+=b.up[k];
            }
        }
        for(int i=0;i<G;i++){
            int d=gen[i].init?4:-1;
            for(int t=0;t<T;t++){
                if(p.on[i][t])d=min(d+1,4);else d=-1;
                state[i][t]=d;
            }
            d=4;
            for(int t=T-1;t>=0;t--){
                if(p.on[i][t])d=min(d+1,4);else d=-1;
                state[i][t]=min(state[i][t],d);
            }
        }
    }
};
struct SlotLP{
    LP lp;
    int t;
    int bal[Z],ru,shortage[Z+1],theta[Z],unit[G],charge[Z],discharge[Z];
    void init(int t_,Screening &s){
        t=t_;
        auto &l=lp;
        for(int z=0;z<Z;z++)bal[z]=l.constraint(0,0);
        ru=l.constraint(0,Inf);
        for(int z=1;z<Z;z++){
            theta[z]=l.variable(0,grid.scale*3.14159265);
            l.variable(0,grid.scale*3.14159265);
        }
        for(int k=0;k<Z;k++){
            string b="zone_balance"+ix(k,0);
            for(int z=1;z<Z;z++){
                double a=0;
                for(int f=0;f<L;f++)a+=grid.flow[f][z]*mps.coef(b,"flow"+ix(f,0));
                l.coef(bal[k],theta[z],a);l.coef(bal[k],theta[z]+1,-a);
            }
            auto &bt=bat[k];
            double price=s.storage[k][t];
            l.coef(bal[k],charge[k]=l.variable(0,bt.cap,bt.cch-price*bt.ch),-1);
            int j=discharge[k]=l.variable(0,bt.cap,price*bt.dis+bt.cdis);
            l.coef(bal[k],j,1);l.coef(ru,j,-1);
            l.coef(bal[k],l.variable(0,20000,.25),-1);
            l.coef(bal[k],shortage[k]=l.variable(0,20000,350),1);
        }
        l.coef(ru,shortage[Z]=l.variable(0,20000,350),1);
        for(auto &lim:grid.limits){
            int r=l.constraint(-lim.b,lim.b);
            for(int z=1;z<Z;z++){
                l.coef(r,theta[z],lim.a[z]);l.coef(r,theta[z]+1,-lim.a[z]);
            }
        }
        for(int i=0;i<G;i++){
            auto &g=gen[i];
            unit[i]=l.v.size();
            for(int k=0;k<3;k++){
                int j=l.variable(0,0,k?g.slope[1]:g.slope[0]);
                l.coef(bal[g.z],j,1);
                if(k==2)l.coef(ru,j,-1);
            }
        }
        l.init();
    }
    double solve(const Envelope& a,Scenario& v){
        auto &l=lp;
        Zones<double> d;
        double u=a.up[t];
        for(int z=0;z<Z;z++){d[z]=a.demand[z][t];u-=bat[z].cap;}
        for(int i=0;i<G;i++){
            auto &g=gen[i];
            int age=a.state[i][t];
            int j=unit[i];
            if(age<0){
                for(int k=0;k<3;k++)l.bounds(j+k,0,0);
                continue;
            }
            double lo=g.lo,hi=min(g.hi,g.lo+age*g.ramp);
            if(g.init){lo=max(lo,g.prev-g.ramp*(t+1));hi=min(hi,g.prev+g.ramp*(t+1));}
            d[g.z]-=lo;
            if(age>0)u-=g.res;
            l.bounds(j,0,max(0.,min(hi,g.kink)-lo));
            l.bounds(j+1,0,max(0.,min(hi,g.hi-g.res)-max(lo,g.kink)));
            l.bounds(j+2,0,max(0.,hi-max(lo,g.hi-g.res)));
        }
        for(int z=0;z<Z;z++)l.range(bal[z],d[z],d[z]);
        l.range(ru,u,Inf);
        if(l.fac.eta.size()>32||l.fac.eterms.size()>2000)l.ready=false;
        if(!l.solve(1000)){l.reset();if(!l.solve(1000))return 0;}
        for(int z=0;z<Z;z++)v.e[z]=max(0.,l.dual(bal[z]));
        v.r=max(0.,l.dual(ru));
        double viol=0;
        for(auto j:shortage)viol+=l.x(j);
        return viol;
    }
};

// Maintain a small set of supporting prices per period. Each new
// relaxed slot dispatch can expose an unseen congestion or reserve
// price, which replaces a less recently used one.
struct Trainer{
    SlotLP slot[T];
    int how=0;
    bool cached=false;
    Envelope last{};
    double loss[T]{};
    int age[T][Kp]{};
    void init(Screening &s){
        for(int t=0;t<T;t++)slot[t].init(t,s);
    }
    double train(Screening &s,const Plan &p){
        Envelope a;a.init(p);
        double total=0;
        for(int t=0;t<T;t++){
            Scenario v;
            auto &l=slot[t];
            if(cached){
                bool same=(last.up[t]==a.up[t]);
                for(int z=0;z<Z&&same;z++)same=a.demand[z][t]==last.demand[z][t];
                for(int i=0;i<G&&same;i++)same=a.state[i][t]==last.state[i][t];
                if(same){total+=loss[t];continue;}
            }
            total+=(loss[t]=l.solve(a,v));
            int k=Kp-1;
            bool add=true;
            for(int j=Kp-1;j>=0;j--){
                auto &d=s.list[t][j];
                if(j>=25&&age[t][j]<age[t][k])k=j;
                double e=abs(d.r-v.r);
                if(e>.01)continue;
                for(int z=0;z<Z;z++)e+=abs(d.e[z]-v.e[z]);
                if(e<.01){age[t][j]=how+1;add=false;break;}
            }
            if(add){
                age[t][k]=how+1;s.list[t][k]=v;s.one(t,k);
            }
        }
        last=a;
        cached=true;
        how++;
        return total;
    }
};
