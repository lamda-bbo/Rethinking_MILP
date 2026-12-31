#pragma once
#include "choices.hpp"
// Project the fractional zonal dispatch onto single-unit schedules.
// Cost at the relaxed energy and reserve prices is combined with penalties
// on changes to the available capacity profile.
struct Projection {
    struct Option {
        BitMask bits;
        double cost;
        Day<double> capacity;
    };
    struct Targets {
        Day<double> avail{},firm{},minPower{};
    };
    Zones<Targets> local;
    Targets all;
    Day<double> excess{},hard{},scarce{};
    array<vector<Option>,G> opt;
    array<int,G> pick{};
    vector<int> active;
    double lpen=1.,gpen=1.;
    mt19937 rnd;
    double total=0;
    Price price;
    static double sq(double x){return x*x;}
    double rand01(){return (rnd()+.5)/4294967296.;}
    void options(int g){
        auto& u=gen[g];
        ThermalPrice tp;
        tp.init(g,price);tp.compute();
        OfferSet offers;
        Day<int> initial{};
        int s=u.initial;
        for(int t=0;t<T;t++){
            if(!u.fixed[t])s=0;
            initial[t]=s;
        }
        offers.build(g,initial);
        auto add=[&](const Pattern& p){
            Option a;
            a.cost=p.value(tp);
            a.bits=p.bits;
            a.capacity.fill(0);
            for(int j=0;j<p.nr;j++){
                auto[s,e]=p.run[j];
                double prev=s==0 && u.initial?u.p0+u.ramp:u.pm;
                for(int t=s;t<e;t++){
                    double y=min(prev,u.cap);
                    if(e<T)y=min(y,u.pm+u.ramp*(e-1-t));
                    double r=(t!=s || (t==0 && u.initial)) && (t+1!=e || e==T)?u.res:0;
                    a.capacity[t]=min(y+r,u.cap);
                    prev+=u.ramp;
                }
            }
            opt[g].push_back(a);
        };
        if(u.mint==24){
            auto out=offers.outage;
            add(offers.opt[0]);
            if(out){
                Pattern r;
                if(r.init(g,ones(T)^out))add(r);
            }
        }else{
            if(u.initial)for(int t=48;t<T;t+=4){
                offers.add(ones(2)|interval(t,T));
                if(t<=80)offers.add(ones(2)|interval(t,92));
            }
            for(auto& a:offers.opt)add(a);
        }
        auto &v=opt[g];
        sort(v.begin(),v.end(),[](const auto&a,const auto&b){return a.cost<b.cost;});
        double thresh=v[0].cost+max(30000.,u.cap*100);
        while(v.size()>2 && v.back().cost>thresh)v.pop_back();
        if(v.size()>1 && (u.mint!=4 || v[1].cost<=v[0].cost+12000))active.push_back(g);

    }
    void setup(const Dispatch& lp){
        price.read(lp);
        for(int t=0;t<T;t++){
            double load=0,jload=0,extra=0;
            for(int z=0;z<Z;z++)load+=demand[z][t]-hydro[z][t];
            for(int j=0;j<B;j++){
                double p=job[j].load[lp.dec.start[j]][t];
                jload+=p;extra+=p*job[j].upRate;
            }
            excess[t]=load+jload+reqUp[t]+extra-Z*batMax;
            scarce[t]=0;
        }
        for(auto&a:lp.us){
            auto&u=a.unit;
            for(int t=0;t<T;t++){
                double v=a.on[t].eval(lp.x())*u.cap;
                for(int k=0;k<=4;k++){
                    double loss=max(0.,u.cap-u.pm-k*u.ramp-(k?u.res:0.));
                    if(t>=k)v-=a.v[t-k].eval(lp.x())*loss;
                    if(t+k+1<T)v-=a.w[t+k+1].eval(lp.x())*loss;
                }
                if(t==0 && u.initial)v-=max(0.,u.cap-u.p0-u.ramp-u.res);
                auto &r=local[u.z];
                r.avail[t]+=v;all.avail[t]+=v;
                double prod=a.on[t].eval(lp.x())*u.pm+a.x[t].eval(lp.x());
                r.firm[t]+=prod;all.firm[t]+=prod;
                r.minPower[t]+=a.on[t].eval(lp.x())*u.pm;
                all.minPower[t]+=a.on[t].eval(lp.x())*u.pm;
            }
        }
        for(int t=0;t<T;t++){
            hard[t]=excess[t]-all.avail[t];
            scarce[t]=min(1.,max(0.,1.+hard[t]/1500));
        }
        for(int g=0;g<G;g++)options(g);
    }
    Zones<Day<double>> deviation{};
    Day<double> sys{};
    double systemCost(int t,double x)const{
        double v=gpen*(.00032+.001*scarce[t])*x*x;
        double q=hard[t]-x;
        if(q>0)v+=q*(15.+.025*q);
        double margin=hard[t]+min(500.,max(0.,-.65*hard[t]));
        if(x<margin)v+=.006*sq(x-margin);
        return v;
    }
    double localCost(int t,int z,double x)const{
        auto&r=local[z];
        double cost=lpen*.0008*x*x;
        double y=r.firm[t]-(x+r.avail[t]);
        if(y>0)cost+=.004*y*y;
        return cost;
    }
    void restart(array<int,G> sel){
        pick=sel;
        for(int z=0;z<Z;z++)for(int t=0;t<T;t++)deviation[z][t]=-local[z].avail[t];
        for(int t=0;t<T;t++)sys[t]=-all.avail[t];
        total=0.;
        for(int g=0;g<G;g++){
            auto& a=opt[g][pick[g]];
            total+=a.cost;
            auto& v=deviation[gen[g].z];
            for(int t=0;t<T;t++)v[t]+=a.capacity[t],sys[t]+=a.capacity[t];
        }
        for(int t=0;t<T;t++){
            total+=systemCost(t,sys[t]);
            for(int z=0;z<Z;z++)total+=localCost(t,z,deviation[z][t]);
        }
    }
    void attempt(int i,int ai,int j,int bj,double temp){
        if(i==j || pick[i]==ai)return;
        const auto&a=opt[i][pick[i]],&b=opt[i][ai];
        const auto&c=opt[j][pick[j]],&d=opt[j][bj];
        double delta=b.cost-a.cost+d.cost-c.cost;
        int u=gen[i].z,v=gen[j].z;
        auto& x=deviation[u];auto&y=deviation[v];
        for(int t=0;t<T;t++){
            double de=b.capacity[t]-a.capacity[t],df=d.capacity[t]-c.capacity[t];
            if(de==0 && df==0)continue;
            delta+=systemCost(t,sys[t]+de+df)-systemCost(t,sys[t]);
            if(u==v)delta+=localCost(t,u,x[t]+de+df)-localCost(t,u,x[t]);
            else{
                delta+=localCost(t,u,x[t]+de)-localCost(t,u,x[t]);
                delta+=localCost(t,v,y[t]+df)-localCost(t,v,y[t]);
            }
        }
        if(delta<=0 || (temp>0 && delta<30*temp && rand01()<exp(-delta/temp))){
            for(int t=0;t<T;t++){
                double de=b.capacity[t]-a.capacity[t],df=d.capacity[t]-c.capacity[t];
                sys[t]+=de+df;x[t]+=de;y[t]+=df;
            }
            total+=delta;
            pick[i]=ai;pick[j]=bj;
        }
    }
    Decisions generate(const Dispatch&lp,int seed=0){
        rnd.seed(71+seed);
        auto d=lp.dec;
        double best=INF;
        array<int,G> winner{};
        lpen=gpen=1.;
        if(seed){
            lpen=exp(-2.4+3.9*rand01());gpen=exp(-1.65+3.5*rand01());
        }
        for(int rep=0;rep<3;rep++){
            restart(rep==0?array<int,G>{}:winner);
            for(int block=0;block<=140;block++){
                double temp=3500.*pow(.005,block/140.);
                for(int k=0;k<380;k++){
                    int i=active[rnd()%active.size()],j=active[rnd()%active.size()];
                    int ai=rnd()%opt[i].size(),bj=rnd()%opt[j].size();
                    if(rnd()%3!=0)bj=pick[j];
                    if(rnd()%4==0)ai=0;
                    attempt(i,ai,j,bj,temp);
                }
                if(total<best)best=total,winner=pick;
            }
            for(int pass=0;pass<3;pass++){
                shuffle(active.begin(),active.end(),rnd);
                for(int i:active){
                    int j=(i+1)%G;
                    for(int k=0;k<opt[i].size();k++)attempt(i,k,j,pick[j],0);
                }
                if(total<best)best=total,winner=pick;
            }
        }
        for(int g=0;g<G;g++)d.on[g]=arrayOf(opt[g][winner[g]].bits);
        return d;
    }
};
