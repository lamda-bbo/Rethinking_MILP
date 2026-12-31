#pragma once
#include "master.h"
struct Feature {
    double load=0,net=0,head=0,up=0,need=0;
    void add(const Feature &x,double a){
        load+=a*x.load;net+=a*x.net;head+=a*x.head;up+=a*x.up;need+=a*x.need;
    }
};
struct Choice {
    Bits bits;
    double cost=0;
    Series<Feature> profile{};
};
// Start a new search from the master weights. Simulated annealing
// rounds trajectories while tracking simultaneous supply, load and
// reserve changes both system-wide and within each zone.
struct Approx {
    vector<Choice> cand[G+J];
    Series<Feature> ref{},current{};
    Zones<Curve> refZ{},currentZ{};
    const Prices *pc;
    double reg=1,zreg=1;
    array<int,G+J> select;
    void add(int z,int t,const Feature& x,double a){
        current[t].add(x,a);currentZ[z][t]+=x.net*a;
    }
    void develop(int i,const Bits& b){
        for(auto &q:cand[i])if(q.bits==b)return;
        auto &g=gen[i];
        int ra[T],rb[T];
        int last=-1000;
        for(int t=0;t<T;t++){
            if(!b[t])last=t;
            ra[t]=t-last-1;
        }
        last=1000;
        for(int t=T-1;t>=0;t--){
            if(!b[t])last=t;
            rb[t]=last-t-1;
        }
        Pattern q;q.on=b;
        UnitOracle::Table tab;
        oracle[i].fillTable(tab,*pc);
        double cost=oracle[i].dispatch(tab,q);
        Choice c;c.cost=cost;c.bits=b;
        for(int t=0;t<T;t++)if(b[t]){
            double cap=g.hi;
            int d=min(ra[t],rb[t]);
            if(ra[t]>T){
                if(g.init)cap=min(cap,g.prev+g.ramp*(t+1));
                else d=min(d,t);
            }
            cap=min(cap,g.lo+d*g.ramp);
            double rel=((*pc)[g.z][t]-g.slope[0])/(g.slope[1]-g.slope[0]);
            double p=min(cap,g.lo+(g.hi-g.lo)*clamp(.26+.48*rel,0.,1.));
            c.profile[t]={0,-p,cap,d>0?g.res:0.,0.};
        }
        cand[i].push_back(c);
    }
    int zone(int i)const{return i<G?gen[i].z:job[i-G].z;}
    void make(Master &m){
        pc=&m.center;
        for(int z=0;z<Z;z++)for(int t=0;t<T;t++){
            current[t].load+=m.demand[z][t];
            current[t].head+=bat[z].cap;current[t].up+=bat[z].cap;
            if(!z)current[t].need=m.demand[UP][t];
        }
        for(int i=0;i<G;i++){
            auto &s=m.sets[i];
            double mx=-1;
            for(auto &q:s.cols)if(q.w>1.e-6){
                develop(i,q.on);
                int k=0;while(cand[i][k].bits!=q.on)k++;
                if(q.w>mx){mx=q.w;select[i]=k;}
                for(int t=0;t<T;t++)add(s.zone,t,cand[i][k].profile[t],q.w);
            }
        }
        for(int i=0;i<J;i++){
            auto &b=job[i];
            for(int x=b.first;x<=b.last;x++){
                Choice c;
                for(int k=0;k<b.len;k++){
                    int t=x+k;
                    c.profile[t]={b.power[k],b.power[k],0,0,b.up[k]};
                    c.cost+=b.power[k]*(*pc)[b.z][t]+b.up[k]*(*pc)[UP][t]+b.dn[k]*(*pc)[DN][t];
                }
                cand[G+i].push_back(c);
            }
        }
        for(int z=0;z<Z;z++){
            auto &s=m.sets[G+Z+z];
            double mx=-1;
            for(auto &q:s.cols)if(q.w>1.e-9){
                for(int k=0;k<4;k++){
                    int j=jobs[z].id[k],c=q.start[k]-job[j].first;
                    if(q.w>mx)select[G+j]=c;
                    for(int t=0;t<T;t++)add(z,t,cand[G+j][c].profile[t],q.w);
                }
                mx=max(mx,q.w);
            }
        }
        ref=current;refZ=currentZ;
        current={};currentZ={};
        for(int t=0;t<T;t++){
            auto &s=current[t];s.need=m.demand[UP][t];
            for(int z=0;z<Z;z++){
                s.load+=m.demand[z][t];
                s.head+=bat[z].cap;s.up+=bat[z].cap;
            }
            for(int i=0;i<G+J;i++)add(zone(i),t,cand[i][select[i]].profile[t],1);
        }
    }
    static double sq(double f){return f*f;}
    double val(int t,int z)const{
        auto &s=current[t];
        double v=reg*.00028*sq(s.net-ref[t].net);
        double d=currentZ[z][t]-refZ[z][t];
        v+=zreg*(.00015*sq(d)+.00075*sq(max(0.,abs(d)-600)));
        v+=.05*sq(max(0.,s.load+s.need-s.head+10));
        v+=.02*sq(max(0.,s.need-s.up+10));
        v+=.001*sq(max(0.,min(600.,ref[t].head-ref[t].load-ref[t].need+80)-(s.head-s.load-s.need)));
        return v;
    }
    double diff(int i,int k){
        int z=zone(i);
        auto &a=cand[i][select[i]],&b=cand[i][k];
        double d=b.cost-a.cost;
        int l=0,r=T;
        if(i>=G){
            auto &j=job[i-G];l=j.first+min(k,select[i]);r=j.first+max(k,select[i])+j.len;
        }
        for(int t=l;t<r;t++){
            if(i<G&&a.profile[t].head==b.profile[t].head&&a.profile[t].up==b.profile[t].up)continue;
            d-=val(t,z);
            add(z,t,a.profile[t],-1);add(z,t,b.profile[t],1);
            d+=val(t,z);
        }
        select[i]=k;
        return d;
    }
    Plan generate(double temp,int iterations){
        vector<int> active;
        for(int i=0;i<G+J;i++)if(cand[i].size()>1)active.push_back(i);
        for(int it=0;it<iterations&&!active.empty();it++){
            int i=rand01()<.55?G+irand(J):active[irand(active.size())],prev=select[i],n=cand[i].size();
            int k=irand(n);
            if(i>=G){
                int j=i-G;
                auto &b=job[j];
                int a=b.first,c=b.last;
                for(int h:jobs[b.z].id)if(h!=j){
                    int s=job[h].first+select[h+G];
                    if(s<b.first+prev)a=max(a,s+job[h].len);
                    else c=min(c,s-b.len);
                }
                k=a-b.first+irand(c-a+1);
            }
            if(k==prev)continue;
            double d=diff(i,k);
            double heat=temp*exp(-7.*it/iterations);
            if(d>0&&rand01()>exp(-d/heat))diff(i,prev);
        }
        Plan p;
        for(int i=0;i<G;i++)p.on[i]=cand[i][select[i]].bits;
        for(int i=0;i<J;i++)p.start[i]=job[i].first+select[G+i];
        return p;
    }
};
