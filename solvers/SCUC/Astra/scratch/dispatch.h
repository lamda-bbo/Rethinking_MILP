#pragma once
#include "simplex.h"

struct Dispatch{
    LP lp;
    Zones<Series<int>> bal,plus,minus;
    Series<int> ru,rd,upsl,dnsl;
    array<Series<int>,G> ramp,block;
    struct BatteryVars{int ch,dis,soc,extra,more,bal;};
    Zones<Series<BatteryVars>> stor;
    Zones<Series<int>> theta;
    array<Series<int>,2*Z> curt;
    array<Series<int>,H> hydro;
    struct Limit{int t;NetworkRow lim;};
    vector<Limit> inactive;
    Zones<Curve> load;
    Curve up,down;
    double fixedCost=0;
    double totalCost=Inf,violation=Inf;
    long long count=0;
    double penalty=150;
    void make(double pen=150){
        penalty=pen;
        auto &l=lp;
        for(int t=0;t<T;t++){
            for(int z=0;z<Z;z++){
                int r=bal[z][t]=l.constraint(0,0);
                l.coef(r,plus[z][t]=l.variable(0,20000,pen),1);
                l.coef(r,minus[z][t]=l.variable(0,20000,pen),-1);
            }
            ru[t]=l.constraint(0,Inf);rd[t]=l.constraint(0,Inf);
            l.coef(ru[t],upsl[t]=l.variable(0,20000,pen),1);
            l.coef(rd[t],dnsl[t]=l.variable(0,20000,pen),1);
            for(int z=1;z<Z;z++){
                theta[z][t]=l.variable(0,grid.scale*3.141592653589793);
                l.variable(0,grid.scale*3.141592653589793);
            }
            for(int k=0;k<Z;k++){
                string s="zone_balance"+ix(k,t);
                for(int z=1;z<Z;z++){
                    double a=0;
                    for(int f=0;f<L;f++)
                        a+=grid.flow[f][z]*mps.coef(s,"flow"+ix(f,t));
                    l.coef(bal[k][t],theta[z][t],a);l.coef(bal[k][t],theta[z][t]+1,-a);
                }
            }
            for(auto &lim:grid.limits)inactive.push_back({t,lim});
        }
        for(int i=0;i<G;i++){
            auto &g=gen[i];
            // Power is above minimum, split at both reserve saturation
            // points and the intersection of the two heat rate offers.
            for(int t=0;t<T;t++){
                double d=t==0&&g.init?g.prev-g.lo:0.;
                ramp[i][t]=l.constraint(d-g.ramp,d+g.ramp);
            }
            for(int t=0;t<T;t++)for(int k=0;k<4;k++){
                int j=l.variable(0,0,g.price[k]);
                if(!k)block[i][t]=j;
                l.coef(bal[g.z][t],j,1);
                if(k==0)l.coef(rd[t],j,1);
                if(k==3)l.coef(ru[t],j,-1);
                l.coef(ramp[i][t],j,1);
                if(t<T-1)l.coef(ramp[i][t+1],j,-1);
            }
        }
        for(int z=0;z<Z;z++){
            auto &b=bat[z];
            for(int t=0;t<T;t++){
                auto &s=stor[z][t];
                s.ch=l.variable(0,b.cap,b.cch);s.dis=l.variable(0,b.cap,b.cdis);
                s.soc=l.variable(t==T-1?b.Eend:0,b.E);
                s.extra=l.variable(0,b.cap);s.more=l.variable(0,b.cap);
                l.coef(bal[z][t],s.ch,-1);l.coef(bal[z][t],s.dis,1);
                int r=s.bal=l.constraint(t?0:b.E0,t?0:b.E0);
                l.coef(r,s.soc,1);l.coef(r,s.ch,-b.ch);l.coef(r,s.dis,b.dis);
                if(t)l.coef(r,stor[z][t-1].soc,-1);
                int ur=l.constraint(-Inf,b.cap);
                l.coef(ur,s.extra,1);l.coef(ur,s.dis,1);l.coef(ur,s.ch,1);
                int dr=l.constraint(-Inf,b.cap);
                l.coef(dr,s.more,1);l.coef(dr,s.ch,1);l.coef(dr,s.dis,1);
                ur=l.constraint(0,Inf);
                l.coef(ur,s.soc,1);l.coef(ur,s.extra,-b.dis);l.coef(ur,s.ch,-b.ch);
                dr=l.constraint(-Inf,b.E);
                l.coef(dr,s.soc,1);l.coef(dr,s.more,b.ch);l.coef(dr,s.dis,b.dis);
                l.coef(ru[t],s.extra,1);l.coef(ru[t],s.ch,1);
                l.coef(rd[t],s.more,1);l.coef(rd[t],s.dis,1);
            }
        }
        for(int i=0;i<2*Z;i++)for(int t=0;t<T;t++){
            curt[i][t]=l.variable(0,grid.curt[i][t],grid.curtPrice[i][t]);
            l.coef(bal[grid.cz[i]][t],curt[i][t],-1);
        }
        for(int i=0;i<H;i++)for(int t=0;t<T;t++){
            // Use the initial head. Inflow unused for power is spilled
            // and continues through the cascade in the same period.
            hydro[i][t]=l.variable(0,hyd[i].maxpg[t]);
            l.coef(bal[hyd[i].z][t],hydro[i][t],1);
        }
        l.init();
    }
    double angle(int z,int t)const{return z?lp.x(theta[z][t])-lp.x(theta[z][t]+1):0;}
    void addLimit(const Limit& s){
        int r=lp.constraint(-s.lim.b,s.lim.b);
        for(int z=1;z<Z;z++){
            lp.coef(r,theta[z][s.t],s.lim.a[z]);lp.coef(r,theta[z][s.t]+1,-s.lim.a[z]);
        }
        lp.basis.push_back(lp.slack[r]);lp.v[lp.slack[r]].pos=r;
    }
    bool separate(){
        Zones<Curve> a{};
        for(int z=1;z<Z;z++)for(int t=0;t<T;t++)a[z][t]=angle(z,t);
        int n=0;
        for(auto &s:inactive){
            double f=0;
            for(int z=1;z<Z;z++)f+=a[z][s.t]*s.lim.a[z];
            if(abs(f)>s.lim.b+1.e-7)addLimit(s);
            else inactive[n++]=s;
        }
        if(n==int(inactive.size()))return false;
        inactive.resize(n);
        auto &l=lp;
        l.m=l.row.size();l.n=l.v.size();
        l.fac.init(l.m);l.work.init(l.m);l.price.init(l.n);l.aj.init(l.m);l.flips.init(l.m);
        l.w.resize(l.m,1);l.scratch.resize(l.m);l.ready=false;
        return true;
    }
    void setup(const Plan &p){
        auto &l=lp;
        load=grid.load;up=grid.up;down=grid.down;
        for(int i=0;i<J;i++){
            auto &b=job[i];int t=p.start[i];
            for(int k=0;k<b.len;k++){
                load[b.z][t+k]+=b.power[k];up[t+k]+=b.up[k];down[t+k]+=b.dn[k];
            }
        }
        fixedCost=0;
        for(int i=0;i<G;i++){
            auto &g=gen[i];fixedCost+=p.unitCost(i);
            for(int t=0;t<T;t++){
                bool flex=p.flex(i,t);
                if(p.on[i][t])load[g.z][t]-=g.lo;
                if(flex)up[t]-=g.res;
                int j=block[i][t];
                if(flex!=(l.v[j].hi>0))for(int k=0;k<4;k++)l.bounds(j+k,0,flex?g.width[k]:0.);
            }
        }
        for(int t=0;t<T;t++){
            l.range(ru[t],up[t],Inf);l.range(rd[t],down[t],Inf);
            for(int z=0;z<Z;z++){
                l.range(bal[z][t],load[z][t],load[z][t]);
                int k=p.mode[z][t];
                auto &s=stor[z][t];double c=bat[z].cap;
                l.bounds(s.ch,0,(k==2||k==-1||k==3)?c:0);
                l.bounds(s.dis,0,(k>0&&k!=3)?c:0);
                l.bounds(s.extra,0,(k!=-1)?c:0);
                l.bounds(s.more,0,(k!=1)?c:0);
            }
        }
    }
    bool solve(const Plan &p,int limit=80000,double cutoff=Inf){
        setup(p);count++;
        totalCost=violation=Inf;
        do{
            if(!lp.solve(limit,cutoff<Inf?cutoff-fixedCost:Inf))return false;
        }while(separate());
        double v=0;
        for(int t=0;t<T;t++){
            v+=lp.x(upsl[t])+lp.x(dnsl[t]);
            for(int z=0;z<Z;z++)v+=lp.x(plus[z][t])+lp.x(minus[z][t]);
        }
        violation=v;totalCost=fixedCost+lp.obj();
        return true;
    }
    double power(int i,int t,const Plan &p)const{
        if(!p.on[i][t])return 0.;
        int j=block[i][t];
        return gen[i].lo+lp.x(j)+lp.x(j+1)+lp.x(j+2)+lp.x(j+3);
    }
    void unpack(const Plan &p){
        auto &m=mps;
        for(auto &v:m.vars)v.x=0;
        for(int i=0;i<J;i++)m.val("batch"+ix(i,p.start[i]))=1;
        for(int i=0;i<G;i++){
            auto &g=gen[i];
            bool prev=g.init;
            int last=-1000;
            for(int t=0;t<T;t++){
                string s=ix(i,t);
                if(p.on[i][t]){
                    m.val("u"+s)=1;
                    if(!prev){
                        m.val("v"+s)=1;m.val("sigma"+ix(i,t,t-last<=g.window))=1;
                    }
                    last=t;
                    double pw=power(i,t,p);
                    m.val("p"+s)=pw;
                    m.val("r"+s)=min(p.flex(i,t)?g.hi:g.lo,pw+g.res);
                    m.val("thermal_down"+s)=max(g.lo,pw-g.res);
                    m.val("fuel"+s)=g.cost(pw)/m.cost("fuel"+s);
                }else if(prev)m.val("w"+s)=1;
                prev=p.on[i][t];
            }
        }
        for(int t=0;t<T;t++){
            for(int z=0;z<Z;z++){
                string s=ix(z,t);
                m.val("u"+ix(G+z,t))=1;
                m.val("theta"+s)=angle(z,t)/grid.scale;
                auto &q=stor[z][t];
                m.val("soc"+s)=lp.x(q.soc);
                m.val("charge_relief"+s)=m.val("ch"+s)=lp.x(q.ch);
                m.val("discharge_less"+s)=m.val("dis"+s)=lp.x(q.dis);
                m.val("charge_more"+s)=lp.x(q.more);
                m.val("dis_res"+s)=lp.x(q.extra);
                if(p.mode[z][t]==-1){m.val("ych"+s)=1;m.val("battery_hour"+ix(z,t/4))=1;}
                if(p.mode[z][t]==1)m.val("ydis"+s)=1;
            }
            for(int k=0;k<L;k++){
                double f=0;
                for(int z=1;z<Z;z++)f+=angle(z,t)*grid.flow[k][z];
                m.val("flow"+ix(k,t))=f;
            }
            for(int i=0;i<2*Z;i++)m.val("curt"+ix(i,t))=lp.x(curt[i][t]);
            for(int i=0;i<H;i++){
                auto &h=hyd[i];
                string s=ix(i,t),k=ix(i,t,1);
                m.val("yhyd"+s)=m.val("zband"+k)=m.val("lamv"+k)=1;
                m.val("vol"+s)=h.level;
                double pg=m.val("pg"+s)=lp.x(hydro[i][t]);
                double rel=m.val("qband"+k)=m.val("releas"+s)=pg/h.eff[t];
                m.val("spill"+s)=h.total[t]-rel;
            }
        }
    }
};
