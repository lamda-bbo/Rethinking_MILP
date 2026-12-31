#pragma once
#include "lp.hpp"

// For fixed decisions, the ramp matrix and the four marginal energy
// segment prices of each generator are constant. Only bounds change.
struct Economic : Dispatch {
    array<Day<array<int,4>>,G> seg{};

    vector<int> vars,rows;
    Vec lower,upper,rlow,rupp;

    void boundsCol(int j,double lo,double hi){
        auto &a=hs.getLp();
        if(a.col_lower_[j]!=lo || a.col_upper_[j]!=hi){
            vars.push_back(j);lower.push_back(lo);upper.push_back(hi);
        }
    }
    void boundsRow(int i,double lo,double hi){
        auto &a=hs.getLp();
        if(a.row_lower_[i]!=lo || a.row_upper_[i]!=hi){
            rows.push_back(i);rlow.push_back(lo);rupp.push_back(hi);
        }
    }
    void update(){
        if(vars.size())hs.changeColsBounds(vars.size(),vars.data(),lower.data(),upper.data());
        if(rows.size())hs.changeRowsBounds(rows.size(),rows.data(),rlow.data(),rupp.data());
        vars.clear();lower.clear();upper.clear();
        rows.clear();rlow.clear();rupp.clear();
    }
    void ramp(int g,int t){
        const Unit& u=gen[g];
        Aff a=us[g].x[t];
        if(t>0)a.add(us[g].x[t-1],-1);
        else a.c-=u.p0-u.initial*u.pm;
        row(move(a),-u.ramp,u.ramp);

    }
    void make(const Decisions& d){
        batteries();
        group(false);
        for(int g=0;g<G;g++){
            const Unit &u=gen[g];
            for(int t=0;t<T;t++){
                auto &q=us[g].x[t];
                auto &v=seg[g][t];
                for(int k=0;k<4;k++){
                    int j=v[k]=var(.25*(k<2?u.a0:u.a1),0);
                    q.term(j);
                }
                power[u.z][t].add(q);
                up[t].term(v[3],-1);
                dn[t].term(v[0]);
                ramp(g,t);
            }
        }
        network();
        for(int i:artificial)lp.col_cost_[i]=5000.;
        build();
        set(d);
    }
    void set(const Decisions& d){
        Day<double> ur=reqUp,dr=reqDn;
        auto load=demand;
        double c=0;
        for(int j=0;j<B;j++){
            auto &b=job[j];int s=d.start[j];
            for(int t=s;t<s+b.dur;t++){
                double p=b.load[s][t];
                load[b.z][t]+=p; ur[t]+=b.upRate*p;dr[t]+=b.downRate*p;
            }
        }
        for(int g=0;g<G;g++){
            const auto &u=gen[g];auto &a=d.on[g];
            c+=u.cost(a);
            double l[]={u.res,u.knee-u.pm-u.res,u.cap-u.knee-u.res,u.res};
            int prev=u.initial;
            for(int t=0;t<T;t++){
                if(a[t]){
                    load[u.z][t]-=u.pm;
                    c+=.25*u.fuel(u.pm);
                }
                int active=prev && a[t] && (t==T-1 || a[t+1]);
                ur[t]-=active*u.res;
                for(int k=0;k<4;k++)boundsCol(seg[g][t][k],0,active*l[k]);
                prev=a[t];
            }
        }
        hs.changeObjectiveOffset(c);
        for(int t=0;t<T;t++){
            for(int z=0;z<Z;z++){
                double v=load[z][t]-hydro[z][t];
                boundsRow(balance[z][t],v,v);
                int m=d.mode[z][t];auto b=battery[z][t];
                boundsCol(b.ch,0,m>0?batMax:0);
                boundsCol(b.dis,0,(m==2||m==-1)?batMax:0);
                boundsCol(b.up,0,m==1?0:batMax);
                boundsCol(b.dn,0,m==-1?0:batMax);
            }
            boundsRow(upRow[t],ur[t],INF);
            boundsRow(dnRow[t],dr[t],INF);
        }
        update();dec=d;
    }
    // Commit one direction only where the relaxed dispatch actually mixes
    // hourly directions or claims power reserve in the opposite mode.
    bool roundStorage(int variant=0){
        constexpr double eps=1.e-7;
        for(int rep=0;rep<24;rep++){
            auto& a=x();
            int hourConf=0,powerConf=0;
            struct Fix{double penalty;int j;};
            vector<Fix> list;
            for(int z=0;z<Z;z++)for(int h=0;h<T;h+=4){
                double ch=0,dis=0;
                for(int t=h;t<h+4;t++){
                    auto &b=battery[z][t];
                    ch+=a[b.ch];dis+=a[b.dis];
                    if(a[b.ch]>eps && a[b.up]>eps){
                        double x=a[b.ch],y=a[b.up];
                        double w=variant==0?.78:(variant==1?.35:1.5);
                        list.push_back({min(x/w,y),x>w*y?b.up:b.ch});
                        powerConf++;
                    }
                    if(a[b.dis]>eps && a[b.dn]>eps){
                        double x=a[b.dis],y=a[b.dn];
                        list.push_back({min(x,y),x>y*.6?b.dn:b.dis});
                        powerConf++;
                    }
                }
                if(ch>eps && dis>eps){
                    bool charge=ch>dis*(variant==0?1.:variant==1?.5:2.);
                    hourConf++;
                    for(int t=h;t<h+4;t++){
                        int j=charge?battery[z][t].dis:battery[z][t].ch;
                        boundsCol(j,0,0);
                    }
                }
            }
            if(hourConf==0 && powerConf==0){
                for(int z=0;z<Z;z++)for(int t=0;t<T;t++){
                    auto &b=battery[z][t];
                    dec.mode[z][t]=(a[b.ch]>eps?1:a[b.dis]>eps?-1:0);
                }
                return true;
            }
            if(!hourConf){
                sort(list.begin(),list.end(),[](Fix a,Fix b){return a.penalty<b.penalty;});
                for(int i=0;i<(rep>=10?list.size():(list.size()+1)/2);i++)boundsCol(list[i].j,0,0);
            }
            update();
            if(!compute())return false;
        }
        setBattery();
        return compute();
    }
    bool compute(){return solve();}
};
