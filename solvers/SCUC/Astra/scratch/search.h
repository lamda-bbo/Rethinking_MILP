#pragma once
#include "dispatch.h"
string outputPath;
Plan incumbent;
double bestObj=Inf;
bool save(Dispatch& d,const Plan &p){
    if(d.violation>1.e-6||d.totalCost>bestObj+200||remaining()<.2)return false;
    d.unpack(p);
    double cost=mps.check();
    if(cost>=bestObj-.001)return false;
    bestObj=cost;incumbent=p;
    mps.write(outputPath);
    fprintf(stderr,"Incumbent %.4f (%.3fs)\n",bestObj,elapsed());
    return true;
}

void relax(Plan &p){for(auto &a:p.mode)a.fill(2);}
void roundBatteries(Dispatch &d,Plan &p){
    for(int z=0;z<Z;z++)for(int t=0;t<T;t+=4){
        double net=0;
        for(int k=t;k<t+4;k++){
            auto &b=d.stor[z][k];net+=d.lp.x(b.dis)-d.lp.x(b.ch);
        }
        for(int k=t;k<t+4;k++){
            auto &b=d.stor[z][k];
            int m=0;
            if(net>0&&d.lp.x(b.dis)>1e-6)m=1;
            if(net<=0&&d.lp.x(b.ch)>1e-6)m=-1;
            p.mode[z][k]=m;
        }
    }
}

void chooseLoads(Plan &p,int iter=20000){
    Curve total{};
    Zones<Curve> load=grid.load,base{};
    for(int i=0;i<G;i++){
        auto &g=gen[i];
        for(int t=0;t<T;t++){
            if(p.on[i][t]){
                double v=p.flex(i,t)?g.hi:g.lo;
                if(t<4&&g.init)v=min(v,g.prev+g.ramp*(t+1));
                if(t<4&&!g.init)v=min(v,g.lo+g.ramp*t);
                base[g.z][t]+=v;
            }
        }
    }
    double avg=0;
    for(int z=0;z<Z;z++)for(int t=0;t<T;t++){
        avg+=load[z][t];
        total[t]+=load[z][t];
    }
    for(int i=0;i<J;i++)for(int k=0;k<job[i].len;k++)avg+=job[i].power[k];
    avg/=T;
    Curve cap{};
    for(int z=0;z<Z;z++)for(int t=0;t<T;t++)cap[t]+=base[z][t];
    auto sq=[](double d){return d*d;};
    auto penalty=[&](int z,int t){
        double d=load[z][t]-.93*base[z][t];
        return .18*sq(total[t]-avg)+sq(max(total[t]-cap[t]+700,0.))+
               .24*sq(d)+3*sq(max(0.,d-900.));
    };
    auto apply=[&](int j,int start,int sign){
        auto &b=job[j];
        double cost=0;
        for(int k=0;k<b.len;k++){
            int t=start+k;cost-=penalty(b.z,t);
            load[b.z][t]+=sign*b.power[k];total[t]+=sign*b.power[k];
            cost+=penalty(b.z,t);
        }
        return cost;
    };
    for(int j=0;j<J;j++){
        int f=job[j].first;
        if(j&&job[j-1].z==job[j].z)f=max(f,p.start[j-1]+job[j-1].len);
        p.start[j]=f;apply(j,f,1);
    }
    for(int i=0;i<iter;i++){
        int j=irand(J);auto &b=job[j];
        int f=b.first,e=b.last;
        if(j>0&&b.z==job[j-1].z)f=max(f,p.start[j-1]+job[j-1].len);
        if(j+1<J&&b.z==job[j+1].z)e=min(e,p.start[j+1]-b.len);
        if(e<=f)continue;
        int t=f+irand(e-f+1);
        if(t==p.start[j])continue;
        double change=apply(j,p.start[j],-1);change+=apply(j,t,1);
        if(change<=0||rand01()<exp(-change/(1+2.e7*pow(.00001,double(i)/iter))))p.start[j]=t;
        else {apply(j,t,-1);apply(j,p.start[j],1);}
    }
}

void initialUnits(Plan &p){
    for(int i=0;i<G;i++){
        auto &g=gen[i];
        for(int t=0;t<T;t++){
            bool on=g.init||g.minup==12;
            p.on[i][t]=on && g.fixed[t]!=0;
        }
    }
}

// Resolve mutually exclusive battery actions. A branch either chooses
// an hourly direction or excludes one of two conflicting reserve actions.
void batteryDive(Dispatch &d,Plan& p,int &nodes,double stop){
    if(--nodes<0||now()>stop||remaining()<.5||!d.solve(p)||d.violation>1.e-6||d.totalCost>=bestObj+16)return;
    int bz=-1,bt=0,kind=0;
    double score=1.e-6;
    bool reverse=false;
    for(int z=0;z<Z;z++)for(int t=0;t<T;t+=4){
        double ch=0,dis=0;
        for(int j=t;j<t+4;j++){
            auto b=d.stor[z][j];
            double c=d.lp.x(b.ch),f=d.lp.x(b.dis),e=d.lp.x(b.extra),m=d.lp.x(b.more);
            ch+=c;dis+=f;
            if(min(c,e)>score){score=min(c,e);bz=z;bt=j;kind=-1;reverse=c<e;}
            if(min(f,m)>score){score=min(f,m);bz=z;bt=j;kind=1;reverse=f<m;}
        }
        if(min(ch,dis)>score){score=min(ch,dis);bz=z;bt=t;kind=0;reverse=ch<dis;}
    }
    if(bz==-1){
        Plan q=p;roundBatteries(d,q);
        if(d.solve(q))save(d,q);
        return;
    }
    auto &a=p.mode[bz],old=a;
    for(int k=0;k<2&&nodes>0;k++){
        int side=k^int(reverse);
        if(kind==0||!side){
            int dir=kind?kind:(side?1:-1);
            for(int t=bt/4*4;t<bt/4*4+4;t++){
                if(a[t]==2)a[t]=dir<0?3:4;
                if((a[t]==3&&dir>0)||(a[t]==4&&dir<0))a[t]=0;
            }
            if(kind)a[bt]=dir;
        }else if(kind<0)a[bt]=(a[bt]==2?4:0);
        else a[bt]=(a[bt]==2?3:0);
        batteryDive(d,p,nodes,stop);
        a=old;
    }
}

// First feasibility pass. Most often all base and intermediate units,
// except for outages, give a feasible commitment. For a weak import area
// cover shortages with additional units around the affected times.
bool cover(Dispatch& d,Plan &p){
    int zones=0;
    for(int z=0;z<Z;z++){
        int l=T,r=-1;
        double need=0;
        for(int t=0;t<T;t++){
            double q=d.lp.x(d.plus[z][t])+d.lp.x(d.upsl[t])/Z;
            if(q>1.e-6){
                l=min(l,t);r=t;need=max(need,q);
            }
        }
        if(r<0)continue;
        int pick=-1;double best=Inf;
        for(int i=0;i<G;i++){
            auto &g=gen[i];
            if(g.init||g.z!=z||count(p.on[i].begin(),p.on[i].end(),1))continue;
            double a=min(g.hi,g.lo+l*g.ramp);
            double score=8*max(0.,1.12*need-a)+g.hi;
            if(score<best){best=score;pick=i;}
        }
        if(pick<0)continue;
        auto &u=p.on[pick];
        int start=max(0,l-5);
        int end=min(T,max(r+6,start+gen[pick].minup));
        fill(u.begin()+start,u.begin()+end,1);
        ++zones;
    }
    return zones;
}
void initialSolve(Dispatch &d,Plan p){
    double stop=min(endTime-1.,now()+6.);
    for(int a=0;a<3&&now()<stop;a++){
        if(a){
            initialUnits(p);
            chooseLoads(p);
        }
        relax(p);
        for(int k=0;k<5&&now()<stop;k++){
            if(!d.solve(p)){d.lp.reset();break;}
            if(d.violation<1.e-6){
                Plan q=p;roundBatteries(d,q);
                if(!d.solve(q)){d.lp.reset();break;}
                if(save(d,q))return;
                int nodes=25;
                batteryDive(d,p,nodes,min(stop,now()+.3));
                if(bestObj<Inf)return;
                if(!d.solve(q))break;
            }
            if(!cover(d,p))break;
        }
    }
}
