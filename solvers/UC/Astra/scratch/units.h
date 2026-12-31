#pragma once
#include "model.h"
using Mask = uint64_t;
constexpr Mask full=(1ULL<<T)-1;
inline Mask bit(int t){return 1ULL<<t;}
inline Mask suffix(int t){return full&(full<<t);}
inline bool on(Mask a,int t){return (a>>t)&1;}
// The production equality represents p as the online minimum plus
// the sum of the segment columns. The ramp rows operate on this sum.
// sy is the reduction of the power plus reserve limit at startup.
// sz is the reduction of the power limit just before shutdown.
struct Slot {
    int u=-1,y=-1,z=-1,p=-1,r=-1;
    VI x,k;
    vector<Mask> allow;
    double lo=0,hi=0,sy=0,sz=0,up=INF,down=INF;
    double onlineCost=0;
    int upTime=1,downTime=1;
};
struct Unit {
    array<Slot,T> h;
    int init=0,bus=-1;
    Mask mustOn=0,cannotStop=0;
    double initMax=INF,initMin=0;
};
struct Data {
    const Model &m;
    int ng,nb,nf;
    vector<Unit> g;
    VD load,res;
    vector<VI> flow,shed,ov;
    vector<VD> demand;
    VI bal,volt;
    vector<VI> lines;
    Data(const Model &m): m(m),ng(m.ng),nb(m.nb),nf(m.nf),g(ng),load(T),res(T),flow(T,VI(nf)),shed(T,VI(nb)),ov(T,VI(nf)),demand(T,VD(nb)),bal(nb),volt(nf-nb+1),lines(T) {
        for(int i=0;i<(int)m.vars.size();i++){
            auto &v=m.vars[i]; int t=v.t;
            require(t>=0&&t<T,"time");
            if(v.type=='f')flow[t][v.i]=i;
            else if(v.type=='o')ov[t][v.i]=i;
            else if(v.type=='d')shed[t][v.i]=i;
            else {
                Slot &s=g[v.i].h[t];
                switch(v.type){
                    case 'u':s.u=i;break;
                    case 'y':s.y=i;break;
                    case 'z':s.z=i;break;
                    case 'p':s.p=i;break;
                    case 'r':s.r=i;break;
                    case 'x':s.x.push_back(i);break;
                    case 'k':s.k.push_back(i);s.allow.push_back(full);break;
                    default:require(false,"unknown column");
                }
            }
        }
        for(int ir=0;ir<(int)m.rows.size();ir++){
            auto &r=m.rows[ir];
            auto terms=m.terms(r);
            if(r.type=='b'){
                if(!r.t)bal[r.i]=ir;
                for(auto [a,i]:terms){
                    const auto &v=m.vars[i];
                    if(v.type=='p')g[v.i].bus=r.i;
                }
                demand[r.t][r.i]=-r.b; load[r.t]-=r.b;
            } else if(r.type=='v'){
                if(!r.t)volt[r.i]=ir;
            } else if(r.type=='l'){
                lines[r.t].push_back(ir);
            } else if(r.type=='R'){
                auto &first=m.vars[terms[0].v];
                auto &last=m.vars[terms.back().v];
                Unit &u=g[first.i];
                Slot &s=u.h[first.t];
                if(r.sense=='G')res[first.t]=r.b;
                else if(r.sense=='E'){
                    if(first.type=='u'&&last.t==0)u.init=int(r.b);
                    if(first.type=='p'){
                        for(auto [a,v]:terms)if(v==s.u)s.lo=-a;
                    }
                } else if(first.type=='p'){
                    if(r.n>=2&&m.vars[terms[1].v].type=='p'){
                        auto &s2=u.h[first.t+1];
                        if(terms[0].a==-1)s2.up=r.b;
                        else s.down=r.b;
                    } else if(terms[0].a<0){
                        u.initMin=max(0.,-r.b);
                    } else if(r.b!=0){
                        u.initMax=r.b;
                    } else {
                        for(auto [a,v]:terms){
                            if(v==s.u)s.hi=-a;
                            if(v==s.y)s.sy=a;
                            if(m.vars[v].type=='z')s.sz=a;
                        }
                    }
                } else if(last.type=='k'){
                    auto &sk=u.h[last.t];
                    Mask a=r.b>0?full:0;
                    for(auto [c,v]:terms)if(m.vars[v].type=='z')a|=bit(m.vars[v].t);
                    sk.allow[last.j]=a;
                } else if(last.type=='y')s.upTime=r.n-1;
                else if(last.type=='z')s.downTime=r.n-1;
                else require(false,"unexpected R");
            }
        }
        for(auto &u:g)for(int t=0;t<T;t++){
            Slot &s=u.h[t];
            if(t==0)s.up=u.initMax;
            if(!s.k.empty())require(find(s.allow.begin(),s.allow.end(),full)!=s.allow.end(),"unconditional start type");
            s.onlineCost=m.vars[s.u].c;
            if(m.vars[s.z].hi==0 || (t>0 && u.h[t-1].hi-u.h[t-1].sz<u.h[t-1].lo-1e-8))u.cannotStop|=bit(t);
            if(u.init && (u.cannotStop&((bit(t+1)-1)))==bit(t+1)-1)u.mustOn|=bit(t);
            sort(s.x.begin(),s.x.end(),[&](int i,int j){return m.vars[i].c<m.vars[j].c;});
        }
    }
};
