#pragma once
#include "search.h"
#include "round.h"
#include "slot.h"
#include "crossover.h"
#include "loadbeam.h"
#include "pairs.h"
#include <memory>
#include <unordered_set>

#include "refine.h"
int distance(const Plan &p,const Plan &q){
    int d=0;
    for(int i=0;i<G;i++)d+=p.on[i]!=q.on[i];
    for(int i=0;i<J;i++)d+=p.start[i]!=q.start[i];
    return d;
}

struct Solution{
    Plan p;
    double obj=Inf,viol=0;
    uint64_t hash=0;
    double score()const{return obj+(viol<1e-5?0.:min(50000.,4200.+1400*viol));}
};
struct Explore{
    Refine &worker;
    uint64_t shared=0;
    Screening ctx;
    Approx init;
    Trainer train;
    Master &m;
    Pairs pairs;
    Crossover cross;
    LoadBeam beam;
    FastPlan fp;
    vector<Solution> elite;

    array<Bits,G> target;
    vector<int> interesting;
    double bias=0;
    int priceVersion=0,sweeps=0,iters=0;
    Zones<Curve> guide;
    Explore(Refine& d_,Master& m_):worker(d_),m(m_){}
    void start(){
        pairs.init();init.make(m);
        ctx.prepare(m);train.init(ctx);beam.init(ctx);guide=ctx.storage;
        computeBias();
        for(int i=0;i<G;i++){
            Pattern q;oracle[i].price(m.center,q);
            target[i]=q.on;
            auto &g=gen[i];
            if(g.minup==12 || (g.init&&count(g.fixed.begin(),g.fixed.end(),0)))interesting.push_back(i);
        }
    }
    void computeBias(){
        bias=0;
        for(int z=0;z<Z;z++){
            auto &a=ctx.storage[z];
            bias+=bat[z].Eend*a[T-1]-bat[z].E0*a[0];
            for(int t=1;t<T;t++)bias-=bat[z].E*max(0.,a[t]-a[t-1]);
        }
    }
    // Use dual information from full schedules to value stored energy
    // in the inexpensive one-period evaluations.
    void calibrate(){
        Zones<Curve> p;
        if(!worker.prices(p,priceVersion))return;
        for(int z=0;z<Z;z++)for(int t=0;t<T;t++){
            auto &b=bat[z];auto &q=train.slot[t];
            double v=ctx.storage[z][t]=.2*guide[z][t]+.8*p[z][t];
            q.lp.v[q.charge[z]].c=b.cch-b.ch*v;
            q.lp.v[q.discharge[z]].c=b.cdis+b.dis*v;
        }
        for(auto &v:train.slot)v.lp.reset();
        train.cached=false;
        ctx.build();computeBias();
        for(auto list:{&elite,&bank}){
            for(auto &q:*list){
                fp.set(ctx,q.p);q.obj=fp.val()+bias;
            }
            sort(list->begin(),list->end(),[](auto &x,auto &y){return x.score()<y.score();});
        }
    }
    void enter(Solution s){
        if(s.obj>Inf/2)return;
        if(s.viol<1e-5)worker.suggest(s.p,s.obj);
        for(int i=0;i<(int)elite.size();i++){
            auto &q=elite[i];
            if(q.hash==s.hash)return;
            if(distance(q.p,s.p)<4){
                if(s.score()>=q.score())return;
                elite.erase(elite.begin()+i);break;
            }
        }
        auto it=lower_bound(elite.begin(),elite.end(),s.score(),[](const Solution& a,double b){return a.score()<b;});
        elite.insert(it,s);
        if(elite.size()>50)elite.pop_back();
    }
    Solution price(const Plan& p){
        double v=train.train(ctx,p);
        fp.set(ctx,p);
        return {p,fp.val()+bias,v,code(p)};
    }
    Plan newPlan(){
        init.reg=.15+rand01()*1.3;init.zreg=.2+rand01()*1.5;
        return init.generate(12000,25000);
    }
    Plan parent(double power=2.){
        return elite[int(pow(rand01(),power)*elite.size())].p;
    }
    int perturb(Plan &p){
        int frozen=-1;
        int type=irand(10);
        if(type<4){
            int z=irand(Z);
            auto q=parent(1.);
            if(rand01()<.4)q=newPlan();
            double prob=rand01()*.6+.1;
            bool area=irand(2);
            for(int i=0;i<G;i++)if(area?gen[i].z==z:rand01()<prob)p.on[i]=q.on[i];
            for(int k=0;k<Z;k++)if(area?k==z:rand01()<prob)for(int j:jobs[k].id)p.start[j]=q.start[j];
        }else if(type<8){
            int n=1+irand(4);
            for(int j=0;j<n;j++){
                int i=interesting[irand(interesting.size())];
                auto &g=gen[i];auto &b=p.on[i];
                if(target[i]!=b&&rand01()<.5)b=target[i];
                else if(g.minup==24){
                    bool active=b[T-1];int t=T-1;while(t>=0&&g.fixed[t]<0)b[t--]=!active;
                }else{
                    bool active=count(b.begin()+10,b.end(),1)>0;
                    b.fill(0);
                    if(g.init)b[0]=b[1]=1;
                    if(!active){
                        int l=rand01()<.6?60+irand(12):0;
                        fill(b.begin()+l,b.end(),1);
                    }
                }
                frozen=i;
            }
        }else{
            int z=irand(Z);
            auto q=newPlan();
            for(int j:jobs[z].id)p.start[j]=q.start[j];
            frozen=z+G;
        }
        return frozen;
    }
    void complement(int exclude,double temp,int maxn=2){
        double mn=fp.val();
        for(int rep=0;rep<maxn;rep++){
            Plan pick=fp.p;
            double cost=mn;
            int chosen=-1;
            for(int i=0;i<G+Z;i++)if(i!=exclude){
                if(i<G){
                    if(gen[i].minup==24&&gen[i].fixed[T/2]!=0&&irand(5))continue;
                    if(gen[i].minup==4&&gen[i].hi>400&&irand(3))continue;
                    auto u=fp.p.on[i];
                    if(!fp.optUnit(i))continue;
                    double c=fp.val()+fp.noise(temp);
                    if(c<cost){cost=c;pick=fp.p;chosen=i;}
                    fp.unit(i,-1);
                    fp.p.on[i]=u;
                    fp.unit(i,1);
                }else{
                    int z=i-G;
                    auto s=fp.p.start;
                    if(!fp.optLine(z))continue;
                    double c=fp.val()+fp.noise(temp);
                    if(c<cost){cost=c;pick=fp.p;chosen=i;}
                    for(int j:jobs[z].id){
                        fp.batch(j,-1);
                        fp.p.start[j]=s[j];
                        fp.batch(j,1);
                    }
                }
            }
            if(chosen<0)return;
            fp.set(ctx,pick);mn=fp.val();
        }
    }
    int switchOne(Plan& p){
        int i=-1;
        double score=-1;
        for(int j=0;j<G;j++){
            if(p.on[j]==target[j])continue;
            double d=0;
            for(int t=0;t<T;t++)d+=(p.on[j][t]!=target[j][t]);
            double c=rand01()*sqrt(.03*gen[j].hi*d+100.);
            if(c>score)i=j,score=c;
        }
        if(i>=0&&irand(3)){
            p.on[i]=target[i];return i;
        }
        i=interesting[irand(interesting.size())];
        if(irand(4)==0){
            int z=irand(Z);fp.set(ctx,p);
            fp.damping=rand01()*.08;
            fp.optLine(z,300+3000*rand01());fp.damping=1;
            p=fp.p;return G+z;
        }
        auto &g=gen[i];auto &u=p.on[i];
        if(g.minup==24){
            bool active=u[T-1];int t=T-1;while(t>=0&&g.fixed[t]<0)u[t--]=!active;
        }else if(count(u.begin()+2,u.end(),1)>0&&irand(2)){
            u.fill(0);if(g.init)u[0]=u[1]=1;
        }else{
            if(!irand(3))u.fill(1);
            else{
                int first=60+irand(13);
                u.fill(0);
                if(g.init)u[0]=u[1]=1;
                fill(u.begin()+first,u.end(),1);
            }
        }
        return i;
    }
    int coupled(double temp){
        int type=irand(10);
        int i=interesting[irand(interesting.size())],j=interesting[irand(interesting.size())];
        if(type<=3){
            i=G+irand(Z);j=G+irand(Z);
        }else if(type<=6){
            j=G+(irand(2)?irand(Z):gen[i].z);
        }else{
            if(irand(2)){
                int z=gen[i].z;
                for(int k=0;k<20;k++){
                    j=interesting[irand(interesting.size())];
                    if(j!=i&&gen[j].z==z)break;
                }
            }
        }
        if(i==j)return 0;
        double d=pairs.optimize(fp,i,j,temp);
        return d>1;
    }
    // Propose a set of changes at once. The temporal crossover will
    // decide which of them are worth adopting together.
    Plan alternatives(Plan p){
        int mode=irand(5);
        int z=irand(Z);
        for(int i:interesting){
            auto &g=gen[i];
            auto &u=p.on[i];
            if(u!=target[i]&&irand(3)){u=target[i];continue;}
            if(g.minup==24||irand(4)==0)continue;
            if(mode==0&&g.hi>300)continue;
            if(mode==1&&g.z!=z)continue;
            if(mode==2&&g.hi>600)continue;
            if(!irand(3)){
                auto &v=init.cand[i];
                u=v[irand(v.size())].bits;
                continue;
            }
            if(g.init&&mode<=2){
                if(u[30]){u.fill(0);u[0]=u[1]=1;}
                else u.fill(1);
            }else{
                if(irand(3)==0)continue;
                if(u[75]&&irand(2)){u.fill(0);if(g.init)u[0]=u[1]=1;}
                else{
                    int l=irand(3)?60+irand(13):irand(4)*4;
                    if(l<15&&g.init)l=0;
                    if(!g.init)u.fill(0);
                    fill(u.begin()+l,u.end(),1);
                    if(!legalUnit(i,u))u=target[i];
                }
            }
        }
        return p;
    }
    vector<Solution> bank;
    int epoch=0,age=0;
    void refresh(){
        if(!elite.empty()){
            bank.push_back(elite.front());
            sort(bank.begin(),bank.end(),[](auto &a,auto &b){return a.score()<b.score();});
            if(bank.size()>16)bank.pop_back();
        }
        elite.clear();age=0;epoch++;
    }
    void step(){
        iters++;age++;
        Plan p;
        int frozen=-1;
        bool restart=elite.empty()||age<=4||irand(18)==0;
        bool merge=!restart&&irand(4)==0;
        bool swap=!restart&&!merge&&irand(5)<2;
        bool soft=restart||(!swap&&!merge&&irand(3)==0);
        if(restart){
            p=newPlan();
            if(irand(2)){
                for(int i:interesting)if(gen[i].hi>300&&irand(3))p.on[i]=target[i];
                frozen=-2;
            }
        }
        else{
            p=parent(irand(2)?2.:8.);
            if(merge){
                fp.set(ctx,p);
                Plan q=irand(2)?parent(.78):alternatives(p);
                if(!bank.empty()&&age>85&&!irand(3))q=bank[irand(bank.size())].p;
                if(irand(4)==0)perturb(q);
                p=cross.run(fp,q,10,irand(2)?0.:rand01()*2000);
            }else if(swap)frozen=switchOne(p);
            else if(irand(5))frozen=perturb(p);
        }
        int n=restart?22:irand(6)+2;
        double hot=restart?5000.:pow(10,rand01()*1.55+1.95);
        if(swap)hot=irand(2)?0:600;
        if(merge){n=irand(4)+1;hot=irand(3)?0:800;}
        if(!restart&&irand(4)==0)hot=0;
        fp.set(ctx,p);
        if(swap)complement(frozen,rand01()*600,2);
        if((!merge&&irand(12)==0)||(restart&&irand(3)==0)){
            if(irand(2)){
                for(int j=0;j<3;j++){
                    int i=interesting[irand(interesting.size())];auto &g=gen[i];
                    if(g.init)continue;
                    fp.unit(i,-1);
                    fill(fp.p.on[i].begin()+60+irand(10),fp.p.on[i].end(),1);
                    fp.unit(i,1);
                }
            }
            double r=irand(2)?rand01()*1800:0;
            beam.search(fp,4+irand(3),90+irand(290),r);
        }
        Solution candidate;
        int pairCount=irand(5)==0?irand(12)+2:0;
        for(int k=0;k<pairCount/3;k++)coupled(hot*.35);
        for(int i=0;i<n+7;i++){
            fp.damping=soft?min(1.,.015*exp(4.5*i/n)):1;
            int nc=fp.sweep(i<n?hot*exp(-4.*i/n):0,i==n||i==n+4?0:1,(i<2||(frozen==-2&&i<n-2))?frozen:-1);
            if(i==n-1||i==n+1){
                for(int k=0;k<pairCount;k++)nc+=coupled(i==n-1?hot*.07:0.);
            }
            sweeps++;
            if(i+1>=n||i%6==5){
                Solution q=price(fp.p);
                if(i>=n-1&&q.score()<candidate.score())candidate=q;
                if(!nc&&i>=n+1)break;
            }
        }
        fp.damping=1;
        if(!elite.empty()&&irand(3)==0){
            auto &q=elite[int(rand01()*rand01()*elite.size())];
            fp.set(ctx,q.p);
            auto r=cross.run(fp,candidate.p,10);
            if(code(r)!=q.hash&&code(r)!=candidate.hash){
                fp.set(ctx,r);
                fp.sweep(0,1);
                enter(price(fp.p));
            }
        }
        enter(candidate);
    }
    void run(double stop){
        while(now()<stop){
            if(age>265&&remaining()>55)refresh();
            if(iters%220==175&&remaining()>6)calibrate();
            if(remaining()<42&&bank.size()){
                for(auto &q:bank)enter(q);
                bank.clear();
            }
            step();
            if(iters%25==0&&(age>120||!epoch)){
                Plan other;
                if(worker.receive(other,shared))enter(price(other));
            }

        }
    }
};
