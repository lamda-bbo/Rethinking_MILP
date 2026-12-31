#pragma once
#include "search.h"
#include "pricing.h"
#include <mutex>
#include <thread>
#include <condition_variable>
#include <atomic>
#include <unordered_set>

uint64_t code(const Plan &p){
    uint64_t h=1;
    for(auto &a:p.on)for(int k=0;k<T;k+=8){
        uint64_t x;
        memcpy(&x,a.data()+k,8);
        h=(h^x)*0x3E8D1C65A1B7358DULL;
    }
    for(int x:p.start)h=(h+x)*0x8a1695614757cb43ULL;
    return h^(h>>29);
}

struct Adjustment{
    int id;
    Bits on{};
    int t=0;
    double bid=0,norm=0,key=0;
    void apply(Plan &p)const{
        if(id<G)p.on[id]=on;
        else p.start[id-G]=t;
    }
};

bool legalUnit(int i,const Bits &u){
    auto &g=gen[i];bool was=g.init;
    int age=T;
    for(int t=0;t<T;t++){
        if(g.fixed[t]>=0&&u[t]!=g.fixed[t])return false;
        if(u[t]!=was){
            if(age<(was?g.minup:g.mindown))return false;
            if(g.init&&!u[t]&&g.prev-g.ramp*t>g.lo+1e-6)return false;
            age=0;was=u[t];
        }
        age++;
    }
    return true;
}

// The dispatch thread owns the full-day LP and is the only writer
// of the MPS solution vector and output file during the search. Plans
// and price curves are passed by value across the thread boundary.
struct Refine {
    Dispatch &d;
    atomic<double> bound{Inf};
    mutex lock;
    condition_variable wake;
    map<double,Plan> inbox;
    unordered_set<uint64_t> sent,seen;
    Plan published;
    uint64_t last=0;
    Zones<Curve> inventoryPrice{};
    double inventoryBest=Inf;
    int revision=0;
    void sample(){
        if(d.totalCost>=inventoryBest||d.violation>1.e-6)return;
        lock_guard guard(lock);
        double weight=revision?.48:1.;
        inventoryBest=d.totalCost;
        revision++;
        for(int z=0;z<Z;z++)for(int t=0;t<T;t++){
            auto &x=inventoryPrice[z][t];
            double w=-d.lp.dual(d.stor[z][t].bal);
            x+=weight*(clamp(w,20.,80.)-x);
        }
    }
    bool prices(Zones<Curve>& p,int &old){
        lock_guard guard(lock);
        if(old==revision)return false;
        old=revision;p=inventoryPrice;return true;
    }
    int attempts=0,exact=0,rejected=0;
    vector<Adjustment> moves;
    vector<pair<int,int>> choice;
    uint64_t local=0;
    double relaxedCost=Inf;
    Plan base;
    int direction=0;
    double relaxBound;

    Refine(Dispatch& l,double lb):d(l),relaxBound(lb){publish();}
    void publish(){
        if(bestObj<bound){
            lock_guard guard(lock);
            bound=bestObj;
            published=incumbent;last=code(incumbent);
        }
    }
    bool receive(Plan &p,uint64_t &prev){
        lock_guard guard(lock);
        if(!last||last==prev)return false;
        p=published;prev=last;return true;
    }
    void suggest(const Plan &p,double score){
        if(score>bound+150)return;
        lock_guard guard(lock);
        if(!sent.insert(code(p)).second)return;
        inbox.emplace(score,p);
        if(inbox.size()>100)inbox.erase(prev(inbox.end()));
        wake.notify_one();
    }
    bool get(Plan &p,double &score){
        lock_guard guard(lock);
        if(inbox.empty())return false;
        auto it=inbox.begin();
        if(it->first>bound+100){inbox.clear();return false;}
        score=it->first;p=it->second;inbox.erase(it);
        return true;
    }
    // Get a feasible battery policy from a relaxed LP solution, then
    // branch on any conflicting actions if the potential saving merits it.
    void integer(Plan p,int depth,double seconds){
        double lower=d.totalCost;
        roundBatteries(d,p);
        if(!d.solve(p)){d.lp.reset();return;}
        if(d.violation<1.e-6)save(d,p);
        if(lower<bestObj+8&&d.totalCost>lower+20&&remaining()>.75){
            relax(p);
            batteryDive(d,p,depth,now()+seconds);
        }
        publish();
    }
    void test(Plan p,bool full){
        auto hash=code(p);
        if(!seen.insert(hash).second)return;
        relax(p);
        if(full)attempts++;else exact++;
        if(!d.solve(p,80000,bestObj+30)){
            if(d.lp.cutoffReached){rejected++;return;}
            d.lp.reset();return;
        }
        if(d.violation>1.e-6)return;
        sample();
        if(d.totalCost<bestObj+27)integer(p,full?22:9,full?.19:.075);
    }
    void addThermal(int i,const Prices &p){
        auto &u=base.on[i];auto &g=gen[i];
        UnitOracle::Table tab;oracle[i].fillTable(tab,p);
        Pattern q;q.on=u;
        double current=oracle[i].dispatch(tab,q);
        auto add=[&](const Bits& v){
            if(v==u||!legalUnit(i,v))return;
            q.on=v;
            double red=oracle[i].dispatch(tab,q)-current;
            double norm=0;
            for(int t=0;t<T;t++)if(v[t]!=u[t])norm+=g.hi*g.hi;
            moves.push_back({i,v,0,red,norm});
        };
        for(int t=0;t<T;t++)if(u[t]!=(t?bool(u[t-1]):g.init)){
            Bits a=u,b=u;
            for(int h=t;h<min(T,t+10)&&u[h]==u[t];h++){
                a[h]=!u[t];add(a);
            }
            for(int h=t-1;h>=max(0,t-10)&&u[h]!=u[t];h--){
                b[h]=u[t];add(b);
            }
        }
        if(u[T-1]){
            Bits a=u;
            for(int h=T-1;h>=T-12&&u[h];--h){a[h]=0;add(a);}
        }
        Bits v;oracle[i].choose(tab,v);add(v);
    }
    void addLoads(int i,const Prices &p){
        auto &b=job[i];int s=base.start[i];
        int lo=b.first,hi=b.last;
        for(int j:jobs[b.z].id)if(i!=j){
            if(base.start[j]<s)lo=max(lo,base.start[j]+job[j].len);
            else hi=min(hi,base.start[j]-b.len);
        }
        auto rc=[&](int x){
            double f=0;
            for(int k=0;k<b.len;k++)
                f+=b.power[k]*p[b.z][x+k]+b.up[k]*p[UP][x+k]+b.dn[k]*p[DN][x+k];
            return f;
        };
        double orig=rc(s);
        for(int t=lo;t<=hi;t++)if(t!=s){
            double sq=b.power[0]*b.power[0]*min(abs(t-s),b.len);
            moves.push_back({G+i,{},t,rc(t)-orig,sq});
        }
    }
    void build(){
        local=code(incumbent);base=incumbent;
        moves.clear();choice.clear();direction=0;
        relax(base);
        if(!d.solve(base))return;
        relaxedCost=d.totalCost;sample();
        Prices p;
        for(int t=0;t<T;t++){
            p[UP][t]=max(0.,d.lp.dual(d.ru[t]));
            p[DN][t]=max(0.,d.lp.dual(d.rd[t]));
            for(int z=0;z<Z;z++)p[z][t]=d.lp.dual(d.bal[z][t]);
        }
        if(relaxedCost<bestObj+8&&remaining()>1)integer(base,45,.3);
        double gap=bestObj+28-relaxedCost;
        for(int i=0;i<G;i++)addThermal(i,p);
        for(int i=0;i<J;i++)addLoads(i,p);
        for(auto &v:moves){
            v.key=v.bid/(10+pow(v.norm,.65))+rand01()*.001;
        }
        sort(moves.begin(),moves.end(),[](auto &a,auto &b){return a.key<b.key;});
        for(int i=int(moves.size())-1;i>=0;i--)if(moves[i].bid<gap)
            choice.emplace_back(i,-1);
    }
    bool polish(){
        if(bestObj>relaxBound*1.02)return false;
        if(local!=code(incumbent)){build();return true;}
        for(int k=0;k<20;k++){
            Plan q=base;
            if(!choice.empty()){
                auto [i,j]=choice.back();choice.pop_back();
                moves[i].apply(q);if(j>=0)moves[j].apply(q);
            }else{
                if(moves.size()<2||++direction>2600)return false;
                int a=irand(min(80,(int)moves.size()));
                int b=irand(moves.size());
                if(moves[a].id==moves[b].id||moves[a].bid+moves[b].bid>bestObj+26-relaxedCost)continue;
                moves[a].apply(q);moves[b].apply(q);
                if(moves[a].id>=G&&moves[b].id>=G){
                    int i=moves[a].id-G,j=moves[b].id-G;
                    if(job[i].z==job[j].z&&q.start[i]<q.start[j]+job[j].len&&q.start[j]<q.start[i]+job[i].len)continue;
                }
            }
            if(seen.count(code(q)))continue;
            test(q,false);return true;
        }
        return direction<=2600;
    }
    void run(){
        rng.seed(6141);
        int quota=0;
        while(remaining()>1.25){
            double score;
            Plan p;
            if(quota<=0&&get(p,score)){
                test(p,true);
                quota=bestObj<Inf?4:0;
            }else{
                if(!polish()){
                    unique_lock guard(lock);
                    wake.wait_for(guard,chrono::milliseconds(10));
                }
                quota=max(0,quota-1);
            }
        }
        fprintf(stderr,"Checked %d proposals and %d changes, trimmed %d, pivots %lld\n",attempts,exact,rejected,d.lp.total);
    }
};
