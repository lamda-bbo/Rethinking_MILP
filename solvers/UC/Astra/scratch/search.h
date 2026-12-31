#pragma once
#include <memory>
#include <thread>
#include <mutex>
#include <atomic>
#include "master.h"
struct Incumbent {
    const char *file;
    mutex guard;
    atomic<double> cost{INF};
    atomic<bool> stop{false},settled{false};
    Plan plan;
    explicit Incumbent(const char *path):file(path){}
    bool publish(const Model &m,double c,const Plan &a,const VD &sol){
        lock_guard<mutex> lk(guard);
        if(!isfinite(c)||c>=cost.load()-1e-6)return false;
        if(!m.write(file,sol))return false;
        plan=a;cost=c;
        return true;
    }
};
struct Search {
    const Problem &p;
    const Model &m;
    Incumbent &record;
    bool local=false;
    Grid grid;
    Master::History hist;
    Plan incumbent;
    double ub=INF;
    int nodes=0,fails=0,leaves=0,maxDepth=0;
    mt19937 rng{31415};
    Search(const Problem &p,Incumbent &record,bool local=false):p(p),m(p.m),record(record),local(local),grid(p),hist(p.n){}
    void sync(){
        if(record.cost.load()<ub){
            lock_guard<mutex> lk(record.guard);
            ub=record.cost.load();incumbent=record.plan;
        }
    }
    bool submit(const Plan &a){
        for(int it=0;it<10&&remaining()>1;it++){
            Dispatch dp(grid,a);
            if(!dp.solve()||dp.cost>=ub-1e-5)return false;
            VD sol=dp.output();
            if(grid.check(sol,-1e-6)>0)continue;
            p.net.fillNetwork(sol);
            double c=m.validate(sol);
            if(c<ub&&record.publish(m,c,a,sol)){
                ub=c;incumbent=a;
                fprintf(stderr,"%.3fs %s #%d best cost %.6f\n",elapsed(),local?"local":"global",nodes,c);
                return true;
            }
            break;
        }
        return false;
    }
    set<Plan> seen;
    double dropped=INF,terminal=INF;
    void trial(Plan a,bool improve=false){
        if(seen.size()>30000)seen.clear();
        if(seen.count(a))return;
        seen.insert(a);
        Merit merit(p);
        double s=merit.score(a);
        if(s<ub-.01)submit(a);
        if(improve){
            auto order=p.change;
            shuffle(order.begin(),order.end(),rng);
            for(int k=0;k<3;k++){
                int n=0;
                for(int i:order)if(k==1||a[i])n+=merit.improve(a,i)>0;
                if(!n&&k>0)break;
            }
            if(seen.insert(a).second&&merit.score(a)<ub-.01)submit(a);
        }
    }
    struct Node {
        unique_ptr<Master> z;
        int depth;
        Master::Split split;
        double estimate;
        size_t bytes;
    };
    multimap<double,Node> queue;
    size_t memory=0;

    void insert(unique_ptr<Master> z,int depth){
        if(z->bestBound>=ub-.0001)return;
        auto v=z->branch(&hist);
        double e=z->estimate();
        if(v.i<0){
            terminal=min(terminal,z->bestBound);leaves++;trial(z->round());
            return;
        }
        if(nodes%5==0||e<100)trial(z->round(),nodes%350==0&&nodes>0);
        z->compact(1);
        z->release();
        double key=z->bestBound+e*4.;
        size_t bytes=120000;
        for(auto &v:z->cuts)for(auto &c:v)if(c.l.table)bytes+=p.n*sizeof(array<double,4>);
        for(auto &r:z->lp.rows)bytes+=64+8*r.a.capacity();
        memory+=bytes;
        queue.emplace(key,Node{move(z),depth,v,e,bytes});
        while(queue.size()>900||memory>(local?550000000ULL:1550000000ULL)){
            auto last=prev(queue.end());
            dropped=min(dropped,last->second.z->bestBound);
            memory-=last->second.bytes;
            queue.erase(last);
        }
    }
    // Rebase on admissible schedules after an ill-conditioned pivot or a
    // stalled restricted problem. All variable fixings remain in effect.
    bool retry(unique_ptr<Master> &z){
        if(remaining()<3)return false;
        Plan a=z->anchor;
        for(int i:p.change){
            auto &box=z->box[i];double weight=-1;
            for(auto [mask,w]:z->mix[i])if(box.ok(mask)&&w>weight){
                a[i]=mask;weight=w;
            }
            if(!box.ok(a[i])){
                for(auto c:z->columns[i])if(box.ok(c.mask)){a[i]=c.mask;break;}
            }
            if(!box.ok(a[i])){
                auto alt=p.gens[i].best(OCost{},box.must,box.ban,nullptr,box.noStart,box.noStop);
                if(alt.value>1e30)return false;
                a[i]=alt.mask;
            }
        }
        auto next=make_unique<Master>(grid,a,true);
        next->box=z->box;
        next->rates=z->rates;
        next->bestBound=z->bestBound;
        for(int i:p.change){
            for(auto c:z->columns[i])if(next->box[i].ok(c.mask))next->add(i,c.mask);
            if(next->box[i].ok(z->anchor[i]))next->add(i,z->anchor[i]);
        }
        if(!next->solve(false,ub))return false;
        if(next->bestBound<ub){
            next->compact(1);
            next->ramp=true;
            if(!next->solve(false,ub))return false;
        }
        z=move(next);
        return true;
    }
    void solveTree(Master &root,int cap=100000000,double until=INF){
        int target=nodes+cap;
        insert(make_unique<Master>(root),0);
        while(!queue.empty()&&remaining()>3&&now()<until&&nodes<target){
            auto it=queue.begin();
            if(record.stop.load())break;
            sync();
            Node top=move(it->second);queue.erase(it);
            memory-=top.bytes;
            Master &z=*top.z;
            if(z.bestBound>=ub-.0001)continue;
            int depth=top.depth;
            auto v=top.split; double parent=z.bestBound;
            maxDepth=max(depth,maxDepth);
            if(!local&&nodes%10000==0)fprintf(stderr,"%.2fs %d queued %zu depth %d leaves %d fail %d best %.3f current %.3f frac %.2f dims %zu x %d\n",elapsed(),nodes,queue.size(),depth,leaves,fails,ub,z.bestBound,top.estimate,z.lp.rows.size(),z.lp.n);
            for(int sign=0;sign<2;sign++){
                nodes++;
                auto child=sign?move(top.z):make_unique<Master>(z);
                if(!child->restrict(v.i,v.t,(v.fraction>.5)^sign)||!child->solve(false,ub)){
                    if(local||!retry(child)){fails++;continue;}
                }
                bool up=(v.fraction>.5)^sign;
                hist.v[v.i][v.t].add(up,child->bestBound-parent,up?1-v.fraction:v.fraction);
                insert(move(child),depth+1);
            }
        }
    }
    // Evaluate each commitment bit at the dual multipliers of the global
    // relaxation. These reduced costs focus the smaller integer searches on
    // changes with the greatest chance to improve the current schedule.
    struct Hints {
        Plan min,uncertain;
        vector<array<double,T>> regret;
        Hints(Master &root):min(root.p.n),uncertain(root.p.n),regret(root.p.n){
            root.prices();
            for(int i:root.p.change){
                const auto &g=root.p.gens[i];OCost c{};
                for(int t=0;t<T;t++)for(int k=1;k<=4;k++)c[t][k]=root.rates->rows[t][i][k-1];
                auto best=g.best(c);
                min[i]=best.mask;
                for(auto [a,w]:root.mix[i])if(w>1e-6)uncertain[i]|=a^best.mask;
                for(int t=0;t<T;t++){
                    Mask b=bit(t);
                    auto alt=g.best(c,b&~min[i],b&min[i]);
                    regret[i][t]=max(0.,alt.value-best.value);
                }
            }
        }
    };
    double random01(){return (rng()+.5)/4294967296.;}
    Box region(const Hints &h,const Plan &a,int round){
        int type=round%6;
        double cutoff=exp(log(50.)+random01()*log(60.));
        Mask window=full;
        if(type==1||type==4){
            int len=2+rng()%13;
            int start=rng()%(T-len+1);
            window=suffix(start)&~suffix(start+len);
        }
        double vary=type==2?.45:1.;
        vector<pair<double,int>> candidates;Plan free(p.n);
        for(int i:p.change){
            Mask diff=(h.min[i]^a[i])|h.uncertain[i];
            Mask mask=diff;
            double alt=INF;
            for(int t=0;t<T;t++)if(on(window,t)){
                alt=min(alt,h.regret[i][t]);
                if(h.regret[i][t]<cutoff)mask|=bit(t);
            }
            if(type==0)mask=diff;
            if(type==3)mask|=mask<<1|mask>>1;
            if(type==5&&diff)mask=full;
            mask&=window;
            if(!mask)continue;
            free[i]=mask;
            double w=1/(1+alt/500.);
            if(diff&window)w+=2+vary*(4+__builtin_popcountll(diff&window));
            if(a[i])w*=1.6;
            double r=-log(random01())/w;
            candidates.emplace_back(r,i);
        }
        sort(candidates.begin(),candidates.end());
        int size=6+rng()%17;
        if(type==1||type==4)size+=rng()%30;
        if(!round)size=100;
        for(int j=size;j<(int)candidates.size();j++)free[candidates[j].second]=0;
        Box b(p.n);
        for(int i:p.change)b[i]={a[i]&~free[i],full&~(a[i]|free[i])};
        return b;
    }
    void neighborhoods(Master &root,double until){
        Hints h(root);
        int solved=0,tries=0,lastImprovement=0;
        double lastPrice=INF,lastChange=now();
        for(int it=0;now()<until&&remaining()>4&&!record.stop.load();it++){
            sync();
            if(incumbent.empty())break;
            if(ub<lastPrice){
                lastPrice=ub;lastImprovement=it;lastChange=now();
            }
            // After the main queue empties, give the incumbent another
            // thousand neighborhoods if only a small estimated gap remains.
            if(record.settled.load()&&it-lastImprovement>=1000&&now()-lastChange>30)break;
            Plan a=incumbent;
            auto box=region(h,a,it);
            Master z=root;
            bool possible=true;
            for(int i:p.change)if(!box[i].ok(z.anchor[i])){
                bool ok=false;
                for(auto &c:z.columns[i])if(box[i].ok(c.mask))ok=true;
                if(!ok)z.add(i,a[i]);
            }
            z.box=move(box);
            for(int i:p.change)if(z.convex[i]>=0){
                if(!z.box[i].ok(z.anchor[i]))z.lp.fixed[z.convex[i]]=1;
                for(auto &c:z.columns[i])if(!z.box[i].ok(c.mask))z.lp.fixed[c.col]=1;
            }
            tries++;
            if(!z.lp.dual()||!z.solve(false,ub))possible=false;
            if(!possible){fails++;continue;}
            int cap=(it%3==0?480:150);
            if(z.bestBound<ub-.0001){
                trial(z.round());
                solveTree(z,cap,until);
                if(queue.empty())solved++;
                queue.clear();memory=0;
            }
            if(tries%500==0)fprintf(stderr,"%.2fs %d neighborhoods %d complete, %d nodes %d fail, best %.4f\n",elapsed(),tries,solved,nodes,fails,ub);
        }
    }
    unique_ptr<Master> relaxation(const Plan &a){
        for(int attempt=0;attempt<3&&remaining()>3;attempt++){
            auto root=make_unique<Master>(grid,a,attempt>0);
            if(!root->solve())continue;
            if(!local)root->watch();
            root->compact(1);
            root->ramp=attempt<2;
            if(!root->solve())continue;
            root->compact();
            return root;
        }
        return nullptr;
    }
    Plan descent(){
        Merit market(p);Plan a=p.init();
        for(int j=0;j<10;j++){
            auto order=p.change;shuffle(order.begin(),order.end(),rng);
            int im=0;
            for(int i:order)if(market.improve(a,i)>0)im++;
            if(!im||remaining()<3)break;
        }
        return a;
    }
    void run(){
        Plan a=descent();
        submit(a);
        auto initial=relaxation(a);
        if(!initial){
            // Keep searching for feasible improvements even in case of
            // numerical trouble with the master.
            while(remaining()>5)trial(descent());
            return;
        }
        Master &root=*initial;
        fprintf(stderr,"%.2fs root %zu cuts in grid, LP %zu x %d relaxation %.5f\n",elapsed(),grid.cuts.size(),root.lp.rows.size(),root.lp.n,root.bestBound);
        trial(root.round(),true);
        if(remaining()<4)return;

        // The second hardware thread explores neighborhoods of the
        // incumbent. Only immutable model data and the incumbent are shared.
        Search worker(p,record,true);
        worker.grid.cuts=grid.cuts;
        worker.grid.watched=grid.watched;
        worker.grid.activate=grid.activate;
        worker.rng.seed(945723);
        jthread companion([&](){
            worker.sync();
            auto restricted=worker.relaxation(a);
            if(restricted)worker.neighborhoods(*restricted,deadline-4);
        });
        solveTree(root);
        sync();
        // Allow for numerical noise below one cent in the cost estimate.
        bool closed=queue.empty()&&!fails&&min(terminal,dropped)>=ub-.01;
        if(closed)record.stop=true;
        else if(queue.empty()&&min(terminal,dropped)>=ub-1e-5*abs(ub))record.settled=true;
        fprintf(stderr,"%.3fs global search best %.4f nodes %d leaves %d failed %d max depth %d\n",elapsed(),ub,nodes,leaves,fails,maxDepth);
        companion.join();
        sync();
        fprintf(stderr,"%.3fs best %.6f\n",elapsed(),ub);
    }
};
