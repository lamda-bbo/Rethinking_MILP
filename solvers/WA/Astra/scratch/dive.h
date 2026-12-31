#pragma once
#include "model.h"
#include "interior.h"
#include "decomp.h"
#include <memory>

struct Search {
    const Model &M;
    Answer &ans;
    double price=0, bestcore=1e30, stop;
    Search(const Model &M,Answer &ans):M(M),ans(ans){}
    mt19937 rng{555};
    using LP=unique_ptr<Interior>;
    Ints core,hard,decision;
    double uniform(){return rng()*(1./4294967296.);}

    LP solve(const Ints &st,double cutoff=1e30,double tol=1e-5) {
        if(ans.expired(stop))return {};
        LP ip=make_unique<Interior>(M,st);
        bool ok=ip->solve(tol,cutoff);
        if(!ok && (!isfinite(ip->gap) || ip->gap>1e-3 || ip->infeas>1e-6)) return {};
        ans.offer(ip->z.x,5e-6);
        return ip;
    }

    // Finish with the less expensive fractional decisions.
    void finish(Ints st,LP ip) {
        if(!ip)return;
        double target=ceil(ip->obj-1e-5);
        for(int it=0;it<50 && ip && !ans.expired(stop);it++){
            if(ip->obj>ans.target()+1e-6 || ip->obj>target+.1)break;
            auto &z=ip->z;
            int pick=-1,dir=0;
            double score=-1;
            Ints order;
            double sum=0;
            for(int j:ip->freeW){
                double y=z.y[j];
                if(y<1e-4 || y>1-1e-4)continue;
                order.push_back(j);sum+=y;
                double off=0,t=0;
                for(int e:M.workers[j]){
                    int i=M.edges[e].i;
                    off+=z.b[e]*(z.t[i]-ip->L[e]);
                    t+=z.t[i];
                }
                double on=max(0.,1-t/M.cap[j]);
                if(on<.001 && M.workers[j].size()>3)on=0;
                double q=on*.5+off*.5+abs(y-.5)*.1;
                if(q>score) {
                    score=q;pick=j;
                    dir=y>.5 || (on<.01 && y>.26 && M.workers[j].size()>=4)?1:-1;
                }
            }
            if(pick<0)break;
            if(it==0 || it==5 || order.size()<=3) {
                Ints tst=st;
                sort(order.begin(),order.end(),[&](int j,int k){return z.y[j]>z.y[k];});
                for(int j:ip->freeW)tst[j]=z.y[j]>.9999?1:-1;
                for(int k=0;k<min(int(order.size()),int(ceil(sum-1e-5)));k++)tst[order[k]]=1;
                solve(tst);
                if(ans.best<=target)break;
            }
            st[pick]=dir;
            LP a=solve(st,target+.001);
            if(!a || a->obj>target+1e-5){
                st[pick]=-dir;
                a=solve(st,target+.001);
            }
            ip=move(a);
        }
    }

    // Round a batch of confident decisions, then allow all remaining
    // flows and reserve sizes to adapt before doing the next batch.
    double dive(Ints st,int mode){
        LP ip=solve(st);
        double eta=(mode==0?.84:.65+.28*uniform());
        for(int it=0;it<80 && ip && !ans.expired(stop);it++){
            if(ip->obj>bestcore+.02)return ip->obj;
            auto &z=ip->z;
            struct Item {double score;int j,dir;};
            vector<Item> options;
            for(int j:ip->freeW){
                double y=z.y[j];
                if(y<1e-4 || y>1-1e-4)continue;
                double t=0,off=0;
                for(int e:M.workers[j]){
                    int i=M.edges[e].i;
                    t+=z.t[i]; off+=z.b[e]*(z.t[i]-ip->L[e]);
                }
                double on=max(0.,1-t/M.cap[j]);
                if(M.cap[j]*price<1.014*M.cost[j] && on<.05)continue;
                if(M.cap[j]*price<1.014*M.cost[j] && off<.006)continue;
                double bias=log((off+.005)/(.005+on));
                double b=log((y+.001)/(1.001-y));
                double beta=(mode==0?.66:.15+.7*uniform());
                double pref=beta*b+(1-beta)*bias+log((1-eta)/eta)*.36;
                if(mode!=0)pref+=(uniform()-.5)*2.;
                double score=abs(pref)+.01;
                if(mode)score*=.3+uniform();
                options.push_back({score,j,pref>0?1:-1});
            }
            if(options.empty()){
                if(ip->obj<bestcore){
                    bestcore=ip->obj;
                    core=st;
                    decision=st;
                    for(int j:ip->freeW)decision[j]=ip->z.y[j]>.5?1:-1;
                }
                double result=ip->obj;
                if(result<=ans.target()+1e-6)finish(move(st),move(ip));
                return result;
            }
            sort(options.begin(),options.end(),[](Item a,Item b){return a.score>b.score;});
            int n=max(1,int(options.size()*(mode?.2+.48*uniform():.33)));
            for(int k=0;k<n;k++)st[options[k].j]=options[k].dir;
            ip=solve(st,bestcore+.025);
        }
        return 1e30;
    }
    // Tabu search over the workers with the most capacity per unit
    // cost. Leave marginal decisions continuous to compare neighbors by
    // the cost after optimizing the remaining allocation.
    void local(double until,int moves=10000){
        if(core.empty())return;
        stop=until;
        Ints movable;
        Ints st=hard;
        vector<uint64_t> key(M.n);
        for(int j=0;j<M.n;j++){
            key[j]=((uint64_t)rng()<<32) ^ rng();
            if(!hard[j] && !M.workers[j].empty() && M.cap[j]*price>1.018*M.cost[j]){
                st[j]=decision[j];
                movable.push_back(j);
            }
        }
        uint64_t code=0;
        for(int j:movable)if(st[j]>0)code^=key[j];
        LP ip=solve(st);
        if(!ip)return;
        if(movable.empty())return;
        double record=1e30;
        Ints best=st,tabu(M.n,-100);
        unordered_map<uint64_t,double> seen;
        seen[code]=ip->obj;
        int last=0;
        for(int step=0;ip && step<moves && !ans.expired(stop);step++){
            if(ip->obj<record-1e-6){
                best=st;record=ip->obj;last=step;
                decision=st;
                for(int j:ip->freeW)decision[j]=ip->z.y[j]>.5?1:-1;
                if(record<ans.target()-1e-5) {
                    dive(st,0);
                    if(record<ans.target()-1e-5)finish(st,solve(st));
                }
            }
            vector<pair<double,int>> flips;
            auto &z=ip->z;
            for(int j:movable) {
                if(tabu[j]>step)continue;
                double t=0,idle=0,loss=0,pg=0;
                for(int e:M.workers[j]){
                    int i=M.edges[e].i;t+=z.t[i];
                    idle+=z.t[i]-z.x[e];
                    loss+=z.b[e]*max(0.,z.t[i]-M.demand[i]/(M.jobs[i].size()-1));
                    pg=max(pg,z.p[i]);
                }
                double c=M.cap[j], rank=0;
                if(st[j]>0){
                    if(idle>.05 && z.q[j]*c>1.01 && uniform()<.992)continue;
                    rank=max(0.,price*c-1-min(.2,loss*.75))+max(0.,t-c)*.9;
                    if(z.r[j]>.0001)rank=0;
                }else{
                    if(t<.13 && uniform()<.95)continue;
                    rank=max(0.,1-min(c,t)*pg)*.4+max(0.,.05-(c*pg-1));
                }
                rank+=(uniform()-.5)*.20;
                auto it=seen.find(code^key[j]);
                if(it!=seen.end() && it->second>ip->obj+.02)continue;
                flips.emplace_back(rank,j);
            }
            sort(flips.begin(),flips.end());
            double score=1e30;
            int pick=-1;
            int cnt=0;
            LP tmp;
            int width=step-last<=2?55:16;
            for(auto [rank,j]:flips){
                auto found=seen.find(code^key[j]);
                double merit;
                LP a;
                if(found==seen.end()){
                    if(cnt>=width || ans.expired(stop))continue;
                    st[j]*=-1;
                    a=solve(st,ip->obj+.45);
                    merit=a?a->obj:1e30;
                    cnt++;
                    seen[code^key[j]]=merit;
                    st[j]*=-1;
                }else merit=found->second;
                double v=merit+uniform()*(step-last<2?.002:.024);
                if(v<score){
                    score=v;pick=j;
                    tmp=move(a);
                }
                if(score<min(record,ip->obj)-.04 && cnt>=6)break;
            }
            if(pick<0 || step-last>18){
                st=best;last=step;
                fill(tabu.begin(),tabu.end(),-100);
                for(int k=0;k<3 && !flips.empty();k++){
                    int j=flips[rng()%min((int)flips.size(),24)].second;
                    st[j]*=-1;
                }
                code=0;for(int j:movable)if(st[j]>0)code^=key[j];
                ip=solve(st);
            }else {
                tabu[pick]=step+4+rng()%10;
                st[pick]*=-1;code^=key[pick];
                ip=tmp?move(tmp):solve(st);
            }
        }
    }
    // Keep a beam of different partial selections. For each split, try
    // both values of a worker whose fractional solution is costly to
    // round. Rank by the relaxation bound plus an estimate of the
    // remaining rounding losses. The estimate is used only for ranking.
    struct Node {
        Ints st;
        int branch;
        double estimate;
    };
    void beam(double until){
        constexpr int width=60;
        constexpr double alpha=.20;
        stop=until;
        vector<Node> frontier={{hard,-1,0}};
        for(int depth=0;depth<80 && !frontier.empty() && !ans.expired(stop);depth++){
            vector<Node> next;
            for(const auto &node:frontier){
                for(int dir:{1,-1}){
                    if(ans.expired(stop))return;
                    if(dir<0 && node.branch<0)break;
                    Ints st=node.st;
                    if(node.branch>=0)st[node.branch]=dir;
                    LP a=solve(st,ans.target()+5e-5);
                    if(!a || a->obj>ans.target()+5e-5)continue;
                    double penalty=0,score=-1;
                    int best=-1;
                    const auto &z=a->z;
                    for(int j:a->freeW){
                        double y=z.y[j];
                        if(y<1e-4 || y>1-1e-4)continue;
                        double off=0,t=0;
                        for(int e:M.workers[j]){
                            int i=M.edges[e].i;
                            t+=z.t[i];
                            off+=z.b[e]*(z.t[i]-a->L[e]);
                        }
                        double on=max(0.,1-t/M.cap[j]);
                        penalty+=min(on,off);
                        double sc=(on+.01)*(off+.01);
                        if(sc>score){score=sc;best=j;}
                    }
                    if(penalty<.022 || best<0 || score<.00035){
                        finish(move(st),move(a));
                    }else{
                        next.push_back({move(st),best,a->obj+alpha*penalty});
                    }
                }
            }
            sort(next.begin(),next.end(),[](auto &x,auto &y){return x.estimate<y.estimate;});
            if((int)next.size()>width)next.resize(width);
            frontier=move(next);
        }
    }
    void run(const Ints &base,double p,double until,int trials=100000){
        stop=until;price=p;hard=base;
        for(int trial=0;trial<trials && !ans.expired(stop);trial++){
            Ints st=base;
            if(!core.empty() && trial%7!=1){
                // Vary the neighborhood by dropping some previous choices.
                double rate=.15+.76*uniform();
                Ints release(M.m,0);
                bool focus=uniform()<.65;
                if(focus)for(int &f:release)f=uniform()<rate;
                for(int j=0;j<M.n;j++)if(!st[j] && core[j]){
                    bool reset=uniform()<(focus?.06:rate);
                    for(int e:M.workers[j])if(release[M.edges[e].i])reset=true;
                    if(!reset)st[j]=core[j];
                }
                if(trial%5==3){
                    for(int j=0;j<M.n;j++)if(!st[j] && !M.workers[j].empty() && price*M.cap[j]>1.03*M.cost[j] && uniform()<.66)st[j]=decision[j];
                }
            }
            dive(move(st),trial%5);
        }
    }
};
