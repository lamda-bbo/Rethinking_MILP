#pragma once
#include "dive.h"

// Full branch and bound. If h workers in group H are on, and their
// shared workers give R units to the other group, h - price * R >= B
// from HardSearch. Substitute this bound for a fraction rho of h in
// the full relaxation. The resulting objective keeps all the original
// assignments, with changed costs and a constant offset.
struct Tree {
    const Model &M;
    Answer &ans;
    const Partition &P;
    const Ints &hchoice;
    Model weighted;
    double offset,rho,until;
    Ints status;
    int nodes=0,failed=0,probes=0,lastProbe=0;
    static constexpr double pad=1e-5;

    // Estimate the two costs of branching using the observed changes
    // in objective versus distance to the new bound.
    struct Estimate {
        double sum=0,wt=0;
        void update(double d,double dist){
            sum+=clamp(d,0.,.5)*dist;
            wt+=dist*dist;
        }
        double predict(double raw,double dist)const{
            return (sum*dist+.64*raw)/(wt+.64);
        }
    };
    vector<Estimate> up,down;
    Tree(const Model &M,Answer &ans,const Partition &part,const Ints &hchoice,
         double bound,double stop): M(M),ans(ans),P(part),hchoice(hchoice),
         until(stop),status(M.n),up(M.n),down(M.n) {
        rho=bound>0 && P.H.m>0 ? .90 : 0.;
        offset=rho*bound;
        weighted.m=M.m; weighted.n=M.n;
        weighted.demand=M.demand; weighted.cap=M.cap; weighted.cost=M.cost;
        weighted.jobs=M.jobs; weighted.workers=M.workers;weighted.edges=M.edges;
        for(int j=0;j<M.n;j++)if(P.belongs[j])weighted.cost[j]*=1-rho;
    }

    void tryRounding(bool hfixed,int trial) {
        Search s(M,ans);
        s.stop=min(until,now()+.45);
        s.price=P.price;
        s.rng.seed(321+trial);
        Ints st=status;
        if(hfixed)for(int j=0;j<M.n;j++)if(P.belongs[j])st[j]=hchoice[j];
        s.dive(move(st),0);
        probes++;
        lastProbe=nodes;
    }

    double dfs(int depth,bool priceH,int last=-1,double prev=0,double oldy=0){
        if(now()>=until)return -1e20;
        double add=priceH?offset:0;
        auto owner=make_unique<Interior>(priceH?weighted:M,status);
        Interior &ip=*owner;
        if(priceH){
            for(int e=0;e<(int)M.edges.size();e++){
                auto &a=M.edges[e];
                if(P.belongs[a.j] && !P.hard[a.i])ip.rate[e]=P.price*rho;
            }
        }
        nodes++;
        bool ok=ip.solve(3e-5,ans.target()+pad-add);
        Vec penalty(M.n,0);
        double b=ip.lower(&penalty)+add;
        if(last>=0){
            if(status[last]>0)up[last].update(b-prev,1-oldy);
            else down[last].update(b-prev,oldy);
        }
        if(b>ans.target()+pad)return b;
        if(!ok){failed++;return b;}
        auto &z=ip.z;
        double score=-1.,uncertainty=0;
        int pick=-1;
        for(int j:ip.freeW)if(!priceH || !P.belongs[j]){
            double y=z.y[j];
            if(y<1e-4 || y>1-1e-4)continue;
            double t=0,off=0;
            for(int e:M.workers[j]){
                int i=M.edges[e].i;
                t+=z.t[i];
                off+=z.b[e]*(z.t[i]-ip.L[e]);
            }
            // Closing loses the value of the edge reservations. Opening
            // can strand part of a worker if the job maxima total < cap.
            double on=max(0.,1-t/M.cap[j]);
            double l=down[j].predict(off+.012,y);
            double r=up[j].predict(on*.55+.012,1-y);
            uncertainty+=min(off,on);
            double s=l*r+.09*min(l,r);
            if(s>score){score=s;pick=j;}
        }
        if(!priceH || uncertainty<.05)ans.offer(z.x,1e-5);
        if(b>ans.target()+pad)return b;
        if(nodes>lastProbe+170 && uncertainty<1.45*(ans.target()-b)+.16){
            tryRounding(priceH,nodes);
            if(b>ans.target()+pad)return b;
        }
        if(pick<0){
            if(priceH){
                if(nodes>lastProbe+10)tryRounding(true,nodes);
                if(b>ans.target()+pad)return b;
                // At a nearly integral leaf restore the original objective
                // and allow branching on all remaining workers.
                owner.reset();
                return max(b,dfs(depth,false));
            }
            if(nodes>lastProbe+10)tryRounding(false,nodes);
            if(b<=ans.target()+pad){
                Ints st=status;
                for(int j:ip.freeW)st[j]=z.y[j]>.5?1:-1;
                Interior lastLP(M,st);
                lastLP.solve(1e-6);
                ans.offer(lastLP.z.x);
            }
            return b;
        }
        // A projected dual price also bounds the cost of fixing each
        // undecided activation to its disfavored value.
        Ints forced;
        double slack=ans.target()+pad-b;
        for(int j:ip.freeW)if(j!=pick && abs(penalty[j])>slack+1e-6){
            status[j]=penalty[j]>0?-1:1;
            forced.push_back(j);
        }
        double y=z.y[pick],obj=ip.obj+add;
        owner.reset();
        status[pick]=y>.65?1:-1;
        double u=dfs(depth+1,priceH,pick,obj,y);
        status[pick]*=-1;
        double v=dfs(depth+1,priceH,pick,obj,y);
        status[pick]=0;
        for(int j:forced)status[j]=0;
        // Fixings only exclude solutions above the cutoff used here.
        return max(b,min({u,v,b+slack+1e-6}));
    }
    double run(){
        double b=dfs(0,rho>0);
        fprintf(stderr,"%.3f  tree %d nodes, %d probes, %d incomplete, bound %.7f\n",
                elapsed(),nodes,probes,failed,b);
        return b;
    }
};
