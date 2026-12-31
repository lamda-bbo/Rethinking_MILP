#pragma once
#include "interior.h"

// The chosen group H may only give its unused capacity to the other
// group. Credit that capacity at a uniform price, ignoring which of
// the remaining workloads it can be sent to. This gives a lower bound.
struct Partition {
    const Model &M;
    Model H;
    Ints hard,belongs;
    Vec credit;
    double price;
    Partition(const Model &M,const Vec &p):M(M),hard(M.m),belongs(M.n),credit(M.n) {
        Vec order=p;
        sort(order.begin(),order.end());
        price=order[M.m*2/5];
        H.n=M.n;
        H.cost=M.cost;
        H.cap=M.cap;
        H.workers.resize(M.n);

        // Identify the scarce group from the relaxation on this instance.
        // Any subset is valid for the bound. A price close to that of
        // the lower-priced group estimates the value of spare capacity.
        Ints local(M.m,-1);
        for(int i=0;i<M.m;i++){
            hard[i]=p[i]>price*1.18;
            if(!hard[i])continue;
            local[i]=H.m++;
            H.demand.push_back(M.demand[i]);
            H.jobs.emplace_back();
        }
        for(int j=0;j<M.n;j++){
            bool shared=false;
            for(int e:M.workers[j]){
                int i=M.edges[e].i;
                if(!hard[i]){shared=true;continue;}
                belongs[j]=1;
                int k=local[i];
                H.jobs[k].push_back(H.edges.size());
                H.workers[j].push_back(H.edges.size());
                H.edges.push_back({k,j,e});
            }
            if(belongs[j] && shared)credit[j]=price;
        }
    }
    Ints preset() const {
        // With the credit, some workers have nonpositive net cost
        // even if none of their capacity is used by this group.
        Ints st(M.n);
        for(int j=0;j<M.n;j++)
            if(credit[j]*M.cap[j]>=M.cost[j])st[j]=1;
        return st;
    }
};

struct HardSearch {
    const Partition &P;
    double stop=0,best=1e30;
    Ints status,sol;
    int nodes=0;
    vector<Ints> up,down;
    HardSearch(const Partition &P):P(P),status(P.preset()),up(P.M.n),down(P.M.n) {
        // Exchange a worker for another with a superset of assignments,
        // at least as much capacity and a credit for any extra capacity.
        const auto &M=P.H;
        vector<unsigned long long> N(M.n);
        for(const auto &e:M.edges) N[e.j]|=1ULL<<(e.i%64);
        if(M.m<=64) for(int j=0;j<M.n;j++) if(P.belongs[j] && !status[j])
            for(int k=0;k<M.n;k++) if(P.belongs[k] && !status[k] && j!=k){
                if(M.cap[k]<M.cap[j] || (M.cap[k]==M.cap[j] && k<j))continue;
                if((N[k]&N[j])==N[j] && M.cost[k]<=M.cost[j] && P.credit[k]>=P.credit[j]){
                    up[j].push_back(k); down[k].push_back(j);
                }
            }
    }
    struct Cut {
        double lb=0;
        Vec penalty;
    };
    vector<Cut> cuts;
    Ints vars;
    int fallback=0;

    // A dual price vector gives an affine lower bound on the cost of
    // any binary selection. Store its minimum and the loss attached to
    // each change away from that minimum. Reuse across the entire tree.
    void addCut(const Interior &ip) {
        auto &H=P.H;
        Cut C;
        C.penalty.resize(H.n);
        Vec p(H.m),s(H.m,1);
        for(int i=0;i<H.m;i++){
            p[i]=clamp(ip.z.p[i],0.,1e6);
            C.lb+=p[i]*H.demand[i];
            double b=0;
            for(int e:H.jobs[i])b+=max(0.,ip.z.b[e]);
            if(b>p[i])s[i]=p[i]/b;
        }
        for(int j:vars){
            double q=0,l=0;
            for(int e:H.workers[j]){
                int i=H.edges[e].i;
                double b=max(0.,ip.z.b[e])*s[i];
                q=max(q,p[i]-b-P.credit[j]);
                l+=b*H.demand[i]/max(1,(int)H.jobs[i].size()-2);
            }
            double v=H.cost[j]-(P.credit[j]+q)*H.cap[j];
            C.lb+=min(v,l);
            C.penalty[j]=v-l;
        }
        if(!isfinite(C.lb))return;
        if(cuts.size()<120)cuts.push_back(move(C));
        else cuts[20+(fallback++%100)]=move(C);
    }
    bool force(int j,int dir) {
        if(status[j])return status[j]==dir;
        status[j]=dir;
        for(int k:dir>0?up[j]:down[j]){
            if(status[k]==-dir)return false;
            status[k]=dir;
        }
        return true;
    }
    bool prune() {
        bool changed=true;
        while(changed){
            changed=false;
            for(const auto &cut:cuts){
                double lb=cut.lb;
                for(int j:vars) lb+=max(0.,status[j]*cut.penalty[j]);
                if(lb>best-2e-6)return true;
                for(int j:vars)if(!status[j] && lb+abs(cut.penalty[j])>best-2e-6){
                    if(!force(j,cut.penalty[j]>0?-1:1))return true;
                    changed=true;
                }
            }
        }
        return false;
    }
    // Re-solve with integral selections to verify a new upper bound
    // for pruning. Ask for a small strictly feasible margin.
    void candidate(const Interior &ip){
        Ints x=status;
        for(int j:ip.freeW)x[j]=ip.z.y[j]>1e-5?1:-1;
        Model check=P.H;
        for(double &d:check.demand)d+=5e-8;
        Interior fixed(check,x,P.credit);
        if(!fixed.solve(1e-6))return;
        for(int i=0;i<check.m;i++){
            double s=0,t=0;
            for(int e:check.jobs[i]){
                s+=fixed.z.x[e];
                t=max(t,fixed.z.x[e]);
            }
            if(s-t<P.H.demand[i])return;
        }
        for(int j:fixed.open){
            double s=0;
            for(int e:check.workers[j])s+=fixed.z.x[e];
            if(s>check.cap[j]+1e-9)return;
        }
        if(fixed.obj+1e-6<best){
            best=fixed.obj+1e-6;
            sol=move(x);
        }
    }
    double dfs(int depth=0) {
        if(depth && prune())return best-2e-6;

        Interior ip(P.H,status,P.credit);nodes++;
        bool ok=ip.solve(1e-6,best+1e-6);
        double lb=ip.lower();
        addCut(ip);
        if(!ok)return lb;
        if(lb>best-1e-6 || now()>stop)return lb;
        double sc=-1;
        int pick=-1;
        double ub=ip.obj;
        for(int j:ip.freeW){
            double y=ip.z.y[j];
            if(y>1e-5) ub+=(1-y)*ip.w[j];
            if(y>1e-5 && y<1-1e-5){
                double score=y*(1-y);
                int nup=0,ndown=0;
                for(int k:up[j])nup+=status[k]==0;
                for(int k:down[j])ndown+=status[k]==0;
                score=(score+.02)*(10+min(nup,ndown));
                if(score>sc){pick=j;sc=score;}
            }
        }
        if(ub<best-1e-6)candidate(ip);
        if(pick<0 || lb>best-1e-6)return lb;
        auto visit=[&](int dir){
            if(now()>=stop) return lb;
            Ints old=status;
            double v=force(pick,dir)?dfs(depth+1):best;
            status.swap(old);
            return v;
        };
        int dir=ip.z.y[pick]>.3?1:-1;
        double a=visit(dir), b=visit(-dir);
        status[pick]=0;
        return max(lb,min(a,b));
    }
    double run(double until){
        stop=until;
        for(int j=0;j<P.H.n;j++)if(P.belongs[j])vars.push_back(j);
        if(P.H.m==0){sol=status;return best=0;}
        double lb=dfs();
        return min(best,lb)-1e-5;
    }
};
