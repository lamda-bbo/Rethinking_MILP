#include "tree.h"

int main(int argc,char **argv) {
    if(argc<3)return 1;
    const char *limit=getenv("MEB_CASE_DEADLINE");
    deadline=limit?strtod(limit,nullptr):started+300;
    const double stop=deadline-1.25;
    Model M;
    M.read(argv[1]);
    Answer ans(M,argv[2]);

    // Obtain an early feasible allocation before any discrete search.
    Ints undecided(M.n,0);
    Interior root(M,undecided);
    bool ok=root.solve(1e-6);
    ans.offer(root.z.x,1e-6);
    ans.offer(root.z.x);
    if(ans.best>1e20){
        Interior full(M,Ints(M.n,1));
        full.solve(1e-5);
        ans.offer(full.z.x);
    }
    Vec prices=root.z.p;
    if(!ok || !all_of(prices.begin(),prices.end(),[](double p){return isfinite(p) && p>0;})){
        Vec cost;
        for(int j=0;j<M.n;j++)if(M.cap[j]>0)cost.push_back(M.cost[j]/M.cap[j]);
        sort(cost.begin(),cost.end());
        if(cost.empty())return 0;
        prices.assign(M.m,cost[cost.size()/3]);
    }
    fprintf(stderr,"%.3f  initial bound %.7f\n",elapsed(),root.lower());
    Partition pt(M,prices);
    HardSearch hs(pt);
    double bound=hs.run(min(stop,now()+min(13.,.10*(stop-now()))));
    if(hs.sol.empty())hs.sol=undecided;
    fprintf(stderr,"%.3f  group %d jobs, %d nodes, bound %.7f\n",elapsed(),pt.H.m,hs.nodes,bound);

    // These choices are a starting point for rounding. Branch and bound
    // still considers the full original set of workers.
    Search s(M,ans);
    s.run(hs.sol,pt.price,min(stop,now()+10.),36);
    if(s.core.empty() && now()<stop) {
        hs.sol=undecided;
        s.run(hs.sol,pt.price,min(stop,now()+5.),24);
    }
    if(now()<stop){
        // The two hardware threads search independently, sharing only
        // verified improvements. The local search gets an early window.
        double improve=min(stop,now()+155.);
        thread alternate([&](){
            s.local(improve,100);
            if(!ans.expired(improve))s.beam(improve);
            if(!ans.expired(improve)){
                s.run(hs.sol,pt.price,min(improve,now()+12.),90);
                s.local(improve);
            }
        });
        Tree tree(M,ans,pt,hs.sol,bound,stop);
        double lb=tree.run();
        if(lb>ans.target()+1e-6)ans.done=true;
        alternate.join();
        if(!ans.expired(stop) && lb<=ans.target()+1e-6){
            s.run(hs.sol,pt.price,min(stop,now()+15.));
            s.local(stop);
        }
    }

    if(!ans.on.empty() && now()<deadline-.6){
        // With the workers selected, a feasibility solve generally gives
        // a solution with a comfortable margin on all the failure rows.
        Ints st=ans.on;
        for(int &v:st)if(v==0)v=-1;
        Interior finalLP(M,st);
        finalLP.solve(1e-6);
        ans.offer(finalLP.z.x,0,true);
    }
    fprintf(stderr,"%.3f  final %.8g\n",elapsed(),ans.best.load());
}
