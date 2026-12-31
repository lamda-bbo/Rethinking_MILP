// Balanced multi-resource placement
//
// 1. Get a feasible incumbent from greedy placement and exchanges.
// 2. Enumerate assignments to bins containing a large item. Pool the
//    remaining bins to bound how well any completion can balance them.
// 3. For a promising distribution, find integral bins by matching sums
//    of subsets. A compatibility graph and a final binary partition
//    finish the placement. Every update is re-priced against the MPS.
#include "advanced.h"

struct Solver:Model {
    void localSearch() {
        Assignment a=solution;
        for(int it=0;it<100;it++) {
            double old=best;
            for(int i=0;i<n;i++) {
                if (now()>=end) return;
                for(int b=0;b<m;b++) {
                    int j=a[i];
                    a[i]=b;
                    evaluate(a);
                    a[i]=j;
                }
                for(int j=0;j<i;j++) if(a[i]!=a[j]) {
                    swap(a[i],a[j]);
                    evaluate(a);
                    swap(a[i],a[j]);
                }
            }
            if(best==old) break;
            a=solution;
        }
    }

    static int tight(const Distribution& d) {
        int t=0;
        for(int k=0;k<3;k++) t+=(d.limit[k]-d.average[k]<1.e-6);
        return t;
    }

    void run() {
        greedy();
        if(solution.empty()) return;
        localSearch();
        if (now()>=end || n>127 || m>16 || m<2) return;
        auto p=order();
        int h=0;
        while (h<m-1 && h<n && weight[p[h]].sum()>.5*target.sum()) h++;
        if (h<1 || m-h<2) return;
        Search search(*this,p,h);
        auto d=search.run(min(end,start+20.));
        if (d.a.empty()) return;
        if (!search.stopped) {
            double lb=min(d.bound,search.collisionBound());
            cerr<<setprecision(12)<<"Relaxation bound "<<lb<<'\n';
            if (best<=lb+1.e-10) return;
        }
        // If another near-best distribution requires fewer tightly
        // balanced coordinates, give it a short independent search.
        auto &other=search.alternative;
        if(!other.a.empty() && other.bound<d.bound+(tight(d)==3?.0016:.00015)
                && tight(other)<tight(d) && now()+20.<end) {
            double deadline=end;
            end=now()+12.;
            Engine(*this,other,m-h).solve();
            end=deadline;
        }
        Engine(*this,d,m-h).solve();
    }
};

int main(int argc,char **argv) {
    if(argc<3) return 1;
    Solver s;
    if(auto t=getenv("MEB_CASE_DEADLINE")) s.end=atof(t)-1.5;
    s.output=argv[2];
    try {
        s.read(argv[1]);
        s.run();
    } catch (const exception& e) {
        cerr<<e.what()<<'\n';
    }
    if (!s.solution.empty())
        cerr<<setprecision(12)<<"Objective "<<s.best<<" after "<<now()-s.start<<" s\n";
    return s.solution.empty();
}
