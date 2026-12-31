#pragma once
#include "model.h"

// One bin per large item. Treat everything outside those bins as divisible.
// The unassigned small items can thus be split evenly among the other bins.
struct Distribution {
    Assignment a;
    V limit, average;
    double bound=1.e30;
};

struct Search {
    Model &M;
    int h, s;
    vector<int> big, small;
    vector<V> p;
    V r0;
    // For each search depth, prefixes of the remaining shortfalls
    // sorted independently for each resource (excluding the current bin).
    struct Depth {
        vector<V> sum;
        vector<double> charge;
        V positive;
    };
    vector<Depth> future;
    vector<double> itemCharge;
    Assignment a;
    Distribution best, alternative;
    // Track the nearest distinct alternative too. A small loss in
    // this relaxation may leave much more slack for integral packing.
    double cutoff() const { return min(best.bound+.002,alternative.bound); }
    static bool different(const Distribution& d,V r,V mx) {
        return (d.average-r).norm2()+(d.limit-mx).norm2()>1.e-16;
    }
    double until;
    long long nodes=0;
    bool stopped=false;

    Search(Model &m, vector<int> order, int count): M(m), h(count), s(M.m-h),
            big(order.begin(),order.begin()+h), small(order.begin()+h,order.end()),
            p(h), a(M.n,-1) {
        for(int j=0;j<h;j++) {
            p[j]=M.target-M.weight[big[j]];
            a[big[j]]=j;
        }
        r0=M.target*s;
        for(int i:small) r0-=M.weight[i];
        sort(small.begin(),small.end(),[&](int i,int j) {
            return M.penalty.dot(M.weight[i])>M.penalty.dot(M.weight[j]);
        });
        for(int i:small) itemCharge.push_back(M.penalty.dot(M.weight[i]));
        future.resize(h);
        for(int j=0;j<h;j++) {
            Depth &d=future[j];
            d.sum.resize(h-j);
            for(int l=j+1;l<h;l++) d.positive+=p[l].hi();
            for(int k=0;k<3;k++) {
                vector<double> needs;
                for(int l=j+1;l<h;l++) needs.push_back(p[l][k]);
                sort(needs.rbegin(),needs.rend());
                for(int l=1;l<h-j;l++) d.sum[l][k]=d.sum[l-1][k]+needs[l-1];
            }
            for(auto t:d.sum) d.charge.push_back(M.penalty.dot(t));
        }
    }

    void record(V mx, V q, V r) {
        V avg=r/s;
        mx=mx.hi(avg);
        double v=M.penalty.dot(mx)+M.cost.dot(q+r.hi());
        if (v<best.bound-1.e-12) {
            if (different(best,avg,mx)) alternative=best;
            best={a,mx,avg,v};
        } else if(v<cutoff()-1.e-12 && different(best,avg,mx)) {
            alternative={a,mx,avg,v};
        }
    }

    void initial(const Assignment& sol) {
        if(!sol.empty()) {
            vector<int> b(M.m,-1);
            for(int j=0;j<h;j++) {
                if(b[sol[big[j]]]!=-1) return;
                b[sol[big[j]]]=j;
            }
            V r=r0, total, mx;
            vector<V> q=p;
            for(int i:small) {
                int j=b[sol[i]];
                if(j<0) continue;
                a[i]=j;
                q[j]-=M.weight[i];
                r+=M.weight[i];
            }
            for(auto v:q) {total+=v.hi(); mx=mx.hi(v);}
            record(mx,total,r);
            for(int i:small) a[i]=-1;
        }
    }

    // q is the current shortfall in bin j. r is total shortfall in the s
    // remaining bins. mx and total account for closed bins 0..j-1.
    void visit(int j, int first, V q, V r, V mx, V total) {
        if ((++nodes & 65535)==0 && now()>until) stopped=true;
        if (stopped) return;
        V pos=q.hi();
        auto &d=future[j];
        // The s pooled bins and any l unfinished bins have a combined
        // shortage of at least r plus the latter's present shortages.
        // Include the current bin or leave it out, whichever is tighter.
        V lo=mx.hi(r/s).hi((r+q)/(s+1));
        double fixed=M.cost.dot(total+(r+pos+d.positive).hi());
        if (M.penalty.dot(lo)+fixed>=cutoff()-1.e-12) return;
        for(int l=1;l<h-j;l++) {
            V x=r+d.sum[l];
            lo=lo.hi(x/(s+l)).hi((x+q)/(s+l+1));
        }
        if (M.penalty.dot(lo)+fixed>=cutoff()-1.e-12) return;
        V nm=mx.hi(q);
        if(j+1==h) record(nm,total+pos,r);
        else if(M.penalty.dot(nm.hi(r/s))<cutoff())
            visit(j+1,0,p[j+1],r,nm,total+pos);
        if (pos.sum()<=0) return;
        // Adding a small item to this bin increases r by its weight.
        // Use the bounds excluding the current bin to skip a whole
        // prefix of items that are too large to beat the incumbent.
        double cap=1.e100;
        for (int l=0;l<h-j;l++)
            cap=min(cap,(s+l)*(cutoff()-fixed)-d.charge[l]);
        cap+=1.e-10-M.penalty.dot(r);
        first=lower_bound(itemCharge.begin()+first,itemCharge.end(),cap,greater<double>())-itemCharge.begin();
        for(int l=first;l<(int)small.size();l++) {
            int i=small[l];
            if (a[i]!=-1) continue;
            V w=M.weight[i];
            a[i]=j;
            visit(j,l+1,q-w,r+w,mx,total);
            a[i]=-1;
        }
    }
    Distribution run(double limit) {
        until=limit;
        initial(M.solution);
        visit(0,0,p[0],r0,V{},V{});
        return best;
    }

    // Any two large items sharing a bin imply a minimum total deficit
    // in the other m-1 bins. This checks the cost of breaking the
    // assumption of separate large items, independently of the search.
    double collisionBound() const {
        V all;
        for(auto v:M.weight) all+=v;
        double bound=1.e30;
        for(int i=0;i<h;i++) for(int j=0;j<i;j++) {
            V deficit=M.target*(M.m-1)-all+M.weight[big[i]]+M.weight[big[j]];
            bound=min(bound,(M.cost+M.penalty/(M.m-1)).dot(deficit.hi()));
        }
        return bound;
    }
};
