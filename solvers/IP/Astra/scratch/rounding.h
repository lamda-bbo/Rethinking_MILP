#pragma once
// Most coefficients in a single column of resource data lie on a
// common decimal grid. Enumerate the distributions of the small set of
// exceptions, allowing all the other items to be divided in grid units.
struct Rounding {
    struct Slot { Bits fixed; double goal; };
    using Pattern=array<Slot,5>;
    int dim;
    Bits special=0;
    vector<Pattern> patterns;
    double grid,lower;
    explicit Rounding(int d,Bits bulk):dim(d) {
        constexpr double unit=1e12;
        using L=long long;
        L total=0,weight[128]={};
        for(int i:members(bulk)) {
            total+=weight[i]=llround(a.x[i][d]*unit);
        }
        L step=1000000;
        for(;;step/=10) {
            special=0;
            for(int i:members(bulk)) if(weight[i]%step) special|=bit(i);
            if(nbits(special)<=12) break;
        }
        grid=step/unit;
        L base=(total/5/step)*step;
        vector<int> items=members(special);
        array<Bits,5> group{};
        array<L,5> part{};
        L bestMin=-1;
        int ties=0;
        auto visit=[&](auto&& visit,int i,int count)->void {
            if(i<(int)items.size()) {
                int x=items[i];
                for(int b=0;b<=min(count,4);b++) {
                    part[b]+=weight[x];
                    group[b]|=bit(x);
                    visit(visit,i+1,max(b+1,count));
                    group[b]^=bit(x);
                    part[b]-=weight[x];
                }
                return;
            }
            L targets[5],rem=total;
            for(int i=0;i<5;i++) rem-=targets[i]=base+part[i]%step;
            while(rem>0) { *min_element(targets,targets+5)+=step; rem-=step; }
            while(rem<0) { *max_element(targets,targets+5)-=step; rem+=step; }
            L lo=*min_element(targets,targets+5);
            if(lo<bestMin) return;
            if(lo>bestMin) {
                patterns.clear();
                ties=0;
                bestMin=lo;
            }
            ++ties;
            unsigned k=ties<=1024?ties-1:rng()%ties;
            if(k>=1024) return;
            if(k>=patterns.size()) patterns.emplace_back();
            for(int i=0;i<5;i++) patterns[k][i]={group[i],targets[i]/unit};
        };
        visit(visit,0,0);
        lower=a.target[d]-bestMin/unit;
    }
};
