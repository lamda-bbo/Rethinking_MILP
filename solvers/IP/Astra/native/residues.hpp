#pragma once
#include "core.hpp"

// An extra bound for one almost perfectly balanced resource. Most
// weights lie on a common decimal grid. Partition the exceptional
// weights modulo that grid and allow the rest to supply any integral
// number of grid steps. This gives an upper bound on the minimum load.
inline double minLoadCap(const Instance& in,const vector<int>& ids,int axis) {
    constexpr int64_t scale=1000000000000LL;
    int64_t total=0;
    vector<int64_t> w;
    for(int i:ids) {
        double x=in.w[i][axis]*scale;
        int64_t a=llround(x);
        if(abs(x-a)>.0003 || a<0) return INF;
        w.push_back(a);
        total+=a;
    }
    vector<int> exceptions;
    int grid=100000;
    for(;;grid/=10) {
        exceptions.clear();
        for(int64_t a:w) if(a%grid) exceptions.push_back(int(a%grid));
        if(exceptions.size()<=12) break;
    }
    int count=1<<exceptions.size();
    vector<int> residue(count),cost(count),memo(count*(in.m+1));
    for(int i=1;i<count;i++)
        residue[i]=(residue[i&(i-1)]+exceptions[countr_zero(unsigned(i))])%grid;
    int64_t lo=total/in.m-grid,hi=total/in.m+1;
    while(hi-lo>1) {
        int64_t goal=(lo+hi)/2;
        int slack=int(total-goal*in.m);
        for(int i=0;i<count;i++)
            cost[i]=(residue[i]+grid-int(goal%grid))%grid;
        fill(memo.begin(),memo.end(),-1);
        auto excess=[&](auto&& self,int set,int n)->int{
            if(n==1) return cost[set];
            int &value=memo[set+count*n];
            if(value>=0) return value;
            if(!set) return value=n*cost[0];
            int first=set&-set,other=set^first;
            value=slack+1;
            for(int subset=other;;subset=(subset-1)&other) {
                int extra=cost[first|subset];
                if(extra<value)
                    value=min(value,extra+self(self,other^subset,n-1));
                if(!subset || value==0)break;
            }
            return value;
        };
        if(excess(excess,count-1,in.m)<=slack) lo=goal;
        else hi=goal;
    }
    return double(lo)/scale;
}
