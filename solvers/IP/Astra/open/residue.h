#pragma once
#include "pack.h"

// Most MPS entries are multiples of 1e-7. Track possible distributions
// of the exceptions modulo that unit, ignoring the integer parts. Given
// the residues, the greatest possible minimum load is found by rounding
// each bin down from the mean, then incrementing the lowest bins first.
struct Residues {
    static constexpr long long tick=100000;
    static constexpr double scale=1.e12;
    static constexpr double unit=tick/scale;
    vector<int> rem;
    long long total=0;
    Bits different=0;
    // Minimum deviation from a 2-way split of the remaining load
    // that the last digits of the coefficients allow.
    double half(Bits remaining, double midpoint) const {
        if (loss>unit*.1) return 0.;
        int r0=int(llround(2*midpoint*scale)%(2*tick));
        int residues[1024];
        int n=1;
        residues[0]=r0;
        for(Bits b=remaining&different;b;b&=b-1) {
            if(n==1024) return 0.;
            int x=2*rem[firstOf(b)];
            for(int i=0;i<n;i++) {
                int y=residues[i]-x;
                residues[i+n]=y<0?y+2*tick:y;
            }
            n*=2;
        }
        int best=tick;
        for(int i=0;i<n;i++)
            best=min(best,min(residues[i],2*(int)tick-residues[i]));
        return max(0.,best*(.5/scale)-loss*2);
    }
    double loss=0;
    using State=array<int,5>;

    double compute(const vector<V>& w, int k) {
        for(V v:w) {
            long long x=llround(v[k]*scale);
            loss+=abs(x/scale-v[k]);
            if(x%tick) different|=bit(rem.size());
            rem.push_back(x%tick);
            total+=x;
        }
        vector<State> states(1);
        for(int a:rem) if(a) {
            vector<State> next;
            next.reserve(states.size()*5);
            for(auto &st:states) {
                for(int i=0;i<5;i++) if(!i || st[i]!=st[i-1]) {
                    State t=st;
                    t[i]=(t[i]+a)%tick;
                    sort(t.begin(),t.end());
                    next.push_back(t);
                }
            }
            sort(next.begin(),next.end());
            next.erase(unique(next.begin(),next.end()),next.end());
            if(next.size()>30000) return 0.;
            states.swap(next);
        }
        long long limit=0;
        for(auto &st:states) {
            array<long long,5> v;
            long long left=total, avg=total/5;
            for(int i=0;i<5;i++) {
                v[i]=avg-((avg-st[i])%tick+tick)%tick;
                left-=v[i];
            }
            sort(v.begin(),v.end());
            limit=max(limit,v[left/tick]);
        }
        return max(0.,(total/5.-limit)/scale-loss*2);
    }
};
