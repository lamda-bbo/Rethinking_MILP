#pragma once
#include "split.h"
#include "relax.h"
using Bits=__uint128_t;
static inline int sizeOf(Bits a) {return __builtin_popcountll(a)+__builtin_popcountll(a>>64);}
static inline int firstOf(Bits a) {return U64(a)?__builtin_ctzll(a):64+__builtin_ctzll(a>>64);}
static inline Bits bit(int i) {return Bits(1)<<i;}
static V absv(V a) {return {abs(a.x),abs(a.y),abs(a.z)};}

struct Pack {
    Bits mask;
    V dev;
};

struct Partition {
    Model &M;
    Distribution D;
    vector<int> items;
    vector<V> w;
    int s, n;
    Bits all;
    // avg is the average *signed* shortfall. slack is how much more
    // can be lost before the maximum-deficit term increases. Pack::dev
    // is the shortfall measured relative to avg, so it sums to zero.
    V slack, avg, mean;
    double lower;
    SplitTable table;
    double excess;
    Partition(Model &m, Distribution d, int groups):M(m), D(d), s(groups) {
        for(int i=0;i<M.n;i++) if(D.a[i]<0) {
            items.push_back(i);
            w.push_back(M.weight[i]);
        }
        n=items.size(); all=bit(n)-1;
        avg=D.average; slack=D.limit-avg; mean=M.target-avg;
        lower=D.bound;
        excess=M.best-lower;
    }

    void propose(Pack *p) {
        Assignment a=D.a;
        for(int j=0;j<s;j++)
            for(Bits b=p[j].mask;b;b&=b-1)
                a[items[firstOf(b)]]=M.m-s+j;
        M.evaluate(a);
        excess=M.best-lower;
    }
    V total(Bits mask) {
        V v;
        for(;mask;mask&=mask-1) v+=w[firstOf(mask)];
        return v;
    }
    static double volume(V v) { return v.x*v.y*v.z; }

    // Enumerate pairs of partial sums around a specified center. For the
    // terminal 2-bin problem fix one item to break complement symmetry.
    // For very large sets fix a few more items to limit table size.
    template <class F>
    void pairs(Bits mask, V center, V width, int m, F fn) {
        int ids[128],cnt=0;
        for(;mask;mask&=mask-1) ids[cnt++]=firstOf(mask);
        shuffle(ids,ids+cnt,M.rng);
        int l=m/2, r=m-l;
        assert(m<=cnt && m<=44);
        Grid grid(width);
        U64 weights[44];
        for(int i=0;i<m;i++)
            weights[i]=grid.encode(w[ids[i]]*(i<l?1.:-1.));
        U64 shift=(U64(M.rng())<<32) | M.rng();
        table.search(weights,l,r,shift,shift+grid.encode(center),[&](U64 sub){
            Bits b=0;
            V x;
            for(;sub;sub&=sub-1) {
                int i=ids[__builtin_ctzll(sub)];
                b|=bit(i); x+=w[i];
            }
            fn(b,x);
        });
    }

    static V above(V v) {
        return {max(1.e-10,v.x),max(1.e-10,v.y),max(1.e-10,v.z)};
    }
    // For a given split of the first bins, price the best possible
    // redistribution if the final pair differs from its mean by e.
    void split(Pack *p, double budget) {
        Bits rem=all;
        V base=slack, initial, sum;
        for(int j=0;j<s-2;j++) {
            rem^=p[j].mask; V v=p[j].dev;
            sum+=v; base=base.hi(v);
            initial+=(V{}-(avg+v)).hi();
        }
        V mid=sum*(-.5), target=mean-mid;
        V mx=base.hi(mid);
        V diff=avg+mid;
        double floor=M.penalty.dot(mx-slack)+
            M.cost.dot(initial+(V{}-diff).hi()*2-(V{}-avg).hi()*s);
        if (floor>=excess-1.e-12) return;
        V free1=mx-mid, free2=absv(diff);
        int count=sizeOf(rem);
        int m=min(count-1,44);
        if(m<2) return;
        V width;
        for(int k=0;k<3;k++) {
            double t=max(1.e-11,budget-floor);
            width[k]=max(2.e-10,min(free1[k]+t/M.penalty[k],
                free2[k]+t/(M.cost[k]+1.e-20)))*(budget<=.006?10.:1.9);
        }
        pairs(rem,target,width,m,[&](Bits b,V x){
            V e=absv(x-target);
            double z=floor+M.penalty.dot((e-free1).hi())+M.cost.dot((e-free2).hi());
            if (z>=excess-1.e-12) return;
            p[s-2]={b,mean-x};
            p[s-1]={rem^b,mid*2-p[s-2].dev};
            propose(p);
        });
    }

    // Fast initial partitions, also useful when the average shortfall
    // isn't binding in one or more of the resources.
    void warm(int m) {
        Pack p[16];
        Bits rem=all;
        V tol=above(slack);
        double t=0,lo=0,hi=1.;
        double wanted=ldexp(2.,-m);
        for(int k=0;k<40;k++) {
            t=.5*(lo+hi); V box;
            for(int j=0;j<3;j++) box[j]=min(tol[j]+t,abs(avg[j])+300*t);
            if(volume(box)>wanted) hi=t;
            else lo=t;
        }
        V width;
        for(int j=0;j<3;j++) width[j]=2*min(tol[j]+t,abs(avg[j])+300*t);
        V sum;
        for(int i=0;i<s-2;i++) {
            double best=1e30;
            V target=mean+sum/(s-i);
            int nm=min(m,sizeOf(rem));
            pairs(rem,target,width,nm,[&](Bits b,V x){
                V gap=absv(target-x);
                double h=0;
                for(int j=0;j<3;j++) h+=gap[j]/width[j];
                h+=.13*sizeOf(b);
                if (h<best) {
                    best=h;
                    p[i]={b,mean-x};
                }
            });
            if(best>1.e20) return;
            rem^=p[i].mask;
            sum+=p[i].dev;
            if (now()>M.end) return;
        }
        split(p, max(.00001,t*M.penalty.sum()*.80));
    }

    void warmStart() {
        for(int m=32;m<=42;m+=2) {
            for (int z=0;z<3;z++) {
                if (now()>=M.end || excess<1.e-11) break;
                warm(m);
            }
        }
    }
};
