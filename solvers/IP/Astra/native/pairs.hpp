#pragma once
#include "balance.hpp"
#include "buffer.hpp"

// A partial packing leaves two bins. Their mean is forced and their
// difference is the only remaining freedom.
struct Split {
    V center, fixed, free;
    double plus, lower;
    Mask rest;
    Split(const Balance &p,V sum,V mx,double extras,Mask rem):
        center(sum*(-.5)),fixed(mx.cmax(V()-center)),plus(extras),rest(rem) {
        free=fixed.cmax(p.slack)+center;
        lower=p.error(fixed,extras+2*p.extra(center));
    }
    double score(const Balance &p,V d) const {
        return p.error(fixed.cmax(d-center).cmax(V()-d-center),plus+p.extra(center+d)+p.extra(center-d));
    }
};

struct PairSolver {
    Balance& p;
    Buffer<uint32_t> table;
    mt19937_64 rng{741};
    PairSolver(Balance& p):p(p){}
    static Mask lookup(uint32_t code,const int* ids) {
        Mask b=0;
        while(code){
            b|=bitFor(ids[countr_zero(code)]);
            code&=code-1;
        }
        return b;
    }
    // Pack the three quantized coordinates into an additive key. The
    // low bits in each field absorb rounding error as we sum a subset.
    struct Grid {
        V scale;
        int y,z;
        uint64_t fields;
        explicit Grid(V cell) {
            scale=makeScale(cell)/512;
            int bits[3],sum=-43;
            for(int k=0;k<3;++k){
                bits[k]=max(3,int(ceil(-log2(cell[k]))));
                sum+=bits[k];
            }
            for(int k=0;k<2;k++) {
                int r=sum/(3-k);
                bits[k]=max(1,bits[k]-r);
                sum-=r;
            }
            y=clamp(bits[0]+7,8,48);
            z=clamp(y+bits[1]+7,y+8,56);
            fields=~(127ULL|(127ULL<<y)|(127ULL<<z));
        }
        uint64_t pack(V v) const {
            return uint64_t(llround(v[0]*scale[0]))+
                (uint64_t(llround(v[1]*scale[1]))<<y)+
                (uint64_t(llround(v[2]*scale[2]))<<z);
        }
        uint32_t key(uint64_t v) const {
            return uint32_t(((v&fields)*0x90defb0a7dea873dULL)>>32);
        }
    };
    template<class F>
    static void sums(int n,const uint64_t *w,uint64_t init,F op) {
        uint64_t step[24]{},prev=0;
        for(int i=0;i<n;i++){
            step[i]=w[i]-prev;
            prev+=w[i];
        }
        if(n>=3) {
            uint64_t first[8]{};
            for(int i=1;i<8;i++) first[i]=first[i-1]+step[countr_zero(unsigned(i))];
            for(uint32_t i=0;i<(1u<<n);i+=8){
                #pragma GCC unroll 8
                for(int j=0;j<8;j++) op(i+j,init+first[j]);
                init+=first[7]+step[countr_zero(i+8)];
            }
        } else {
            for(uint32_t i=0;i<(1u<<n);++i) {
                op(i,init);
                init+=step[countr_zero(i+1)];
            }
        }
    }
    void trySplit(const vector<Mask>& fixed,const Split& s,double aim,Mask* local=nullptr){
        int ids[128],n=0;
        for(Mask b=s.rest;b;b&=b-1) ids[n++]=firstBit(b);
        if(n<2) return;
        shuffle(ids,ids+n,rng);
        int a=min(22,(n-1)/2),b=min(23,n-1-a);
        int log=a+1;
        if(table.capacity<(1u<<log)) table.reset(1u<<log);
        uint32_t mask=(1u<<a)-1;
        double best=p.best;
        double room=max(0.,min(best,aim)-s.lower);
        V cell;
        for(int k=0;k<3;k++) {
            double e=min(s.free[k]+room,abs(s.center[k]-p.avg[k])+room*p.scale/p.in.p[k]);
            cell[k]=max(1e-9,e)*10;
        }
        double volume=cell[0]*cell[1]*cell[2];
        double cap=ldexp(45.,-a-b);
        if(volume>cap) cell=cell*cbrt(cap/volume);
        if(local) cell=V(1.85*exp2(-(a+b)/3.));
        Grid grid(cell);
        Mask preset=0;
        for(int i=a+b+1;i<n;i+=2) preset|=bitFor(ids[i]);
        V start=p.sum(s.rest)*(-.5)+p.sum(preset);
        uint64_t offset=rng();
        uint64_t l[24]{},r[24]{};
        for(int i=0;i<a;i++) l[i]=grid.pack(p.in.w[ids[i]]);
        for(int i=0;i<b;i++) r[i]=0-grid.pack(p.in.w[ids[a+i]]);
        auto* t=table.ptr;
        sums(a,l,offset+grid.pack(start),[&](uint32_t i,uint64_t sum){
            uint32_t h=grid.key(sum);
            t[h>>(32-log)]=(h<<a)|i;
        });
        Mask taken=0;
        double energy=INF;
        if(local){
            V d=p.sum(*local)-p.sum(s.rest)*.5;
            energy=d.dot(d);
        }
        auto check=[&](uint32_t i,uint32_t val) __attribute__((noinline)) {
            Mask m=lookup(val&mask,ids)|lookup(i,ids+a);
            V delta=p.sum(m)+start;
            if(local && delta.dot(delta)<energy){
                *local=m|preset;
                energy=delta.dot(delta);
            }
            double v=s.score(p,delta);
            if(v<best-1e-13){best=v;taken=m|preset;}
        };
        sums(b,r,offset,[&](uint32_t i,uint64_t sum){
            uint32_t h=grid.key(sum);
            uint32_t val=t[h>>(32-log)];
            if(((val^(h<<a))&~mask)==0) check(i,val);
        });
        if(best<p.best && taken){
            vector<Mask> bins(fixed);
            bins.push_back(taken);
            bins.push_back(s.rest^taken);
            p.offer(bins);
        }
    }
};
