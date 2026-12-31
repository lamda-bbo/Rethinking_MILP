#pragma once
#include "balance.hpp"
#include "buffer.hpp"
#include <immintrin.h>

struct Bin {
    Mask mask;
    V x;
    double plus;
};
struct Window {
    V radius;
    Window(const Balance& p,double density) {
        // Use the room inside the nonbinding deficit intervals, then
        // concentrate the sampling precision on the tight dimensions.
        V width;
        for(int k=0;k<3;k++) width[k]=min(p.slack[k],abs(p.avg[k]));
        // Preserve the spread from rounding to attainable decimal
        // totals even if just one dimension is binding.
        double lo=1e-16,hi=.1;
        auto shape=[&](double r) {
            V t;
            for(int k=0;k<3;k++) {
                constexpr double step=7e-8;
                if(width[k]<step)
                    t[k]=max(step,r);
                else
                    t[k]=r<step ? max(step,width[k]*r/step) : max(width[k],r);
            }
            return t;
        };
        for(int i=0;i<55;i++) {
            double r=(lo+hi)*.5;
            V h=shape(r);
            if(h[0]*h[1]*h[2]<density) lo=r;
            else hi=r;
        }
        radius=shape(hi);
    }
    bool ok(V x) const {
        for(int k=0;k<3;k++) if(abs(x[k])>radius[k]) return false;
        return true;
    }
};
inline double binom(int n,int k){
    double v=1;
    for(int i=0;i<k;i++) v=v*(n-i)/(i+1);
    return v;
}

struct Pool {
    struct alignas(64) Bucket {
        uint64_t vals[8];
    };
    static constexpr uint64_t mask=(1ULL<<48)-1;
    const Balance &p;
    vector<Bin> bins;
    mt19937_64 rng{81};
    Buffer<Bucket> table;
    Pool(const Balance& p):p(p){}
    template<class Emit>
    static inline void subsets(const Quant* w,int n,int k,Quant v,uint64_t bm,Emit &emit) {
        if(k>1){
            for(int i=n;i>=k;--i) subsets(w,i-1,k-1,v+w[i-1],bm|(1ULL<<(i-1)),emit);
        }else {
            for(int i=0;i<n;++i) emit((v+w[i]).hash(),bm|(1ULL<<i));
        }
    }
    void batch(int L,int k,int total,uint64_t probes,double end){
        int R=p.ids.size()-L;
        if(L>48 || R>64 || k>=L || total<=k || total-k>=R) return;
        vector<int> ids=p.ids;
        shuffle(ids.begin(),ids.end(),rng);
        uint64_t count=uint64_t(binom(L,k)+.5);
        unsigned lg=0;
        while((6ULL<<lg)<count && lg<25) ++lg;
        Window window(p,90./(double(count)*probes));
        V scale=makeScale(window.radius*3);
        cerr<<"Batch "<<L<<" "<<k<<"+"<<total-k<<" count "<<count<<" x "<<probes<<" lg "<<lg<<" radius "<<window.radius<<" @ "<<seconds()<<"\n";
        table.reset(1ULL<<lg);
        uint64_t over=0;
        Quant w[64];
        for(int i=0;i<L;i++) w[i]=Quant(p.in.w[ids[i]],scale);
        Quant offset{int64_t(rng()&65535),int64_t(rng()&65535),int64_t(rng()&65535)};
        struct Entry {uint64_t hash, code;};
        Entry entries[64]{};
        int at=0;
        auto add=[&](uint64_t h,uint64_t code){
            __builtin_prefetch(&table[h>>(64-lg)],0,1);
            entries[at++]={h,code};
        };
        auto fill=[&](uint64_t h,uint64_t code){
            auto &bucket=table[h>>(64-lg)];
            int i=0;
            while(i<8 && bucket.vals[i]) ++i;
            if(i<8) bucket.vals[i]=code|(h<<48);
            else ++over;
        };
        auto insert=[&](uint64_t h,uint64_t code){
            add(h,code);
            if(at==64) {
                for(auto e:entries) fill(e.hash,e.code);
                at=0;
            }
        };
        subsets(w,L,k,offset,0,insert);
        for(int i=0;i<at;i++) fill(entries[i].hash,entries[i].code);
        at=0;
        cerr<<"Filled "<<over<<" dropped @ "<<seconds()<<"\n";
        auto match=[&](uint64_t h,uint64_t code){
            auto& bucket=table[h>>(64-lg)];
            __m256i tag=_mm256_set1_epi64x(h<<48);
            auto eq=[&](__m256i v){
                return _mm256_movemask_epi8(_mm256_cmpeq_epi16(tag,v))&0x80808080u;
            };
            uint32_t idx=eq(_mm256_load_si256((__m256i*)bucket.vals));
            uint32_t idx2=eq(_mm256_load_si256((__m256i*)(bucket.vals+4)));
            if((idx|idx2)==0)return;
            for(auto val:bucket.vals) if(((val^(h<<48))&~mask)==0 && val) {
                Mask m=0;
                for(uint64_t a=val&mask;a;a&=a-1) m|=bitFor(ids[countr_zero(a)]);
                for(uint64_t a=code;a;a&=a-1) m|=bitFor(ids[L+countr_zero(a)]);
                V x=p.sum(m)-p.target;
                if(window.ok(x) && bins.size()<500000)
                    bins.push_back({m,x,p.extra(x)});
            }
        };
        auto query=[&](uint64_t h,uint64_t code){
            add(h,code);
            if(at==64) {
                for(auto e:entries) match(e.hash,e.code);
                at=0;
            }
        };
        auto probe=Quant(p.target,scale)+offset;
        int size=2;
        if(probes>10000000)size=3;
        if(probes>250000000)size=4;
        size=min(size,total-k);
        uint64_t done=0;
        while(done<probes && seconds()<end){
            shuffle(ids.begin()+L,ids.end(),rng);
            int n=R-(total-k-size);
            uint64_t bm=0;
            auto q=probe;
            for(int i=0;i<R;i++){
                w[i]=Quant(V()-p.in.w[ids[L+i]],scale);
                if(i>=n){
                    bm|=1ULL<<i;
                    q=q+w[i];
                }
            }
            subsets(w,n,size,q,bm,query);
            for(int i=0;i<at;i++) match(entries[i].hash,entries[i].code);
            at=0;
            done+=uint64_t(binom(n,size)+.5);
        }
        cerr<<"Searched "<<done<<" found "<<bins.size()<<" @ "<<seconds()<<"\n";
        sort(bins.begin(),bins.end(),[](const Bin&a,const Bin&b){return a.mask<b.mask;});
        bins.erase(unique(bins.begin(),bins.end(),[](const Bin&a,const Bin&b){return a.mask==b.mask;}),bins.end());
        cerr<<"Unique "<<bins.size()<<"\n";
    }
};
