#pragma once
#include "pool.hpp"
#include <thread>
#include <atomic>

namespace bulk {
using Entry = pair<uint64_t,uint64_t>;

// Each work unit fixes the largest elements of a subset and varies the
// others, covering the chosen cardinalities without repetition.
struct Work {
    uint64_t code;
    int n, k;
};
inline void blocks(vector<Work>& out,int n,int k,uint64_t code=0){
    if(k<=4 || binom(n,k)<200000){
        out.push_back({code,n,k});
        return;
    }
    for(int i=n;i>=k;--i) blocks(out,i-1,k-1,code|(1ULL<<(i-1)));
}
template<class Op>
double visit(const vector<Work>& work,const Quant* weights,Quant initial,Op op,double end){
    atomic<size_t> current{0};
    double total[2]={};
    auto worker=[&](int side) {
        Entry ring[32]{};
        uint64_t pos=0;
        auto emit=[&](uint64_t hash,uint64_t code) {
            op.prefetch(hash);
            Entry& e=ring[pos&31];
            if(pos>=32) op.accept(e.first,e.second,side);
            e={hash,code};
            pos++;
        };
        for(;;){
            size_t at=current.fetch_add(1,memory_order_relaxed);
            if(at>=work.size() || seconds()>end) break;
            auto [code,n,k]=work[at];
            auto q=initial;
            for(uint64_t x=code;x;x&=x-1) q=q+weights[countr_zero(x)];
            Pool::subsets(weights,n,k,q,code,emit);
            total[side]+=binom(n,k);
        }
        for(unsigned i=0;i<min<uint64_t>(pos,32);++i) op.accept(ring[i].first,ring[i].second,side);
    };
    thread other(worker,1);
    worker(0);
    other.join();
    return total[0]+total[1];
}

// A short fingerprint is enough for filtering. After the first pass
// only a small fraction of the complementary sums require a full join.
struct alignas(64) Page {
    uint16_t tag[32];
    void add(uint16_t h,int side) {
        uint16_t* data=tag+16*side;
        __m256i v=_mm256_load_si256((__m256i*)data);
        unsigned mask=_mm256_movemask_epi8(_mm256_cmpeq_epi16(v,_mm256_setzero_si256()));
        if(mask) data[countr_zero(mask)>>1]=h;
    }
    bool contains(uint16_t h) const {
        __m256i v=_mm256_set1_epi16(h);
        __m256i a=_mm256_cmpeq_epi16(v,_mm256_load_si256((__m256i*)tag));
        __m256i b=_mm256_cmpeq_epi16(v,_mm256_load_si256((__m256i*)(tag+16)));
        return _mm256_movemask_epi8(_mm256_or_si256(a,b));
    }
};
struct Collect {
    Page *pages;
    int shift;
    void prefetch(uint64_t h) const {__builtin_prefetch(pages+(h>>shift),1,1);}
    void accept(uint64_t h,uint64_t,int side) const {pages[h>>shift].add(h,side);}
};
struct Filter {
    Page* pages;
    int shift;
    vector<Entry>* hits;
    void prefetch(uint64_t h) const {__builtin_prefetch(pages+(h>>shift),0,1);}
    void accept(uint64_t h,uint64_t code,int side) const {
        if(pages[h>>shift].contains(h) && hits[side].size()<6500000)
            hits[side].emplace_back(h,code);
    }
};

struct Join {
    const Entry* hits;
    uint64_t* index;
    uint64_t mask;
    const vector<int>& ids;
    const Balance& p;
    Window window;
    vector<Bin>* bins;
    int left;
    void prefetch(uint64_t h) const {__builtin_prefetch(index+(h&mask),0,1);}
    void accept(uint64_t h,uint64_t code,int side) const {
        for(uint64_t i=h&mask;index[i];i=(i+1)&mask) {
            uint64_t val=index[i];
            if((val^h)>>32) continue;
            auto [hv,r]=hits[uint32_t(val)-1];
            if(h!=hv) continue;
            Mask m=0;
            for(uint64_t a=code&((1ULL<<left)-1);a;a&=a-1) m|=bitFor(ids[countr_zero(a)]);
            for(uint64_t a=r;a;a&=a-1) m|=bitFor(ids[left+countr_zero(a)]);
            V x=p.sum(m)-p.target;
            if(window.ok(x) && bins[side].size()<160000)
                bins[side].push_back({m,x,p.extra(x)});
        }
    }
};

inline void batch(Pool& pool,int L,int K,int low,int high,double probeCount,double end,double reserve) {
    const Balance& p=pool.p;
    int R=p.ids.size()-L;
    if(L>63 || R>64 || R<high || L<K || low<1) return;
    pool.table.reset();
    vector<int> ids=p.ids;
    shuffle(ids.begin(),ids.end(),pool.rng);
    uint64_t count=uint64_t(binom(L+1,K)+.5);
    unsigned lg=1;
    while((25ULL<<lg)<count && lg<25) ++lg;
    double available=0;
    for(int k=low;k<=high;k++) available+=binom(R,k);
    probeCount=min(probeCount,available);
    Window window(p,120./(double(count)*probeCount));
    V scale=makeScale(window.radius*3.5);
    cerr<<"Bulk "<<L<<" "<<K<<"+"<<low<<".."<<high<<" count "<<count<<" lg "<<lg<<" radius "<<window.radius<<" @ "<<seconds()<<"\n";
    Buffer<Page> table;
    table.reset(1ULL<<lg);
    Quant a[64]{},b[64]{};
    for(int i=0;i<L;i++) a[i]=Quant(p.in.w[ids[i]],scale);
    for(int i=0;i<R;i++) b[i]=Quant(V()-p.in.w[ids[L+i]],scale);
    Quant offset{int64_t(pool.rng()&65535),int64_t(pool.rng()&65535),int64_t(pool.rng()&65535)};
    vector<Work> lhs,rhs;
    blocks(lhs,L+1,K);
    for(int k=low;k<=high;k++) {
        size_t at=rhs.size();
        blocks(rhs,R,k);
        shuffle(rhs.begin()+at,rhs.end(),pool.rng);
    }
    vector<Work> selected;
    double amount=0;
    for(auto work:rhs){
        selected.push_back(work);
        amount+=binom(work.n,work.k);
        if(amount>=probeCount)break;
    }
    shuffle(selected.begin(),selected.end(),pool.rng);
    vector<Work>().swap(rhs);
    cerr<<"Planned "<<amount<<" groups "<<lhs.size()<<" "<<selected.size()<<" @ "<<seconds()<<"\n";
    visit(lhs,a,offset,Collect{table.ptr,64-int(lg)},end-reserve);
    cerr<<"Filled @ "<<seconds()<<"\n";
    vector<Entry> hits[2];
    double probes=visit(selected,b,offset+Quant(p.target,scale),Filter{table.ptr,64-int(lg),hits},end-reserve);
    cerr<<"Filtered "<<probes<<" hits "<<hits[0].size()<<"+"<<hits[1].size()<<" @ "<<seconds()<<"\n";
    table.reset();
    hits[0].insert(hits[0].end(),hits[1].begin(),hits[1].end());
    hits[1].clear();
    if(hits[0].empty()) return;
    uint64_t idxSize=bit_ceil(hits[0].size()*4);
    Buffer<uint64_t> index;
    index.reset(idxSize);
    uint64_t mask=idxSize-1;
    uint32_t rank=0;
    for(auto [h,c]:hits[0]) {
        uint64_t j=h&mask;
        while(index[j]) j=(j+1)&mask;
        index[j]=(h&0xffffffff00000000ULL)|(++rank);
    }
    vector<Bin> bins[2];
    cerr<<"Join @ "<<seconds()<<"\n";
    visit(lhs,a,offset,Join{hits[0].data(),index.ptr,mask,ids,p,window,bins,L},end);
    for(auto& result:bins) pool.bins.insert(pool.bins.end(),result.begin(),result.end());
    cerr<<"Bins "<<bins[0].size()+bins[1].size()<<" @ "<<seconds()<<"\n";
}
}
