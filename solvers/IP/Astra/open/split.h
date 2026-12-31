#pragma once
#include "model.h"

using U64=uint64_t;
using U32=uint32_t;

// Use three modular, fixed point coordinates. The low bits give guard
// digits when adding packed vectors. Hash matches are only proposals,
// recomputed with the full data before being used.
struct Grid {
    V scale;
    static constexpr U64 unit=(1ULL<<42)|(1ULL<<21)|1;
    static constexpr U64 mask=~(unit*63) & ((1ULL<<63)-1);
    static constexpr U64 mod=(1ULL<<21)-1;
    Grid(V width):scale{64./width.x,64./width.y,64./width.z} {}
    inline U64 encode(V v) const {
        U64 a=(int64_t)nearbyint(v.x*scale.x);
        U64 b=(int64_t)nearbyint(v.y*scale.y);
        U64 c=(int64_t)nearbyint(v.z*scale.z);
        return ((a&mod)<<42) | ((b&mod)<<21) | (c&mod);
    }
    static inline U64 hash(U64 v) {
        return (v & mask)*0xa0761d6478bd642fULL;
    }
};

struct SplitTable {
    // Lookup the first half in a flat hash table. Random shifts, widths
    // and shuffling change the rounding cells between searches.
    vector<U32> tab;
    U64 A[2048], B[2048];
    static void fill(U64 *a, const U64 *w, int m, U64 offset=0) {
        a[0]=offset;
        for (int i=0;i<m;i++) {
            U64 x=w[i];
            int n=1<<i;
            for(int j=0;j<n;j++) a[n+j]=a[j]+x;
        }
    }
    template<class Hit>
    inline void search(const U64 *weights, int l, int r, U64 offset1, U64 offset2, Hit hit) {
        int bits=min(21,l+1);
        int shift=64-bits;
        int len=1<<bits;
        if ((int)tab.size()<len) tab.resize(len);
        U32 *t=tab.data();
        U32 keep=(1u<<l)-1;
        int p=l/2;
        fill(A,weights,p);
        fill(B,weights+p,l-p,offset1);
        for(int i=0;i<(1<<(l-p));i++) {
            U64 b=B[i];
            for(int j=0;j<(1<<p);j++) {
                U64 hash=Grid::hash(b+A[j]);
                t[hash>>shift]=(U32(hash>>8)&~keep) | U32((i<<p)+j);
            }
        }
        p=r/2;
        fill(A,weights+l,p);
        fill(B,weights+l+p,r-p,offset2);
        for(int i=0;i<(1<<(r-p));i++) {
            U64 b=B[i];
            for(int j=0;j<(1<<p);j++) {
                U64 hash=Grid::hash(b+A[j]);
                U32 val=t[hash>>shift];
                if (((val^U32(hash>>8))&~keep)==0)
                    hit(U64((i<<p)+j)<<l | (val&keep));
            }
        }
    }
};
