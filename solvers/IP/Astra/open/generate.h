#pragma once
#include "pack.h"
#include <unordered_set>

struct MaskHash {
    size_t operator()(Bits b) const {
        U64 x=(U64)b*0xa0761d6478bd642fULL+(U64)(b>>64)*0xe7037ed1a0b428dbULL;
        return x^(x>>31);
    }
};

// Meet in the middle. To avoid storing billions of half-bin subsets,
// enumerate the subsets of four quarters and join them in narrow slabs.
// The two slabs being matched have complementary projected loads.
struct Generator {
    static constexpr int K=6;
    struct Entry {
        double proj;
        U64 code;
        U32 mask;
    };
    struct Key {
        U64 code;
        U32 mask;
        int proj;
    };
    struct List {
        vector<Entry> entries;
        vector<Key> keys;
        vector<int> prefix;
        void index(double scale) {
            if (entries.empty()) return;
            keys.reserve(entries.size());
            for(const auto &a:entries)
                keys.push_back({a.code,a.mask,int(a.proj*scale+.5)});
            if(keys.back().proj>2200000) throw runtime_error("projection too wide");
            int j=0;
            prefix.resize(keys.back().proj+1);
            for(int i=0;i<(int)prefix.size();i++) {
                while(keys[j].proj<i) j++;
                prefix[i]=j;
            }
        }
        int first(int x) const {
            if ((unsigned)x<prefix.size()) return prefix[x];
            return x<0?0:keys.size();
        }
        int first(double x) const {
            return lower_bound(entries.begin(),entries.end(),x,[](const Entry& e,double p){return e.proj<p;})-entries.begin();
        }
    };
    struct Quarter {
        List list[K+1];
        void enumerate(const vector<V>& w, const vector<int>& ids, Grid grid,
                       V axis, double sign, int n, int offset, int k=0, int j=0, U32 mask=0, V sum={}) {
            if(k>=2) list[k].entries.push_back({axis.dot(sum),grid.encode(sum*sign),mask});
            if(k==K) return;
            for(int i=j;i<n;i++) enumerate(w,ids,grid,axis,sign,n,offset,k+1,i+1,mask|(1u<<i),sum+w[ids[offset+i]]);
        }
    };
    struct Pair {
        const List *a,*b;
        bool reverse;
    };
    struct Side {
        Quarter q[2];
        vector<Pair> parts;
        int n;
        void init(const vector<V>& w,const vector<int>& ids, Grid grid, V axis, int m, int offset, double sign, int maxk) {
            n=m;
            for(int k=0;k<2;k++) {
                q[k].enumerate(w,ids,grid,axis,sign,k?m-m/2:m/2,offset+k*(m/2));
                for(int d=2;d<=K;d++) {
                    auto &v=q[k].list[d].entries;
                    sort(v.begin(),v.end(),[](const Entry& a,const Entry& b){return a.proj<b.proj;});
                }
            }
            for(int u=2;u<=K;u++) for(int v=2;v<=K;v++) if(u+v<=maxk && u+v>=7) {
                bool rev=u>v;
                parts.push_back({&q[rev].list[rev?v:u],&q[!rev].list[rev?u:v],rev});
            }
        }
        void index(double scale) {
            for(auto &a:q) for(auto &l:a.list) l.index(scale);
        }
        double density(double t) const {
            // Sample the number of pairs near t to set a slab width.
            double count=0;
            for(auto [a,b,rev]:parts) {
                for(int i=0;i<(int)a->entries.size();i+=16) {
                    double x=t-a->entries[i].proj;
                    count+=b->first(x+.002)-b->first(x-.002);
                }
            }
            return count*16/.004;
        }

        template<class F>
        void range(int low,int width,F action) const {
            for(auto [a,b,rev]:parts) {
                for(auto &x:a->keys) {
                    int j=b->first(low-x.proj), l=b->first(low-x.proj+width);
                    if(l>j) action(x,b->keys.data()+j,U32(l-j),rev);
                }
            }
        }
        U64 combine(U32 a,U32 b,bool rev) const {
            if (rev) swap(a,b);
            return a|(U64(b)<<(n/2));
        }
    };

    struct Run {
        const Key *keys;
        U32 first, mask;
    };
    vector<Run> runs;
    Partition &P;
    V width,center,axis;
    double proj,target,step;
    vector<int> ids;
    Side sides[2];
    // 32-bit table slots hold a 20-bit index plus a fingerprint.
    static constexpr int cap=20, bits=20;
    int start0,start1,span;
    bool rev;
    Generator(Partition &p,V a,V c,int k):P(p),width(a),center(c),step(0) {
        ids.resize(P.n);
        iota(ids.begin(),ids.end(),0);
        Grid grid(width);
        mt19937 &rng=P.M.rng;
        double best=1.e100;
        vector<int> tmp=ids;
        for(int t=0;t<32;t++) {
            shuffle(tmp.begin(),tmp.end(),rng);
            V cur;
            for(int i=0;i<P.n/2;i++) cur+=P.w[tmp[i]];
            double score=(cur-P.mean*(double(P.s)*(P.n/2)/P.n)).norm2();
            if (score<best) {
                ids=tmp;best=score;
            }
        }
        for(int j=0;j<3;j++) if(width[j]<5.e-5) axis[j]=1.;
        if(axis.sum()==0) axis={1.,1.,1.};
        axis=axis/sqrt(axis.norm2());
        sides[0].init(P.w,ids,grid,axis,P.n/2,0,1.,k);
        sides[1].init(P.w,ids,grid,axis,P.n-P.n/2,P.n/2,-1.,k);
        target=axis.dot(center);
        proj=target*((P.n/2)/double(P.n));
    }
    void initialize() {
        double d0=sides[0].density(proj),d1=sides[1].density(target-proj);
        rev=d0>d1;
        step=clamp(.73*(1u<<bits)/max(1.,max(d0,d1)),.000015,.01);
        span=15;
        double scale=span/step;
        start0=int(proj*scale+.5)-span/2;
        start1=int(target*scale+.5)-start0-span+1;
        for(auto &side:sides) side.index(scale);
    }

    // Direct addressing with a short fingerprint. Reconstruct each hit
    // and test the full vector since multiple sums can share a cell.
    template <class F>
    void batch(int offset,F fn) {
        if(step==0) initialize();
        int lo[2]={start0+offset*span,start1-offset*span};
        Side &u=sides[rev], &v=sides[!rev];
        int shift=64-cap;
        U32 mask=(1u<<bits)-1;
        if (P.table.tab.size()<(1u<<cap)) P.table.tab.resize(1u<<cap);
        U32 *tab=P.table.tab.data();
        Grid grid(width);
        U64 bias[2]={U64(P.M.rng())<<32 | P.M.rng(),0};
        bias[1]=bias[0]+grid.encode(center);
        U32 count=0;
        runs.clear();
        u.range(lo[rev],span,[&](const Key& a,const Key* b,U32 n,bool swapped) {
            if (count+n>mask) return;
            runs.push_back({b,count,a.mask|(U32(swapped)<<31)});
            U64 x=a.code+bias[rev];
            for(U32 j=0;j<n;j++) {
                U64 h=Grid::hash(x+b[j].code);
                tab[h>>shift]=(U32(h>>8)&~mask) | (count+j);
            }
            count+=n;
        });
        U32 queries=0;
        v.range(lo[!rev],span,[&](const Key& a,const Key* b,U32 n,bool swapped) {
            if (queries>4000000) return;
            queries+=n;
            U64 x=a.code+bias[!rev];
            for(U32 j=0;j<n;j++) {
                U64 h=Grid::hash(x+b[j].code);
                U32 val=tab[h>>shift], id=val&mask;
                if (((val^U32(h>>8))&~mask)==0 && id<count) {
                    auto it=upper_bound(runs.begin(),runs.end(),id,[](U32 k, const Run& r){return k<r.first;});
                    --it;
                    U64 p=u.combine(it->mask&0x7FFFFFFFu,it->keys[id-it->first].mask,it->mask>>31);
                    U64 q=v.combine(a.mask,b[j].mask,swapped);
                    if (rev) swap(p,q);
                    Bits m=0;
                    for(;p;p&=p-1) m|=bit(ids[__builtin_ctzll(p)]);
                    for(;q;q&=q-1) m|=bit(ids[P.n/2+__builtin_ctzll(q)]);
                    V load=P.total(m);
                    if ((absv(load-center)-width).largest()<1.e-12)
                        fn(Pack{m,P.mean-load});
                }
            }
        });
    }
};
