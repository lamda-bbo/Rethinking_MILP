#pragma once
using U = uint64_t;
using I = uint32_t;

// Encode three coordinates in one additive key. Comparing keys after
// dropping fractional bits is a fast approximate range search. Full
// precision loads are computed again on any hash match.
struct Grid {
    static constexpr int F=5;
    U mask;
    int sy,sz;
    int x,y,z;
    V m;
    Grid(V width,bool smallTable) {
        z=0;
        for(int i=1;i<3;i++) if(width[i]<width[z]) z=i;
        x=(z+1)%3; y=(z+2)%3;
        if(width[x]<width[y]) swap(x,y);
        // Preserve a useful spread of high bits for blocking. With one
        // loose dimension use more bits for the tight ones to avoid
        // collisions from wrapping around.
        sy=21; sz=43;
        if(smallTable) {sy=23;sz=48;}
        else if(width[z]<5.e-7 && width[x]>.0005) {sy=15;sz=39;}
        else if(width[z]<1.e-6 && width[x]>.0001) {sy=17;sz=41;}
        mask=~(((1ull<<F)-1)*((1ull<<sz)+(1ull<<sy)+1));
        for(int i=0;i<3;i++) m[i]=(1<<F)/width[i];
    }
    U key(V v) const {
        return U(llround(m[x]*v[x])) + (U(llround(m[y]*v[y]))<<sy)
                + (U(llround(m[z]*v[z]))<<sz);
    }
};

struct Range {
    int n,lo,hi;
    int size() const {
        long long z=1,sum=lo==0;
        for(int i=1;i<=hi;i++) {
            z=z*(n-i+1)/i;
            if(i>=lo) sum+=z;
            if(sum>100000000) break;
        }
        return sum;
    }
};

struct Half {
    Range small,big;
    int count() const {return small.n+big.n;}
    U size() const {return U(small.size())*big.size();}
};

struct Matched {
    Bits mask;
    V dev;
};

struct Sub {
    U key;
    U ids;
};

static vector<Sub> enumerateSub(const int* items,const Grid& grid,int sign,Range r,U offset) {
    vector<Sub> v;
    v.reserve(r.size());
    U keys[128];
    for(int i=0;i<r.n;i++) keys[i]=sign*grid.key(a.x[items[i]]);
    auto rec=[&](auto rec,int n,int k,U key,U ids)->void {
        if(k>=r.lo) v.push_back({key,ids});
        if(k<r.hi) for(int j=n;j<r.n-max(0,r.lo-k-1);j++) {
            rec(rec,j+1,k+1,key+keys[j],ids|(1ull<<j));
        }
    };
    rec(rec,0,0,offset,0);
    return v;
}

// Each side of the meet-in-the-middle search is itself a sum of two
// shorter lists. Generate the Cartesian product in blocks by high
// bits of the sum, so the table stays in cache.
struct Side {
    vector<U> seq;
    vector<U> all;
    const int* elements;
    int small;
    I base=0;
    vector<I> cumu;
    struct Stream { U key; I start,id; };
    vector<Stream> streams;
    int len,sh;
    U mask;
    Side(const int* items,const Grid& grid,int sign,Half h,U offset,int bits,I start=0) {
        base=start;
        mask=grid.mask;
        small=h.small.n;
        elements=items;
        auto u=enumerateSub(items,grid,sign,h.small,offset);
        auto v=enumerateSub(items+h.small.n,grid,sign,h.big,0);
        len=v.size();
        sh=min(21,bits+5);
        int buckets=1<<sh;
        cumu.resize(1+buckets);
        for(auto& s:v) cumu[s.key>>(64-sh)]++;
        I total=0;
        for(I& x:cumu) {
            total+=x;
            x=total;
        }
        seq.resize(len);
        all.resize(len+u.size());
        for(auto& s:v) {
            int id=--cumu[s.key>>(64-sh)];
            seq[id]=s.key;
            all[id]=s.ids;
        }
        for(I i=0;i<u.size();i++) {
            all[len+i]=u[i].ids;
            streams.push_back({u[i].key, I((0-u[i].key)>>(64-sh)),start+i*len});
        }
        if(bits>=8) sort(streams.begin(),streams.end(),[](auto a,auto b){return a.start<b.start;});
    }
    Bits decode(I code) const {
        I idx=code-base;
        U choice=all[len+idx/len]|(all[idx%len]<<small);
        Bits ids=0;
        for(;choice;choice&=choice-1) ids|=bit(elements[__builtin_ctzll(choice)]);
        return ids;
    }
    template<bool build,int H,typename Fn>
    inline void process(int b,int bits,U* __restrict table,Fn& hit) const {
        const U * __restrict ks=seq.data();
        I w=1u<<(sh-bits), m=(1u<<sh)-1;
        // One slot per bucket. Replacing an older entry can miss a
        // match, so repeat with new item splits and grid translations.
        auto run=[&](I lo,I hi,Stream s) __attribute__((always_inline)) {
            for(I j=lo;j<hi;j++) {
                U key=((s.key+ks[j])&mask)*0xd6e8feb86659fd93ULL;
                I bucket=key>>(64-H);
                I sig=key>>(32-H);
                if constexpr(build) table[bucket]=(U(sig)<<32)|(s.id+j);
                else {
                    U found=table[bucket];
                    if(__builtin_expect(I(found>>32)==sig,0)) hit(I(found),s.id+j);
                }
            }
        };
        for(Stream s:streams) {
            I k=(s.start+b*w)&m;
            I lo=cumu[k],hi=cumu[(k+w)&m];
            if(hi<lo) {
                run(lo,len,s);
                lo=0;
            }
            run(lo,hi,s);
        }
    }
};
static V load(Bits bits) {
    V v;
    for(;bits;bits&=bits-1) v=v+a.x[first(bits)];
    return v;
}

template<int H=16>
vector<Matched> match(const vector<int>& items,Half l,Half r,V target,V width,int limit=5000) {
    Grid grid(width,true);
    int bits=1;
    while((l.size()>>bits)>(1<<H)*.49) bits++;
    U off=rng();
    Side left(items.data(),grid,1,l,off,bits);
    Side right(items.data()+l.count(),grid,-1,r,off+grid.key(target),bits);
    vector<Matched> res;
    vector<U> table(1<<H,0);
    auto hit=[&](I lc,I rc) __attribute__((noinline)) {
        Bits ids=left.decode(lc)|right.decode(rc);
        V d=load(ids)-target;
        for(int i=0;i<3;i++) if(abs(d[i])>width[i]*1.25) return;
        res.push_back({ids,d});
    };
    for(int b=0;b<(1<<bits);b++) {
        left.process<true,H>(b,bits,table.data(),hit);
        right.process<false,H>(b,bits,table.data(),hit);
        if(res.size()>=(size_t)limit || ((b&15)==15 && done())) break;
    }
    return res;
}

// List a range of subset sizes by the number chosen in the first part.
struct Grouped {
    vector<Half> parts;
    U size=0;
    explicit Grouped(int k) {
        k=min(k,50);
        int r=min(32,k-13);
        for(int i=2;i<=4;i++) {
            Half h{{k-r,i,i},{r,8-i,9-i}};
            size+=h.size();
            parts.push_back(h);
        }
    }
    Grouped(Half h):parts{h},size(h.size()) {}
    int count() const {return parts.front().count();}
};
struct Joint {
    vector<Side> subs;
    Joint(const int* items,const Grid& grid,int sign,const Grouped& g,U off,int bits) {
        I base=0;
        subs.reserve(g.parts.size());
        for(Half h:g.parts) {
            subs.emplace_back(items,grid,sign,h,off,bits,base);
            base+=h.size();
        }
    }
    Bits decode(I code) const {
        int i=subs.size()-1;
        while(subs[i].base>code) --i;
        return subs[i].decode(code);
    }
};
static vector<Matched> initialBins(const vector<int>& items,const Grouped& l,const Grouped& r,
                                   V target,V width,int limit, double end) {
    Grid grid(width,false);
    constexpr int H=19;
    int bits=1;
    while((l.size>>bits)>(1<<H)*.65) bits++;
    U off=rng();
    Joint left(items.data(),grid,1,l,off,bits);
    Joint right(items.data()+l.count(),grid,-1,r,off+grid.key(target),bits);
    vector<Matched> res;
    vector<U> table(1<<H,0);
    auto hit=[&](I lc,I rc) __attribute__((noinline)) {
        Bits ids=left.decode(lc)|right.decode(rc);
        V d=load(ids)-target;
        for(int i=0;i<3;i++) if(abs(d[i])>width[i]*1.25) return;
        res.push_back({ids,d});
    };
    for(int b=0;b<(1<<bits);b++) {
        for(auto& sub:left.subs) sub.process<true,H>(b,bits,table.data(),hit);
        for(auto& sub:right.subs) sub.process<false,H>(b,bits,table.data(),hit);
        if(res.size()>=(size_t)limit || ((b&15)==15 && now()>=end)) break;
    }
    return res;
}
