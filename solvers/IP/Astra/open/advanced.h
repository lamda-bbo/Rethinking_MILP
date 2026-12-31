#pragma once
#include "generate.h"
#include "residue.h"
#include <unordered_map>

struct Engine: Partition {
    using Partition::Partition;
    unordered_set<Bits,MaskHash> seen;
    vector<Pack> pool;
    unordered_map<Bits,int,MaskHash> tested;
    double discrete=0;
    Residues residues[3];
    int active=0;
    int round=0;
    V lattice;
    bool done() const {return excess<=discrete+1.e-10;}
    void discreteBound() {
        V gap;
        for(int k=0;k<3;k++) {
            if(slack[k]<1.e-7) {
                gap[k]=max(0.,residues[k].compute(w,k)-slack[k]);
                if(slack[k]<1.e-11) active++;
            }
        }
        lattice=gap;
        discrete=M.penalty.dot(gap);
    }
    // Choose anisotropic tolerances. A resource with room below the
    // maximum needs less precision. A large overshoot may still cost
    // one unit per unit of load, compared with 300 for the maximum.
    V widths(double v) const {
        double l=0,r=1.;
        V a;
        for(int i=0;i<60;i++) {
            double x=(l+r)*.5;
            for(int k=0;k<3;k++) a[k]=min(1.8*slack[k]+x,abs(avg[k])*1.8+300*x);
            if(volume(a)>v) r=x;
            else l=x;
        }
        for(int j=0;j<3;j++) a[j]=max(active<=1 ? 1.25e-7 : 6.e-8,a[j]);
        return above(a);
    }

    void generate(double until,double span) {
        V width=widths(7.e-17*pow(145./max(.2,span),.62));
        V center=mean;
        for(int k=0;k<3;k++) center[k]-=.05*width[k];
        size_t limit=active<=1 ? pool.size()+30000 : 450000;
        while(now()<until && pool.size()<limit) {
            // Leave enough items for a good final split. Vary the
            // number allowed in each half to sample different bin sizes.
            int k=10;
            if (active>1 && n<=96 && round++%4!=2) k=9;
            if (n<88 && k==10) k=9;
            Generator g(*this,width,center,k);
            for(int i=0;i<165 && now()<until && pool.size()<limit;i++) {
                g.batch((i&1)?(i+1)/2:-i/2,[&](Pack a){
                    if (pool.size()>=limit) return;
                    if (active<=1) {
                        V x=a.dev.hi(a.dev*(-.25));
                        if ((x-slack-lattice).largest()>7.e-8) return;
                    }
                    if (!seen.insert(a.mask).second) return;
                    pool.push_back(a);
                });
            }
        }
    }

    struct Triple {
        int i,j,k,m;
        double floor;
        V free1,free2;
        double rate;
        double time;
        // Estimate the number of hits below cost b. The positive
        // octant of the acceptance region is a box enlarged by a
        // simplex. Use its volume times the number of binary splits
        // and an empirical density factor to prioritize the search.
        double expectedHits(double b) const {
            if (floor>=b) return 0.;
            double g=(b-floor)/300.;
            V f;
            for(int j=0;j<3;j++) f[j]=min(free1[j],free2[j]+150*g);
            double v=f.x*f.y*f.z+g*(f.x*f.y+f.y*f.z+f.z*f.x+g*(.5*f.sum()+g/6));
            return ldexp(88.*v,m);
        }
    };
    double single(Pack p) {
        V x=p.dev;
        V y=x*(-.25);
        V maxv=x.hi(y);
        double cost=M.penalty.dot((maxv-slack-lattice).hi())+M.cost.dot(
             (V{}-avg-x).hi()+(V{}-avg-y).hi()*4-(V{}-avg).hi()*5);
        if (active<=1) return cost+M.rng()*1.e-18;
        double bias=0.;
        for(int k=0;k<3;k++) {
            if(slack[k]<1.e-5) bias+=max(0.,-x[k])*M.penalty[k]*.2;
        }
        return (cost+bias)*pow(1.18,sizeOf(p.mask)-18);
    }
    vector<Triple> find_triples(double until) {
        double t0=now();
        vector<pair<double,int>> ids;
        for(int i=0;i<(int)pool.size();i++) {
            auto v=pool[i].dev;
            double lo=M.penalty.dot((v.hi(v*(-.25))-slack).hi());
            if(lo<excess+1.e-10) ids.emplace_back(single(pool[i]),i);
        }
        sort(ids.begin(),ids.end());
        int N=min<int>(until-t0<4?7200:until-t0<12?10500:18000,ids.size());
        vector<int> idx(N);
        for(int i=0;i<N;i++) idx[i]=ids[i].second;
        // Build the graph of mutually compatible bins, and list the
        // triangles. A set of three bins leaves a binary partition.
        vector<Triple> result;
        vector<int> neighbors(N), common(N);
        vector<Bits> ms(N);
        int cols=(N+63)/64;
        // occ has a row of bits per item, marking bins that use it.
        // OR the rows for the current bin to get incompatible bins.
        vector<U64> occ(n*cols), bad(cols);
        for(int a=0;a<N;a++) {
            if ((a&15)==0 && (now()>until || done() || result.size()>=900000)) break;
            int i=idx[a];
            auto [mi,x]=pool[i];
            int deg=0;
            int col=a/64;
            fill_n(bad.data(),col+1,0);
            for(Bits bits=mi;bits;bits&=bits-1) {
                U64 *src=occ.data()+firstOf(bits)*cols;
                for(int c=0;c<=col;c++) bad[c]|=src[c];
                src[col]|=1ULL<<(a%64);
            }
            bad[col]|=(~0ULL)<<(a%64);
            for(int c=0;c<=col;c++) for(U64 bits=~bad[c];bits;bits&=bits-1) {
                int j=idx[c*64+__builtin_ctzll(bits)];
                ms[deg]=pool[j].mask;
                neighbors[deg++]=j;
            }
            for(int b=0;b<deg;b++) {
                int j=neighbors[b];
                auto [mj,y]=pool[j];
                int previous=0;
                for(int c=0;c<b;c++) {
                    if(mj&ms[c]) continue;
                    int k=neighbors[c];
                    auto [mk,z]=pool[k];
                    V mid=(x+y+z)*(-.5);
                    V mx=slack.hi(x).hi(y).hi(z).hi(mid);
                    V neg=V{}-avg;
                    V spill=(neg-x).hi()+(neg-y).hi()+(neg-z).hi()+(neg-mid).hi()*2-neg.hi()*5;
                    double floor=M.penalty.dot(mx-slack)+M.cost.dot(spill);
                    if (floor>=excess-1.e-12) continue;
                    if(active<3) for(int axis=0;axis<3;axis++) if(!residues[axis].rem.empty()) {
                        double e=residues[axis].half(all^(mi|mj|mk),mean[axis]-mid[axis]);
                        floor+=M.penalty[axis]*max(0.,mid[axis]+e-mx[axis]);
                        mx[axis]=max(mx[axis],mid[axis]+e);
                    }
                    if (floor>=excess-1.e-12) continue;
                    // A fourth disjoint bin already in the pool gives a
                    // complete allocation without another subset search.
                    for(int l=0;l<previous;l++) {
                        int t=common[l];
                        if(ms[t]&mk) continue;
                        auto &q=pool[neighbors[t]];
                        Pack sol[5]={pool[i],pool[j],pool[k],q,
                            {all^(mi|mj|mk|q.mask),mid*2-q.dev}};
                        propose(sol);
                    }
                    common[previous++]=c;
                    if(floor>=excess-1.e-12) continue;
                    int m=min(n-sizeOf(mi|mj|mk)-1,44);
                    double work=ldexp(1.,m/2)*(1+(m%2)*.5);
                    double cost=work*(m<37?6.0e-9:(m<=39?8.0e-9:(m<42?1.2e-8:2.e-8)));
                    auto test=tested.find(mi|mj|mk);
                    if (test!=tested.end()) cost*=min(64,1<<min(6,test->second*2));
                    result.push_back({i,j,k,m,floor,mx-mid,absv(avg+mid),0.,cost});
                }
            }
        }
        return result;
    }

    void refine(double until) {
        vector<Triple> triples=find_triples(until);
        if (triples.empty() || done() || now()>=until) return;
        erase_if(triples,[&](const Triple& t){return t.floor>=excess-1.e-12;});
        if (triples.empty()) return;
        double t0=now();
        // Estimate which target can be attained. Score a triple by the
        // volume of splits reaching the target divided by search cost.
        double b=excess;
        double lo=discrete,hi=min(excess,.2);
        for(int i=0;i<20;i++) {
            if(now()>=until) return;
            b=(lo+hi)*.5;
            double prob=0.;
            for(auto& t:triples) prob+=t.expectedHits(b);
            if(prob<2.) lo=b;
            else hi=b;
        }
        double time=0,prob=0;
        int good=0;
        for(int i=0;i<5;i++) {
            if(now()>=until) return;
            for(auto& t:triples) t.rate=t.expectedHits(b)/t.time;
            auto last=partition(triples.begin(),triples.end(),[](const Triple &a){return a.rate>0;});
            good=last-triples.begin();
            sort(triples.begin(),last,[](const Triple &a,const Triple &b){return a.rate>b.rate;});
            time=prob=0;
            for(int j=0;j<good && time<until-t0;j++) {
                auto& t=triples[j];
                time+=t.time; prob+=t.rate*t.time;
            }
            if (prob>1.55 || b>excess*.99 || good==(int)triples.size()) break;
            b=min(excess,b*1.32);
        }
        for(int i=0;i<good && now()<until && !done();i++) {
            auto &t=triples[i];
            if(t.floor>=excess-1.e-12) continue;
            Pack a[5]={pool[t.i],pool[t.j],pool[t.k]};
            tested[a[0].mask|a[1].mask|a[2].mask]++;
            split(a,min(excess,max(b,active<=1 ? 4.e-5 : 1.2e-5)));
        }
    }

    void solve() {
        warmStart();
        if(s!=5 || n<75 || n>104) return;
        discreteBound();
        double start=now();
        double span=6.;
        while (!done() && now()<M.end-.05) {
            double until=min(M.end,start+span);
            span=span<20 ? 24. : min(span*3.,span+160.);
            if(until<=now()+.05) continue;
            double t=now();
            generate(t+.712*(until-t),until-start);
            refine(until);
            if(active<=1 && !done() && pool.size()>=50000) {
                pool.clear();
                seen.clear();
            } else if(pool.size()>=450000 && now()-t<.1) break;
        }
    }
};
