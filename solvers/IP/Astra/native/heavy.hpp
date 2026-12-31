#pragma once
#include "core.hpp"

// Each large item anchors a bin. For a complete choice of these bins,
// relax the remaining items to three independently divisible resources.
struct Relax {
    V remaining, worst, positive;
    Relax add(V d) const {
        return {remaining-d, worst.cmax(d), positive+d.pos()};
    }
};
struct Anchor {
    vector<Mask> bins;
    Relax state;
    double cost = INF;
};

struct Floors {
    struct Axis {
        double prefix[12];
        double reciprocal[12];
        int len;
        double negative;
        void init(vector<double>& a,int m){
            sort(a.begin(),a.end());
            double s=0;
            negative=0;
            len=0;
            for(double x:a) {
                if(x>0){
                    prefix[len]=s;
                    len++;
                }
                s+=x;
                if(x<0) negative+=x;
            }
            prefix[len++]=s;
            for(int i=0; i<len; ++i) reciprocal[i]=1./(m+len-i-1);
        }
        double minMax(double resid, double worst) const {
            for(int i=0;i<len;++i)
                worst=max(worst,(resid-prefix[i])*reciprocal[i]);
            return worst;
        }
    } axis[3];
    V neg;
    void init(const Instance &in, int free) {
        for(int k=0;k<3;k++){
            vector<double> a;
            for(int i=0;i<in.h;i++) if(free>>i&1) a.push_back(1-in.w[in.big[i]][k]);
            axis[k].init(a,in.m);
            neg[k]=axis[k].negative;
        }
    }
    // The uncommitted bins have residuals that cannot exceed the
    // residual of their anchor. Enforce those caps for every resource.
    double bound(const Instance &in,const Relax& s) const {
        V mx;
        for(int k=0;k<3;k++)
            mx[k]=axis[k].minMax(s.remaining[k],s.worst[k]);
        return mx.dot(in.c) + (s.positive+(s.remaining-neg).pos()).dot(in.p);
    }
};

struct AnchorSearch {
    struct Option {
        Mask mask;
        V d;
        double key;
    };
    const Instance &in;
    double limit, end;
    vector<Floors> floors;
    vector<vector<Option>> opts;
    vector<int> order;
    vector<Mask> current;
    long long nodes=0, enum_nodes=0;
    Anchor best;
    vector<Anchor> near;
    bool collect=false;
    bool stopped=false;
    AnchorSearch(const Instance& in,double end) : in(in),end(end),floors(1<<in.h),opts(in.h),order(in.h),current(in.h) {
        for(int i=0;i<(1<<in.h);++i) floors[i].init(in,i);
        iota(order.begin(),order.end(),0);
    }
    void enumerate(int i) {
        auto& options=opts[i];
        options.clear();
        const Floors& f=floors[((1<<in.h)-1) ^ (1<<i)];
        auto ids=in.small;
        V price;
        for(int k=0;k<3;k++) price[k]=in.c[k]*f.axis[k].reciprocal[0]+in.p[k];
        sort(ids.begin(),ids.end(),[&](int a,int b){return price.dot(in.w[a]) < price.dot(in.w[b]);});
        auto generate=[&](auto&& self, int first, Mask set, V d)->void {
            if((++enum_nodes & 16383)==0 && (seconds()>end || options.size()>2000000)) {stopped=true;return;}
            V remain=in.def-d;
            if(f.bound(in,{remain,{}, {}})>=limit) return;
            double key=f.bound(in,{remain,d.pos(),d.pos()});
            if(key<limit) options.push_back({set,d,key});
            double avail=limit-price.dot(remain-f.neg);
            for(int j=first;j<(int)ids.size();++j){
                int t=ids[j];
                if(price.dot(in.w[t])>avail+1e-11 || stopped) break;
                self(self,j+1,set | bitFor(t),d-in.w[t]);
            }
        };
        generate(generate,0,bitFor(in.big[i]),V(1)-in.w[in.big[i]]);
        sort(options.begin(),options.end(),[](auto& a,auto& b){return a.key<b.key;});
    }
    struct Block {
        V lo,hi;
        double key;
        Mask common;
        int start,stop;
        int a=-1,b=-1;
    };
    vector<Block> tree[10];
    int makeTree(int i,int l,int r){
        int idx=tree[i].size();
        Block block{V(INF),V(-INF),INF,~Mask(0),l,r};
        for(int j=l;j<r;j++){
            auto& o=opts[i][j];
            block.hi=block.hi.cmax(o.d);
            block.lo=V()-((V()-block.lo).cmax(V()-o.d));
            block.key=min(block.key,o.key);
            block.common&=o.mask;
        }
        tree[i].push_back(block);
        if(r-l>12){
            V width=block.hi-block.lo;
            int k=0;
            if(width[1]>width[k]) k=1;
            if(width[2]>width[k]) k=2;
            int s=(l+r)/2;
            auto p=opts[i].begin();
            nth_element(p+l,p+s,p+r,[k](auto& a,auto& b){return a.d[k]<b.d[k];});
            int a=makeTree(i,l,s),b=makeTree(i,s,r);
            if(tree[i][a].key>tree[i][b].key) swap(a,b);
            tree[i][idx].a=a;
            tree[i][idx].b=b;
        }
        return idx;
    }
    void search(int level, int free, Mask used, const Relax& s, int id=0) {
        if((++nodes&16383)==0 && seconds()>end) stopped=true;
        if(stopped) return;
        if(level==in.h) {
            if(collect){
                near.push_back({current,s,floors[0].bound(in,s)});
                if(near.size()>=256) stopped=true;
                return;
            }
            best={current,s,floors[0].bound(in,s)};
            limit=best.cost-1e-12;
            return;
        }
        int i=order[level];
        const Block& block=tree[i][id];
        if(block.key>=limit || (used & block.common)) return;
        int next=free^(1<<i);
        const Floors& f=floors[next];
        Relax lower{s.remaining-block.hi,s.worst.cmax(block.lo),s.positive+block.lo.pos()};
        if(f.bound(in,lower)>=limit) return;
        if(block.a>=0) {
            search(level,free,used,s,block.a);
            search(level,free,used,s,block.b);
            return;
        }
        for(int j=block.start;j<block.stop;++j) {
            auto &o=opts[i][j];
            if(o.key>=limit || (used&o.mask)) continue;
            Relax ns=s.add(o.d);
            if(f.bound(in,ns)>=limit) continue;
            current[i]=o.mask;
            search(level+1,next,used|o.mask,ns);
        }
    }
    void incumbent() {
        // Grow a disjoint set of options in several orders before the proof search.
        auto perm=order;
        mt19937 rng(5);
        for(int attempt=0;attempt<18;attempt++) {
            Relax s{in.def,{},{}};
            int free=(1<<in.h)-1;
            Mask used=0;
            for(int i:perm) {
                free^=1<<i;
                auto& f=floors[free];
                Mask m=bitFor(in.big[i]);
                V d=V(1)-in.w[in.big[i]];
                double value=f.bound(in,s.add(d));
                for(int j=0;j<min(256,int(opts[i].size()));j++){
                    auto &o=opts[i][j];
                    if(used&o.mask) continue;
                    double v=f.bound(in,s.add(o.d));
                    if(v<value){value=v;m=o.mask;d=o.d;}
                }
                current[i]=m;
                used|=m;
                s=s.add(d);
            }
            double val=floors[0].bound(in,s);
            if(val<best.cost) best={current,s,val};
            shuffle(perm.begin(),perm.end(),rng);
        }
    }
    vector<Anchor> alternatives(double margin,double newEnd) {
        if(stopped || best.cost==INF) return {};
        collect=true;
        end=newEnd;
        limit=best.cost+margin;
        for(int i:order){
            enumerate(i);
            if(stopped || opts[i].empty()) return {};
            tree[i].clear();
            makeTree(i,0,opts[i].size());
        }
        search(0,(1<<in.h)-1,0,{in.def,{},{}});
        sort(near.begin(),near.end(),[](auto& a,auto& b){return a.cost<b.cost;});
        return near;
    }
    Anchor solve() {
        Relax root{in.def,{},{}};
        int full=(1<<in.h)-1;
        double base=floors[full].bound(in,root);
        for(double delta=1.5;;delta*=1.55) {
            limit=min(best.cost,base+delta);
            bool all=true;
            for(int i:order){
                enumerate(i);
                if(stopped || opts[i].empty()){ all=false; break; }
            }
            if(all) {
                sort(order.begin(),order.end(),[&](int i,int j){return opts[i].size()<opts[j].size();});
                incumbent();
                limit=min(limit,best.cost);
                for(int i:order) {
                    tree[i].clear();
                    makeTree(i,0,opts[i].size());
                }
                search(0,full,0,root);
            }
            cerr<<"limit "<<base+delta<<" options";
            for(auto& o:opts) cerr<<" "<<o.size();
            cerr<<" enum "<<enum_nodes<<" nodes "<<nodes<<" cost "<<best.cost<<" @ "<<seconds()<<"\n";
            if(best.cost<=base+delta || stopped) break;
        }
        return best;
    }
};
