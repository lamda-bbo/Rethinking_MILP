#pragma once
#include "match.h"
#include <set>

static int nbits(Bits x) {
    return __builtin_popcountll(U(x))+__builtin_popcountll(U(x>>64));
}
static vector<int> members(Bits x) {
    vector<int> result;
    while(x) { result.push_back(first(x)); x&=x-1; }
    return result;
}

static Half full(int n) {
    int q=max(0,n*2/3-6);
    q=min(q,10);
    return {{q,0,q},{n-q,0,n-q}};
}
#include "rounding.h"
// State of a partial partition. delta is the deviation from the ideal
// total load in the remaining r bins. The other bin deficits are fixed.
struct State {
    Bits rem;
    V delta,peak,sum;
    int r;
    Bits groups[10]={};
    double lb;
    bool operator<(const State& b) const {return lb<b.lb;}
};

struct Bulk {
    Plan p;
    V mu,slack;
    State root;
    double roundLimit=-1e100;
    Bulk(Plan t):p(t) {
        mu=a.target-p.mean;
        for(int d=0;d<3;d++) {
            double q=p.mean[d];
            slack[d]=q<0?-q:clamp(p.peak[d]-q,0.,q);
        }
        root.rem=0;
        for(int i:p.bulk()) root.rem|=bit(i);
        root.r=a.m;
        root.peak=p.peak;
        root.lb=p.score;
    }

    // Set the cell volume, giving more accuracy to the resources with
    // no slack at the relaxed optimum.
    V width(double vol) {
        double l=0,r=cbrt(vol)*1.01;
        for(int i=0;i<60;i++) {
            double e=(l+r)*.5;
            double v=1;
            for(int j=0;j<3;j++) v*=max(e,slack[j]);
            if(v>vol) r=e;
            else l=e;
        }
        V w;
        for(int j=0;j<3;j++) w[j]=max(max(1.e-10,l),slack[j]);
        return w;
    }
    State append(State s, Bits use, V err) const {
        s.groups[--s.r]=use;
        s.rem^=use;
        s.delta=s.delta-err;
        V deficit=p.mean-err;
        s.peak=s.peak.vmax(deficit);
        s.sum=s.sum+deficit.pos();
        V res=p.mean*s.r-s.delta;
        s.lb=p.score+a.price.dot(s.sum+res.pos()-p.mean.pos()*a.m)
                    +a.mxprice.dot(s.peak.vmax(res*(1./s.r))-p.peak.vmax(p.mean));
        return s;
    }
    void submit(const State& s) {
        auto sol=p.bins();
        for(int i=1;i<a.m;i++) sol[a.h+i]=members(s.groups[i]);
        sol[a.h]=members(s.rem);
        offer(sol);
    }
    vector<State> search(const State& s, Half l, Half r, V w) {
        vector<int> pool=members(s.rem);
        shuffle(pool.begin(),pool.end(),rng);
        int used=l.count()+r.count();
        if(used>int(pool.size())) return {};
        V shift=s.delta*(1./s.r);
        V target=mu+shift;
        auto res=l.size()>15000000 ?
            match<17>(pool,l,r,target,w,500) : match<15>(pool,l,r,target,w,500);
        vector<State> v;
        for(auto& cand:res) {
            State nxt=append(s,cand.mask,cand.dev+shift);
            if(nxt.lb<best-1e-11) {
                if(s.r==2) submit(nxt);
                else v.push_back(nxt);
            }
        }
        sort(v.begin(),v.end());
        return v;
    }

    bool enough() const {return done() || best<p.score+1e-10 || best<=roundLimit+1.e-10;}
    void last(const State& s,double vol, int maxn=46) {
        int n=min(nbits(s.rem)-1,maxn);
        if(n<2) return;
        search(s,full(n/2),full(n-n/2),width(vol));
    }

    void fast(double vol,int k) {
        State s=root;
        V w=width(vol);
        while(s.r>2 && !enough()) {
            int n=min(nbits(s.rem),2*k);
            auto opts=search(s,full(n/2),full(n-n/2),w);
            if(opts.empty()) return;
            s=opts[0];
        }
        if(s.r==2 && !enough()) last(s,vol*15,k*2+1);
    }
    double scaleGap(double v) {
        V w=width(v);
        double g=0;
        for(int j=0;j<3;j++) if(w[j]>slack[j]) g+=w[j];
        return max(g,1.e-9);
    }
    double factor() const {
        return exp2((94-nbits(root.rem))*0.51);
    }

    struct Triple {
        int i,j,k;
        double value;
        bool operator<(const Triple& b) const {return value>b.value;}
    };

    // Estimate the volume allowed for the split of the last two bins
    // with a given objective. In each coordinate the two loads are the
    // residual average plus and minus an unknown difference.
    double splitPriority(const State& t,double goal) const {
        double lb=max(0.,(t.lb-p.score)/300);
        double g=max(goal,1.28*lb);
        double eps=g-lb;
        V q=p.mean-t.delta*.5;
        V u=(t.peak-q).pos();
        for(int j=0;j<3;j++) u[j]=min(u[j],abs(q[j]));
        double v=u[0]*u[1]*u[2]+eps*(u[0]*u[1]+u[1]*u[2]+u[0]*u[2]+eps*(u.sum()*.5+eps/6));
        return log2(v)+nbits(t.rem)*.56-6*log2(g/goal);
    }
    vector<Matched> bins;
    // A random split of the items gives a new collection of close
    // single-bin matches. Combine them with matches from earlier
    // rounds. Any three pairwise disjoint matches leave just one
    // subset-sum problem, since the last bin gets the complement.
    void triples(bool quick=false) {
        double st=now();
        auto pool=members(root.rem);
        shuffle(pool.begin(),pool.end(),rng);
        int n=pool.size(), k=n/2;
        Grouped l(k),r(n-k);
        if(quick) {
            int m=min(27,k-12);
            l=r=Grouped(Half{{12,2,3},{m,5,6}});
        }
        double vol=quick?2.8e-14:1.92e-16 * pow(1.35e9/sqrt(double(l.size)*r.size),1.28);
        V w=width(vol);
        // If only one coordinate is tight, a cell much finer than the
        // input precision can miss every subset. Narrow the loose
        // coordinates instead.
        double ratio=1;
        for(int j=0;j<3;j++) if(w[j]<5.6e-8) w[j]=5.6e-8;
        for(int j=0;j<3;j++) ratio*=w[j];
        ratio/=vol;
        if(ratio>1) {
            int cnt=0;
            for(int j=0;j<3;j++) cnt+=w[j]>5.7e-8;
            double factor=pow(1/ratio,1./max(1,cnt));
            for(int j=0;j<3;j++) if(w[j]>5.7e-8) w[j]*=factor;
        }
        V shift;
        for(int j=0;j<3;j++) if(slack[j]<w[j]) shift[j]=-w[j]*.17;
        double cutoff=deadline-.23*(deadline-st);
        auto extra=initialBins(pool,l,r,mu+shift,w,quick?4900:18000,cutoff);
        double gen=now();
        if(enough()) return;
        // Once its bound is too high, an entire bin can be dropped.
        bins.erase(remove_if(bins.begin(),bins.end(),[&](auto& b) {
            return append(root,b.mask,b.dev).lb>=best;
        }),bins.end());
        set<Bits> seen;
        for(auto& b:bins) seen.insert(b.mask);
        int past=bins.size();
        for(auto& b:extra) {
            b.dev=b.dev+shift;
            if(append(root,b.mask,b.dev).lb<best && seen.insert(b.mask).second)
                bins.push_back(b);
        }
        vector<Triple> trips;
        vector<int> row;
        double g=scaleGap(1.55e-18*factor())*1.03;
        if(quick) g*=3;
        if(g<1e-8) g=6.e-8;
        auto pick=[&](const State& s,int i){return append(s,bins[i].mask,bins[i].dev);};
        for(int i=past;i<(int)bins.size();i++) {
            if((i&63)==0 && done()) return;
            State a=pick(root,i);
            if(a.lb>=best) continue;
            row.clear();
            for(int j=0;j<i;j++) if(!(bins[i].mask&bins[j].mask)) row.push_back(j);
            for(int y=1;y<(int)row.size();y++) {
                int j=row[y];
                State b=pick(a,j);
                if(b.lb>=best) continue;
                for(int z=0;z<y;z++) {
                    int k=row[z];
                    if(bins[j].mask&bins[k].mask) continue;
                    State c=pick(b,k);
                    if(c.lb<best) {
                        double x=splitPriority(c,g);
                        trips.push_back({i,j,k,x});
                    }
                }
            }
            if(trips.size()>1000000) {
                nth_element(trips.begin(),trips.begin()+160000,trips.end());
                trips.resize(160000);
            }
        }
        if(trips.size()>140000) {
            nth_element(trips.begin(),trips.begin()+140000,trips.end());
            trips.resize(140000);
        }
        sort(trips.begin(),trips.end());
        double maxSpend=min(deadline,now()+(quick?1.:max(10.,(gen-st)*1.45)));
        if(deadline-maxSpend<10) maxSpend=deadline;
        V w2=width(vol*(quick?5.:145.));
        for(int i=0;i<3;i++) {
            w2[i]=min(.008,max({w2[i],8.*slack[i],3.02e-7}));
        }
        for(auto c:trips) {
            if(enough() || now()>=maxSpend) break;
            State t=pick(pick(pick(root,c.i),c.j),c.k);
            if(t.lb>=best-1.e-11) continue;
            // By symmetry one arbitrary remaining item can go in
            // the last bin. Limit the free set for unusually big pools.
            int left=min(nbits(t.rem)-1,46);
            search(t,full(left/2),full(left-left/2),w2);
        }
        if(quick) bins.clear();
        if(bins.size()>48000) bins.erase(bins.begin(),bins.begin()+bins.size()-30000);
    }
    bool onGrid(int d) {
        Rounding round(d,root.rem);
        double bound=p.score+a.mxprice[d]*max(0.,round.lower-p.mean[d]);
        cerr<<"rounding "<<d<<" special "<<nbits(round.special)<<" unit "<<round.grid<<" patterns "<<round.patterns.size()<<" floor "<<bound<<"\n";
        V w=slack*1.35;
        w[d]=round.grid*1.05;
        int len=clamp((int)ceil(-0.5*log2(w[0]*w[1]*w[2])),18,24);
        double stop=min(deadline,now()+15);
        while(now()<stop && best>bound+1.e-10) {
            auto slots=round.patterns[rng()%round.patterns.size()];
            shuffle(slots.begin(),slots.end(),rng);
            stable_sort(slots.begin(),slots.end(),[](auto x,auto y){return nbits(x.fixed)>nbits(y.fixed);});
            State s=root;
            for(int i=0;i<4&&!done();i++) {
                auto ids=members(s.rem&~round.special);
                shuffle(ids.begin(),ids.end(),rng);
                V center=mu+s.delta*(1./s.r);
                center[d]=slots[i].goal;
                int n=min(2*len,(int)ids.size());
                auto hits=match(ids,full(n/2),full(n-n/2),center-load(slots[i].fixed),w,1000);
                State nxt;
                double bestMerit=1e99;
                for(auto& c:hits) {
                    Bits b=c.mask|slots[i].fixed;
                    State test=append(s,b,load(b)-mu);
                    if(i==3) {
                        if(test.lb<best) submit(test);
                    } else {
                        double merit=(test.lb-bound)*1e9+nbits(b);
                        for(int j=0;j<3;j++) if(j!=d) merit+=abs(test.delta[j])/w[j];
                        if(merit<bestMerit) {bestMerit=merit;nxt=test;}
                    }
                }
                if(bestMerit==1e99) break;
                s=nxt;
            }
        }
        roundLimit=bound;
        return best<=bound+1.e-10;
    }
    void run() {
        for(int k:{19,19,20,21,22}) {
            if(enough()) break;
            fast(ldexp(2.0e-12,2*(19-k)),k);
        }
        if(a.m==5 && nbits(root.rem)>=80) {
            int active=0,d=0;
            for(int j=0;j<3;j++) if(slack[j]<=1.e-10) {active++;d=j;}
            if(active==1 && !enough() && onGrid(d)) return;
            if(!enough() && best-p.score>0.001) triples(true);
            while(!enough() && deadline-now()>1.4) triples();
        }
    }
};
