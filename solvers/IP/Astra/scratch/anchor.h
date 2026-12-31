#pragma once

// Relax each small item remaining after some large bins have been
// fixed into independently divisible loads. In each dimension let S
// be the total remaining shortage. With cap t on individual shortages
// we need m*t + sum_i min(t, d_i) >= S, where d_i is the shortage
// before adding any further small items to large bin i.
struct Relax {
    V neg;
    vector<V> sum;
    vector<double> inv;
    int k;
    void setup(const vector<int>& rest) {
        k=rest.size();
        sum.assign(k+1,{});
        inv.resize(k+1);
        for(int i=0;i<=k;i++) inv[i]=1./(a.m+k-i);
        for(int d=0;d<3;d++) {
            vector<double> dif;
            for(int i:rest) dif.push_back(a.target[d]-a.x[a.large[i]][d]);
            sort(dif.begin(),dif.end());
            for(int t=0;t<k;t++) {
                sum[t+1][d]=sum[t][d]+dif[t];
                neg[d]+=min(0.,dif[t]);
            }
        }
    }
    V water(V residual,V mx={}) const {
        for(int i=0;i<=k;i++) mx=mx.vmax((residual-sum[i])*inv[i]);
        return mx;
    }
};
struct Cand {
    V def;
    double key;
    Bits ids;
};

// Search boxes in deficit space. Grouping candidates with similar
// deficits lets us skip whole groups in the branch and bound.
struct Box {
    V lo,hi;
    int start,end,skip;
};
struct Tree {
    vector<Cand> list;
    vector<Box> nodes;
    void build(int l,int r) {
        int idx=nodes.size();
        nodes.emplace_back();
        V lo=list[l].def,hi=lo;
        for(int i=l+1;i<r;i++) {
            V d=list[i].def;
            for(int j=0;j<3;j++) lo[j]=min(lo[j],d[j]);
            hi=hi.vmax(d);
        }
        int end=r;
        if(r-l>20) {
            V w=hi-lo;
            int dim=w[1]>w[0];
            if(w[2]>w[dim]) dim=2;
            int mid=(l+r)/2;
            nth_element(list.begin()+l,list.begin()+mid,list.begin()+r,
                [dim](const Cand& x,const Cand& y){return x.def[dim]>y.def[dim];});
            build(l,mid);
            build(mid,r);
            end=l;
        }
        nodes[idx]={lo,hi,l,end,(int)nodes.size()};
    }
};
struct Enum {
    vector<Tree> choices;
    vector<Relax> after;
    vector<int> order,items;
    V initial;
    Plan winner;
    unsigned long nodes=0, tested=0;
    double until;
    bool stopped=false;
    Enum(Plan p):winner(p) {
        initial=a.target*a.bins-a.total;
        order.resize(a.h);
        choices.resize(a.h);
        after.resize(a.h);
        iota(order.begin(),order.end(),0);
        items=a.small;
        sort(items.begin(),items.end(),[](int i,int j){return a.x[i].sum()<a.x[j].sum();});
    }
    void generate(int i,const Relax& r,int from, V d,Bits occ) {
        if((++nodes&16383)==0 && now()>until) stopped=true;
        if(stopped) return;
        V x=initial-d;
        V water=r.water(x);
        double norm=a.price.dot((x-r.neg).pos());
        if(norm+a.mxprice.dot(water)>winner.score+1e-10) return;
        double key=norm+a.price.dot(d.pos())+a.mxprice.dot(water.vmax(d));
        if(key<=winner.score+1e-10) {
            auto& v=choices[i].list;
            if(v.size()>=2000000) {stopped=true;return;}
            v.push_back({d,key,occ});
        }
        if(d.pos().sum()<=0) return;
        // A lower bound without the nonnegativity restriction on the
        // peak grows by at least the slope below for each added unit.
        double base=norm+a.mxprice.dot(r.water(x,x*r.inv[0]));
        double slope=*min_element(a.mxprice.a,a.mxprice.a+3)*r.inv[0];
        for(int j=from;j<(int)items.size();j++) {
            int s=items[j];
            if(base+slope*a.x[s].sum()>winner.score+1e-10) break;
            generate(i,r,j+1,d-a.x[s],occ|bit(s));
            if(stopped) return;
        }
    }
    void solveRec(int level,Plan& p,Bits occ,V residual,V mx,V pos) {
        if(stopped) return;
        if(level==a.h) {
            p.calc();
            if(p.score<winner.score-1e-12) winner=p;
            return;
        }
        int b=order[level];
        const Relax& r=after[level];
        const Tree& branch=choices[b];
        V need=residual-r.neg;
        V minpos=need.pos();
        V mx0=level?after[level-1].water(residual,mx):mx;
        for(int idx=0;idx<(int)branch.nodes.size();) {
            if((++tested&16383)==0 && now()>until) {stopped=true; return;}
            const Box& box=branch.nodes[idx];
            V peak=r.water(residual-box.hi,mx0.vmax(box.lo));
            V ps=pos+minpos.vmax(box.lo).vmax(need-box.hi);
            if(a.mxprice.dot(peak)+a.price.dot(ps)>winner.score+1e-10) {
                idx=box.skip;
                continue;
            }
            ++idx;
            for(int j=box.start;j<box.end;j++) {
                const auto& c=branch.list[j];
                if(occ&c.ids) continue;
                V rem=residual-c.def, peak=mx.vmax(c.def), ps=pos+c.def.pos();
                if(a.price.dot(ps+(rem-r.neg).pos())+a.mxprice.dot(r.water(rem,peak))>winner.score+1e-10) continue;
                p.f[b]={a.target-a.x[a.large[b]]-c.def,c.ids};
                solveRec(level+1,p,occ|c.ids,rem,peak,ps);
                if(stopped) return;
            }
        }
    }
    void run(double limit) {
        until=limit;
        for(int i:order) {
            vector<int> rest=order;
            rest.erase(rest.begin()+i);
            Relax r;
            r.setup(rest);
            generate(i,r,0,a.target-a.x[a.large[i]],0);
            if(stopped || choices[i].list.empty()) {stopped=true; return;}
        }
        sort(order.begin(),order.end(),[&](int i,int j){return choices[i].list.size()<choices[j].list.size();});
        for(int i=0;i<a.h;i++) {
            after[i].setup(vector<int>(order.begin()+i+1,order.end()));
            Tree& t=choices[order[i]];
            t.build(0,t.list.size());
        }
        Plan p;
        solveRec(0,p,0,initial,{},{});
    }
};
