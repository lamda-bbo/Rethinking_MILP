#pragma once
#include "probe.hpp"
#include "choices.hpp"
void save(Dispatch &d);
extern double bestCost;
extern Decisions bestDecision;
struct Move{
    int g=-1,k=0;
    double lb=0,reg=0;
    double score()const{return lb+reg;}
};
struct Search {
    Economic ec;
    DualProbe fast;
    bool fastMode=false;
    Library lib;
    State current;
    double cost;
    int bestCut=0;
    vector<Support> cuts;
    vector<Move> moves;
    mt19937 rng{432154};
    int tests=0,nimp=0;
    bool init(const Decisions&d){
        current=lib.init(d);
        ec.make(lib.get(current));
        if(!ec.compute())return false;
        cost=ec.obj();
        cuts.emplace_back().init(ec,lib,current);
        reset();
        logmsg("Search %d moves LP %.2f",int(moves.size()),cost);
        return true;
    }
    void cut(const Support &p,double offset){
        for(auto &m:moves){
            auto& c=p.cost[m.g];
            double v=offset+(c[m.k]-c[current[m.g]]);
            m.lb=max(v,m.lb);
        }
    }
    void reset(){
        moves.clear();
        pairsBuilt=false;
        for(int g=0;g<G;g++){
            auto &unit=lib.units[g];
            auto b=unit.opt[current[g]].bits;
            for(int i=0;i<unit.opt.size();i++)if(i!=current[g]){
                BitMask delta=b^unit.opt[i].bits;
                double volume=bitcount(delta)*gen[g].cap;
                double reg=volume*.25+gen[g].cap*1.;
                moves.push_back({g,i,-INF,reg});
            }
        }
        for(int j=0;j<B;j++){
            auto& b=job[j];BitMask used=0;
            for(int l=0;l<B;l++)if(l!=j && job[l].z==b.z)used|=lib.span[l][current[G+l]];
            for(int s=b.first;s<=b.last;s++)if(!(used&lib.span[j][s]) && s!=current[G+j]){
                double reg=300.*min(b.dur,abs(current[G+j]-s));
                moves.push_back({G+j,s,-INF,reg});
            }
        }
        for(auto& c:cuts){
            c.add(lib);cut(c,c.eval(current)-cost);
        }
    }
    bool saveCurrent(bool careful=false){
        if(ec.dec.mode[0][0]!=2 || cost>=bestCost || ec.slackSum()>1.e-6)return true;
        if(careful){
            for(int variant=0;variant<3;variant++){
                if(variant){
                    if(bestCost-cost<125 || left()<2.2)break;
                    ec.set(lib.get(current));
                    if(!ec.compute())return false;
                }
                if(!ec.roundStorage(variant))return false;
                logmsg("Battery LP %.2f rounded %.2f slack %.3f",cost,ec.obj(),ec.slackSum());
                save(ec);
            }
            return true;
        }
        ec.setBattery();
        if(!ec.compute())return false;
        save(ec);
        return true;
    }
    bool probe(const State& s,double extra=0){
        auto next=lib.get(s);
        if(fastMode){
            Price pr;
            if(fast.query(next,pr,cost+extra+1000.) && fast.value>cost+extra+.01){
                auto&p=cuts.emplace_back();p.price=pr;p.finish(fast.value,lib,s);
                cut(p,p.eval(current)-cost);
                ++tests;
                return true;
            }
        }
        ec.set(next);
        if(!ec.compute())return false;
        tests++;
        auto& p=cuts.emplace_back();
        p.init(ec,lib,s);
        if(ec.obj()<cost+extra-.001){
#ifndef QUIET
            string log;
#endif
            for(int g=0;g<N;g++)if(s[g]!=current[g]){
                if(g<G){
                    auto& v=lib.units[g];
                    v.nearby(s[g]);
#ifndef QUIET
                    log+=" u"+to_string(g)+"=";
                    for(int j=0;j<v.opt[s[g]].nr;j++){
                        auto [a,b]=v.opt[s[g]].run[j];log+=to_string(a)+"-"+to_string(b)+",";
                    }
#endif
                }
#ifndef QUIET
                else log+=" job"+to_string(g-G)+"="+to_string(s[g]);
#endif
            }
#ifndef QUIET
            logmsg("Test %d new %.2f, gain %.2f (%s) slack %.6g",tests,ec.obj(),cost-ec.obj(),log.c_str(),ec.slackSum());
#endif
            current=s;cost=ec.obj();nimp++;bestCut=cuts.size()-1;
            if(fastMode){fast.init(ec);}
            reset();
            if((nimp%8==0||bestCost-cost>15000) && !saveCurrent())return false;
        }else cut(p,p.eval(current)-cost);
        return true;
    }
    void polish(){
        if(left()<1 || cost>=bestCost-1.e-4)return;
        ec.set(lib.get(current));if(!ec.compute())return;
        saveCurrent(true);
    }
    struct Alt{
        int g,k,block;
        double reg;
        int worst;
        double lb;
    };
    struct Pair{
        int i,j;
        double lb,reg;
    };
    vector<Alt> shortlist;
    vector<Pair> pairs;
    bool pairsBuilt=false;
    bool pairPhase=false;
    void enumeratePairs(){
        double start=elapsed();
        shortlist.clear();pairs.clear();pairsBuilt=true;
        auto& ref=cuts[bestCut];
        for(int i=0;i<moves.size();){
            int g=moves[i].g;
            if(g>=G)break;
            int j=i+1;
            while(j<moves.size() && moves[j].g==g)j++;
            vector<int> selected;
            int limit=gen[g].mint==4?6:(gen[g].mint==24?10:24);
            if(j-i>limit){
                auto choose=[&](int n,auto key){
                    n=min(j-i,n);
                    partial_sort(moves.begin()+i,moves.begin()+i+n,moves.begin()+j,
                        [&](const Move &a,const Move &b){return key(a)<key(b);});
                    for(int h=i;h<i+n;h++)selected.push_back(moves[h].k);
                };
                choose(limit,[](const Move& a){return a.lb+.5*a.reg;});
                choose(limit/2,[&](const Move& a){return ref.cost[g][a.k]+.4*a.reg;});
                choose(limit/2,[&](const Move& a){return (ref.cost[g][a.k]-ref.cost[g][current[g]])/(100.+a.reg);});
                choose(limit/2,[](const Move& a){return a.reg;});
                selected.push_back(lib.units[g].idx.begin()->second);
                selected.push_back(lib.units[g].idx.rbegin()->second);
                sort(selected.begin(),selected.end());
                for(int h=i;h<j;h++)if(binary_search(selected.begin(),selected.end(),moves[h].k))
                    shortlist.push_back({g,moves[h].k,-1,moves[h].reg,0,-INF});
            }else for(int h=i;h<j;h++)shortlist.push_back({g,moves[h].k,-1,moves[h].reg,0,-INF});
            i=j;
        }
        for(int j=0;j<B;j++){
            auto &b=job[j];
            for(int s=b.first;s<=b.last;s++)if(s!=current[G+j]){
                int block=-1;
                for(int k=0;k<B;k++)if(k!=j && job[k].z==b.z && (lib.span[k][current[G+k]]&lib.span[j][s])){
                    if(block!=-1){block=-2;break;}
                    block=G+k;
                }
                if(block==-2)continue;
                double reg=300.*min(b.dur,abs(current[G+j]-s));
                shortlist.push_back({G+j,s,block,reg,0,-INF});
            }
        }
        int n=shortlist.size(),m=cuts.size();
        vector<double> v(n*m),offset(m);
        for(int c=0;c<m;c++){
            auto &s=cuts[c];offset[c]=s.eval(current)-cost;
            for(int i=0;i<n;i++){
                auto &a=shortlist[i];
                double r=s.cost[a.g][a.k]-s.cost[a.g][current[a.g]];
                v[c*n+i]=r;
                if(r+offset[c]>a.lb)a.lb=r+offset[c],a.worst=c;
            }
        }
        // An improving pair has to beat all dispatch supports, including
        // the two most restrictive ones for each change alone.
        vector<int> order(m);iota(order.begin(),order.end(),0);
        sort(order.begin(),order.end(),[&](int a,int b){return offset[a]>offset[b];});
        auto active=&v[bestCut*n];
        for(int i=0;i<n;i++){
            if(i%32==0 && (left()<1.8 || pairs.size()>160000))break;
            auto& a=shortlist[i];
            if(active[i]>=-.004)continue;
            auto test=[&](int j){
                auto &b=shortlist[j];
                if(a.g==b.g || (b.block!=-1 && b.block!=a.g))return;
                if(active[j]+active[i]>-.01 || (active[i]==active[j]?i>j:active[i]>active[j]))return;
                if(a.lb+v[a.worst*n+j]>-.01 || b.lb+v[b.worst*n+i]>-.01)return;
                if(a.g>=G && b.g>=G && job[a.g-G].z==job[b.g-G].z &&
                    (lib.span[a.g-G][a.k] & lib.span[b.g-G][b.k]))return;
                double lb=-INF;
                for(int c:order){
                    double q=offset[c]+v[c*n+i]+v[c*n+j];
                    if(q>-.01)return;
                    lb=max(lb,q);
                }
                double reg=a.reg+b.reg;
                if(a.g<G && b.g<G){
                    auto old1=lib.units[a.g].opt[current[a.g]].bits;
                    auto old2=lib.units[b.g].opt[current[b.g]].bits;
                    auto new1=lib.units[a.g].opt[a.k].bits;
                    auto new2=lib.units[b.g].opt[b.k].bits;
                    int overlap=bitcount((old1^old2)&(old1^new1)&(old2^new2));
                    reg-=.41*overlap*min(gen[a.g].cap,gen[b.g].cap);
                }
                pairs.push_back({i,j,lb,.36*reg});
            };
            if(a.block!=-1){
                for(int j=0;j<n;j++)if(shortlist[j].g==a.block)test(j);
            }else{
                for(int j=0;j<n;j++)if(a.lb+v[a.worst*n+j]<-.01)test(j);
            }
        }
        if(tests%5==0 || elapsed()-start>.16)logmsg("Pairs n=%d viable=%d in %.3f",n,(int)pairs.size(),elapsed()-start);
    }
    void recutPairs(Support &p){
        if(!pairsBuilt)return;
        vector<double> v;v.reserve(shortlist.size());
        for(auto &a:shortlist)v.push_back(p.cost[a.g][a.k]-p.cost[a.g][current[a.g]]);
        double off=p.eval(current)-cost;
        erase_if(pairs,[&](auto &b){
            b.lb=max(b.lb,off+v[b.i]+v[b.j]);
            return b.lb>-.01;
        });
    }
    bool pairMove(){
        if(!pairsBuilt)enumeratePairs();
        if(pairs.empty())return false;
        auto p=*min_element(pairs.begin(),pairs.end(),[](auto a,auto b){return a.lb+a.reg<b.lb+b.reg;});
        auto &a=shortlist[p.i],&b=shortlist[p.j];
        State s=current;
        s[a.g]=a.k;s[b.g]=b.k;
        if(tests%100==0)logmsg("pair %d g%d/%d lb%.1f reg%.1f remain%zu",tests,a.g,b.g,p.lb,p.reg,pairs.size());
        if(!probe(s))return false;
        recutPairs(cuts.back());
        return true;
    }
    #include "multi.hpp"
    #include "walk.hpp"
    // Descend through single changes, complementary pairs, and triples.
    // Each accepted move starts a new neighborhood at the new incumbent.
    void run(double until){
        while(elapsed()<until && left()>2 && cuts.size()<1900){
            Move *best=nullptr;
            for(auto &m:moves)if(m.lb<-.01 && (!best||m.score()<best->score()))best=&m;
            if(!best){
                if(!pairPhase){
                    polish();
                    pairPhase=fastMode=true;
                    ec.set(lib.get(current));
                    if(!ec.compute())return;
                    fast.init(ec,true);
                }
                if(pairMove())continue;
                if(left()>4 && triangle())continue;
                break;
            }
            auto s=current;
            s[best->g]=best->k;
            if(tests%100==0)logmsg("probe %d g=%d k=%d lb%.1f reg%.1f",tests,best->g,best->k,best->lb,best->reg);
            if(!probe(s))break;
        }
        polish();
        fast.report();
        logmsg("Tests %d improved %d cost %.2f",tests,nimp,cost);
    }
};
