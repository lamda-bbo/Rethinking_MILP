// Diversify after descent. Occasionally admit a cost increase to open up
// other switches. For a few moves disallow an immediate reversal.
array<int,N> hold{};
int steps=0;
bool smallMove(double threshold){
    Move *best=nullptr;
    for(auto&m:moves)if(m.lb<threshold && hold[m.g]<=steps &&
               (!best||m.score()<best->score()))best=&m;
    if(best){
        State s=current;
        s[best->g]=best->k;
        return probe(s);
    }
    if(!pairsBuilt)enumeratePairs();
    Pair* alt=nullptr;
    for(auto &r:pairs)if(r.lb<threshold &&
       hold[shortlist[r.i].g]<=steps && hold[shortlist[r.j].g]<=steps &&
       (!alt||r.lb+r.reg<alt->lb+alt->reg))alt=&r;
    if(!alt)return false;
    auto &a=shortlist[alt->i],&b=shortlist[alt->j];
    auto s=current;s[a.g]=a.k;s[b.g]=b.k;
    if(!probe(s))return false;
    recutPairs(cuts.back());
    return true;
}
double uniform(){return (rng()+.5)/4294967296.;}
struct Jump{
    int g,a,h,b;
    double score,delta;
};
bool jump(double cap,double until){
    if(!pairsBuilt)enumeratePairs();
    vector<Jump> candidates;
    bool preferJob=rng()%3==0;
    double scale=1200+3000*uniform();
    double mag=.6+.7*uniform();
    auto propose=[&](int g,int a,int h,int b,double lb,double reg){
        if(reg<250 || lb>cap)return;
        double temp=min(cap,scale+.7*reg);
        if(lb>temp)return;
        double score=(max(0.,lb)+300.+.16*reg)/(350+min(reg,15000.));
        if((g>=G || h>=G)==preferJob)score*=.48;
        score+=log(-log(uniform()))*.18*mag;
        candidates.push_back({g,a,h,b,score,temp});
    };
    for(auto&m:moves)if(hold[m.g]<=steps)propose(m.g,m.k,-1,-1,m.lb,m.reg);
    vector<int> order(cuts.size());iota(order.begin(),order.end(),0);
    Vec off;
    for(auto &p:cuts)off.push_back(p.eval(current)-cost);
    sort(order.begin(),order.end(),[&](int a,int b){return off[a]>off[b];});
    int n=shortlist.size();
    auto& active=cuts[bestCut].cost;
    for(int iter=0;iter<45000;iter++){
        auto&a=shortlist[rng()%n],&b=shortlist[rng()%n];
        if(a.g==b.g || hold[a.g]>steps || hold[b.g]>steps)continue;
        if((a.block!=-1 && a.block!=b.g) || (b.block!=-1 && b.block!=a.g))continue;
        if(a.g>=G && b.g>=G && job[a.g-G].z==job[b.g-G].z &&
             (lib.span[a.g-G][a.k]&lib.span[b.g-G][b.k]))continue;
        if(active[a.g][a.k]-active[a.g][current[a.g]]+active[b.g][b.k]-active[b.g][current[b.g]]>cap)continue;
        double lb=-INF;
        for(int i:order){
            auto& p=cuts[i].cost;
            lb=max(lb,off[i]+p[a.g][a.k]-p[a.g][current[a.g]]+p[b.g][b.k]-p[b.g][current[b.g]]);
            if(lb>cap)break;
        }
        propose(a.g,a.k,b.g,b.k,lb,a.reg+b.reg);
    }
    int ntry=min(45,(int)candidates.size());
    partial_sort(candidates.begin(),candidates.begin()+ntry,candidates.end(),
        [](auto&a,auto&b){return a.score<b.score;});
    int i0=nimp;
    for(int i=0;i<ntry && elapsed()<until && left()>2;i++){
        auto&a=candidates[i];
        auto s=current;s[a.g]=a.a;
        if(a.h>=0)s[a.h]=a.b;
        if(!probe(s,a.delta))return false;
        if(nimp>i0){
            hold[a.g]=steps+3+int(rng()%4);
            if(a.h>=0)hold[a.h]=steps+3+int(rng()%4);
            return true;
        }
    }
    return false;
}
bool refresh(const State& s){
    current=s;ec.set(lib.get(current));if(!ec.compute())return false;
    cost=ec.obj();bestCut=cuts.size();cuts.emplace_back().init(ec,lib,s);
    fast.init(ec);fastMode=true;
    reset();return true;
}
void trim(){
    if(cuts.size()<550)return;
    vector<int> ids(cuts.size());
    iota(ids.begin(),ids.end(),0);
    Vec score;
    for(auto &p:cuts)score.push_back((cost+10-p.eval(current))*(.12+uniform()));
    score[bestCut]=-1.e10;
    for(int k=0;k<75;k++)score[cuts.size()-1-k]=-1.e8;
    partial_sort(ids.begin(),ids.begin()+250,ids.end(),[&](int i,int j){return score[i]<score[j];});
    vector<Support> subset;
    for(int i=0;i<250;i++)subset.push_back(move(cuts[ids[i]]));
    cuts=move(subset);bestCut=0;
    reset();
}
void walk(double duration){
    double end=elapsed()+duration,best=cost;
    State bestState=current;
    int last=0,kicks=0,ntrials=0;
    if(!refresh(current))return;
    while(left()>2 && elapsed()<end){
        trim();
        int before=nimp;
        double cap=min(12000.,best+19000.-cost);
        if(ntrials<24 && smallMove(-50.)){
            ntrials++;
        }else if(cap>200 && jump(cap,end)){
            kicks++;
        }else{
            ++steps;
            if(steps-last>16 || cap<200){
                if(!refresh(bestState))break;
                hold.fill(0);last=steps;
            }
            ntrials=0;continue;
        }
        if(before!=nimp){
            steps++;ntrials=0;
            if(cost<best-.01 && ec.slackSum()<1.e-6){
                best=cost;bestState=current;last=steps;
                if(best<bestCost-200)polish();
            }
            if(steps-last>32){
                if(!refresh(bestState))break;
                last=steps;hold.fill(0);
            }
        }
    }
    if(current!=bestState && left()>1)refresh(bestState);
    polish();
    fast.report();
    logmsg("Walk %d trials, %d steps %d jumps, best %.2f",tests,steps,kicks,best);
}
