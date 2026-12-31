// Multi-decision neighborhoods. Included inside Search.
struct Action {
    int g,k;
    int block=-1;
    float reg=0;
    double lb=-INF;
    int worst=0;
};
struct Triple {
    int a,b,c;
    double lb,reg;
};
int triEpoch=0;
vector<Action> pool;
vector<Triple> triples;
bool triplesLive=false;
bool legal(const Action &a,const Action &b){
    if(a.g==b.g)return false;
    if(a.g>=G && b.g>=G && job[a.g-G].z==job[b.g-G].z &&
        (lib.span[a.g-G][a.k]&lib.span[b.g-G][b.k]))return false;
    return true;
}
void choosePool(){
    pool.clear();triples.clear();
    array<vector<int>,N> cand;
    for(int i=0;i<shortlist.size();i++)cand[shortlist[i].g].push_back(i);
    for(int g=0;g<N;g++){
        auto& opt=cand[g];if(opt.empty())continue;
        auto push=[&](int i){
            auto& m=shortlist[i];pool.push_back({m.g,m.k,m.block,(float)m.reg});
        };
        if(g>=G){
            int j=g-G;
            for(int i:opt){
                auto &m=shortlist[i];
                if(m.k%4==0 || (abs(m.k-current[g])<=2 && triEpoch%2==0) ||
                   m.k==job[j].first || m.k==job[j].last || rng()%18==0)push(i);
            }
            continue;
        }
        auto& u=gen[g];
        auto& units=lib.units[g];auto& p=units.opt[current[g]];
        auto& price=cuts[bestCut].cost[g];
        vector<pair<double,int>> ranked;
        for(int i:opt){
            auto& m=shortlist[i];
            auto &a=units.opt[m.k];
            double v=price[m.k]-price[current[g]];
            double key=min(m.lb+m.reg,v+.9*m.reg);
            if(triEpoch%3==1)key=min(m.lb+m.reg,v-.15*m.reg);
            if(a.nr<p.nr || a.bits==0 || a.bits==ones(T))key-=7000+.2*m.reg;
            if(u.initial && u.mint==12 && a.bits==ones(2))key-=10000;
            if(u.mint==24 && units.outage && (a.nr!=p.nr))key-=20000;
            if(!u.initial && a.nr==1 && p.nr==0){
                auto[s,e]=a.run[0];
                if(s>=60 && s<=72 && e>=88)key-=u.cap*80;
                if(s==64 && e==96)key-=u.cap*20;
            }
            if(triEpoch)key+=(int(rng()%1001)-500)*(.6+m.reg/500.);
            ranked.emplace_back(key,i);
        }
        int limit=u.mint==24?(units.outage?5:1):(u.mint==12?9:(p.nr?5:1));
        limit=min(limit,(int)opt.size());
        partial_sort(ranked.begin(),ranked.begin()+limit,ranked.end());
        for(int h=0;h<limit;h++)push(ranked[h].second);
    }
}
void generateTriples(){
    double t=elapsed();
    choosePool();
    triEpoch++;
    int n=pool.size(),m=cuts.size();
    vector<double> vals(n*m);
    vector<int> order(m);
    Vec off(m);
    for(int c=0;c<m;c++){
        auto& h=cuts[c];order[c]=c;
        off[c]=h.eval(current)-cost;
        for(int i=0;i<n;i++){
            auto &a=pool[i];auto &r=h.cost[a.g];
            double v=vals[c*n+i]=r[a.k]-r[current[a.g]];
            if(off[c]+v>a.lb)a.lb=off[c]+v,a.worst=c;
        }
    }
    sort(order.begin(),order.end(),[&](int a,int b){return off[a]>off[b];});
    vector<signed char> conflict(n*n);
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)conflict[i*n+j]=!legal(pool[i],pool[j]);
    vector<double> minVal(m);
    for(int c=0;c<m;c++)minVal[c]=*min_element(&vals[c*n],&vals[0]+(c+1)*n);
    auto v=&vals[0];
    double thr=-150.;
    auto price=v+bestCut*n;
    for(int i=0;i<n;i++){
        if(i%8==0 && (left()<2. || elapsed()-t>2. || triples.size()>100000))break;
        auto &a=pool[i];
        for(int j=i+1;j<n;j++){
            if(conflict[i*n+j])continue;
            auto&b=pool[j];
            int forced=a.block==b.g?-1:a.block;
            if(b.block>=0 && b.block!=a.g){
                if(forced>=0 && forced!=b.block)continue;
                forced=b.block;
            }
            int c1=a.worst,c2=b.worst;
            double v1=a.lb+v[c1*n+j],v2=b.lb+v[c2*n+i];
            if(v1+minVal[c1]>thr || v2+minVal[c2]>thr)continue;
            if(v2>v1)swap(v1,v2),swap(c1,c2);
            double *cc1=v+c1*n,*cc2=v+c2*n;
            double pv=price[i]+price[j];
            for(int k=j+1;k<n;k++){
                if(v1+cc1[k]>thr || pv+price[k]>thr || v2+cc2[k]>thr) continue;
                auto&d=pool[k];
                if(forced>=0 && d.g!=forced)continue;
                if(d.block>=0 && d.block!=a.g && d.block!=b.g)continue;
                if(conflict[i*n+k]||conflict[j*n+k])continue;
                int c3=d.worst;
                if(d.lb+v[c3*n+i]+v[c3*n+j]>thr)continue;
                double lb=-INF;
                for(int c:order){
                    auto u=v+c*n;
                    double val=off[c]+u[i]+u[j]+u[k];
                    lb=max(lb,val);
                    if(lb>thr)break;
                }
                if(lb<=thr)triples.push_back({i,j,k,lb,.18*(a.reg+b.reg+d.reg)});
            }
        }
    }
    triplesLive=true;
    logmsg("Triples n=%d viable=%zu %.3fs",n,triples.size(),elapsed()-t);
}
bool triangle(){
    if(!triplesLive)generateTriples();
    if(triples.empty())return false;
    auto m=*min_element(triples.begin(),triples.end(),[](auto a,auto b){return a.lb+a.reg<b.lb+b.reg;});
    auto s=current;
    for(int j:{m.a,m.b,m.c})s[pool[j].g]=pool[j].k;
    if(tests%150==0)logmsg("Triple %d score %.1f, %zu remain",tests,m.lb,triples.size());
    int old=nimp;
    if(!probe(s))return false;
    if(old!=nimp){triplesLive=false;return true;}
    auto &p=cuts.back();
    Vec v;
    for(auto&a:pool)v.push_back(p.cost[a.g][a.k]-p.cost[a.g][current[a.g]]);
    double off=p.eval(current)-cost;
    erase_if(triples,[&](auto &a){
        a.lb=max(a.lb,off+v[a.a]+v[a.b]+v[a.c]);
        return a.lb>-150.;
    });
    return true;
}
