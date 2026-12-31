// Solver for the named 96-period zonal SCUC model.
//
// WorkPlan selects job starts in an hourly approximation. Starter uses a
// quarter-hour commitment relaxation and projects it into unit schedules.
// Search changes the schedules and repeatedly reoptimizes dispatch. A
// separate dive and a tabu walk diversify the solution pool, and Finish
// branches on battery conflicts using the best complete commitment.
// Every incumbent is reconstructed in the input variable space and checked
// against the original MPS, including the redundant reach and floor rows.

#include "search.hpp"
#include "jobs.hpp"
#include "polish.hpp"
#include "round.hpp"

string outPath;
double bestCost=INF;
Decisions bestDecision;
// Backup for a failed reconstruction before we have any incumbent.
// Eliminate integer columns at their selected values and redispatch
// the continuous variables with all original coefficients and bounds.
bool redispatch(Vec& values){
    static int tries=0;
    if(left()<20. || tries>=2)return false;
    LP problem;
    vector<int> col(values.size(),-1);
    for(int j=0;j<values.size();j++){
        auto& c=mps.cols[j];
        if(c.integer){
            if(values[j]!=round(values[j]) || values[j]<c.lo || values[j]>c.hi)return false;
        }else if(c.lo==c.hi)values[j]=c.lo;
        else col[j]=problem.var(c.cost,c.hi,c.lo);
    }
    for(auto& r:mps.rows){
        Aff a;
        for(auto [j,v]:r.a){
            if(col[j]<0)a.c+=values[j]*v;
            else a.term(col[j],v);
        }
        if(a.empty()){
            if(a.c<r.lo-1.e-7 || a.c>r.hi+1.e-7)return false;
        }else problem.row(move(a),r.lo,r.hi);
    }
    ++tries;
    problem.build();
    problem.hs.setOptionValue("time_limit",min(16.,left()-2.));
    problem.hs.run();
    if(problem.hs.getModelStatus()!=HighsModelStatus::kOptimal)return false;
    for(int j=0;j<values.size();j++)if(col[j]>=0)values[j]=problem.x()[col[j]];
    return true;
}

void save(Dispatch &d){
    if(d.obj()>bestCost+1.e-3 || d.slackSum()>1.e-6)return;
    Vec sol=d.reconstruct();
    double cost=mps.check(sol);
    if(cost==INF && bestCost==INF && redispatch(sol))cost=mps.check(sol);
    if(cost<bestCost && mps.write(sol,outPath)){
        bestCost=cost;
        bestDecision=d.dec;
        logmsg("Saved %.2f",bestCost);
    }
}
void coal(Decisions &d){
    for(int g=0;g<G;g++){
        auto& u=gen[g];
        if(u.mint!=24)continue;
        int state=u.initial;
        for(int t=0;t<T;t++){
            if(u.fixed[t]>=0)state=u.fixed[t];else if(!state)state=-1;
            d.on[g][t]=state;
        }
    }
}
// Project the fractional job starts onto a feasible timetable of one line.
struct Combo {Batch value; double score=-INF;};
Combo roundZone(int z, Dispatch &d){
    vector<int> jobs;
    for(int j=0;j<B;j++)if(job[j].z==z)jobs.push_back(j);
    Combo best;
    Batch cur=d.dec.start;
    auto rec=[&](auto&& self,int i,int done,double score)->void{
        if(i==jobs.size()){if(score>best.score)best={cur,score};return;}
        int j=jobs[i];auto& b=job[j];
        for(int s=max(done,b.first);s<=b.last;s++){
            if(d.batch[j][s]<0)continue;
            cur[j]=s;self(self,i+1,s+b.dur,score+d.x()[d.batch[j][s]]);
        }
    };
    rec(rec,0,0,0);
    return best;
}
bool pickJobs(Dispatch &d){
    if(!d.solve())return false;
    logmsg("Grouped %.2f slack %g",d.obj(),d.slackSum());
    array<bool,Z> fixed{};
    for(int k=0;k<Z;k++){
        Combo best;int zone=-1;
        for(int z=0;z<Z;z++)if(!fixed[z]){
            auto a=roundZone(z,d);
            if(a.score>best.score)best=a,zone=z;
        }
        if(zone==-1)return false;
        d.dec.start=best.value;fixed[zone]=true;
        for(int j=0;j<B;j++)if(job[j].z==zone){
            d.fix(d.batch[j][best.value[j]],1);
        }
        if(!d.solve())return false;
        logmsg("Zone %d score %.3f cost %.2f slack %.2f",zone,best.score,d.obj(),d.slackSum());
    }
    return true;
}
struct Choice{int g;Day<int> on;double error;};
Choice nearest(Dispatch &d,int g,double target){
    auto&a=d.us[d.cluster[g]];auto &u=gen[g];
    Day<int> on{};
    // An interval DP whose state is the last switch.  New entries pay a
    // small distance to fractional start/stop decisions as well.
    double dp[T+1][2];int from[T+1][2];
    for(int i=0;i<=T;i++)for(int s=0;s<2;s++)dp[i][s]=INF;
    dp[0][u.initial]=0;
    auto& x=d.x();
    for(int i=0;i<T;i++)for(int p=0;p<2;p++)if(dp[i][p]<INF){
        double val=dp[i][p];
        for(int j=i;j<=T;j++){
            if(j==T){
                if(val<dp[T][p])dp[T][p]=val,from[T][p]=i;
                continue;
            }
            auto &tr=p?a.w[j]:a.v[j];
            if((i==0||j-i>=(p?u.mint:u.mind)) && (!tr.empty()||tr.c)){
                double v=val+.7*(1-2*tr.eval(x));
                if(v<dp[j][1-p])dp[j][1-p]=v,from[j][1-p]=i;
            }
            if(a.on[j].empty() && p!=a.on[j].c)break;
            double v=a.on[j].eval(x);
            val+=p?target-v:0;
        }
    }
    int s=dp[T][1]<dp[T][0];
    if(!isfinite(dp[T][s]))throw runtime_error("no reachable commitment");
    for(int j=T;j;){
        int i=from[j][j==T?s:1-s];
        fill(on.begin()+i,on.begin()+j,s);
        s=1-s;j=i;
    }
    double err=0;
    for(int t=0;t<T;t++)err+=abs(a.on[t].eval(x)-on[t]);
    return {g,on,err};
}
void fixUnit(Dispatch &d,const Choice& opt){
    auto &u=d.us[d.cluster[opt.g]];
    int prev=u.unit.initial;
    for(int t=0;t<T;t++){
        int s=opt.on[t];
        d.fix(u.on[t],s);d.fix(u.v[t],s>prev);d.fix(u.w[t],s<prev);prev=s;
    }
    d.dec.on[opt.g]=opt.on;
}
bool dive(Dispatch &d){
    if(!d.solve())return false;
    logmsg("Start diving cost %.2f slack %.2f",d.obj(),d.slackSum());
    while(true){
        vector<Choice> opt;
        for(int g=0;g<G;g++){
            if(find(d.dec.on[g].begin(),d.dec.on[g].end(),-1)==d.dec.on[g].end())continue;
            auto c=nearest(d,g,.35);
            opt.push_back(c);
        }
        if(opt.empty())break;
        sort(opt.begin(),opt.end(),[](const Choice& a,const Choice& b){return a.error<b.error;});
        int n=0;
        for(auto &c:opt){
            if(n && c.error>.0001 && (n*3>=opt.size() || c.error>1.))break;
            fixUnit(d,c);
            n++;
        }
        if(!d.solve())return false;
        logmsg("Fixed %d/%zu (err %.3f) cost %.3f slack %.3f",n,opt.size(),opt[n-1].error,d.obj(),d.slackSum());
    }
    d.setBattery();
    if(!d.solve())return false;
    logmsg("Batteries cost %.2f slack %.3f",d.obj(),d.slackSum());
    if(d.slackSum()<1.e-6)save(d);
    return true;
}
// If rounding leaves a shortfall, schedule an unused fast unit before
// the deficit and reoptimize dispatch and battery modes.
void repair(Dispatch &old,Decisions* ret=nullptr){
    Dispatch *d=&old;
    unique_ptr<Dispatch> tmp;
    for(int rep=0;rep<15 && left()>4;rep++){
        if(d->slackSum()<1.e-6){if(ret)*ret=d->dec;save(*d);return;}
        int first=T,last=0;
        double peak=0;
        for(int t=0;t<T;t++){
            double cap=0;
            for(int z=0;z<Z;z++)cap+=d->x()[d->artificial[(2*Z+2)*t+z*2]];
            cap+=d->x()[d->artificial[(2*Z+2)*t+2*Z]];
            if(cap>1.e-7 && (t<=last+15 || first>=T)){
                first=min(t,first);last=t;peak=max(peak,cap*(t==0?2.6:t==1?1.5:1));
            }
        }
        if(first==T)return;
        Decisions next=d->dec;
        int gbest=-1;double sc=-INF;
        for(int g=0;g<G;g++){
            auto&u=gen[g];
            if(u.initial || u.mint>12)continue;
            if(count(next.on[g].begin(),next.on[g].end(),1))continue;
            double val=0;
            for(int t=first;t<=last;t++)val+=d->pi()[d->balance[u.z][t]]+d->pi()[d->upRow[t]]*.15;
            double size=u.cap/(max(50.,peak*1.1));
            val=(val+50.)*min(size,1.)/(.35+size*.65)*(1+(last-first>5?.25:-.20)*(u.mint>4));
            if(val>sc)sc=val,gbest=g;
        }
        if(gbest==-1)return;
        auto& u=gen[gbest];
        int s=max(0,first-3),e=min(T,max(s+u.mint,last+5));
        fill(next.on[gbest].begin()+s,next.on[gbest].begin()+e,1);
        for(auto &a:next.mode)a.fill(2);
        logmsg("Repair using gen %d, capacity %.0f in [%d,%d)",gbest,u.cap,s,e);
        tmp=make_unique<Dispatch>();d=tmp.get();
        d->create(next);
        if(!d->solve())return;
        d->setBattery();
        if(!d->solve())return;
        logmsg("Repair cost %.2f slack %.5f",d->obj(),d->slackSum());
    }
}
// Fallback using the full set of quarter-hour job starts.
void baseline(){
    Decisions dec;
    coal(dec);
    {
        Dispatch d;
        d.create(dec,true);
        if(!pickJobs(d))return;
        dec=d.dec;
        for(auto &a:d.us){
            if(a.unit.mint==24){
                int g=a.members[0];
                if(dec.on[g].back()<0){
                    double v=a.on.back().eval(d.x());
                    logmsg("Outage g=%d restart %.3f",g,v);
                    if(v<1.e-6 || v>1-1.e-6)for(int &i:dec.on[g])if(i<0)i=v>.5;
                }
                continue;
            }
            double lo=1,hi=0;
            for(auto &v:a.on){lo=min(lo,v.eval(d.x()));hi=max(hi,v.eval(d.x()));}
            for(int g:a.members){
                if(hi<1.e-6)dec.on[g].fill(0);
                else if(lo>1-1.e-6)dec.on[g].fill(1);
            }
        }
    }
    Dispatch d;
    d.create(dec);
    if(dive(d) && d.slackSum()>1.e-6)repair(d);
}

bool direct(const Batch& plan, Decisions &out){
    Decisions d;
    d.start=plan;
    coal(d);
    for(int g=0;g<G;g++)if(gen[g].mint==4)d.on[g].fill(0);
    Dispatch lp;
    lp.create(d);
    if(!dive(lp))return false;
    out=lp.dec;
    if(lp.slackSum()>1.e-6)repair(lp,&out);
    return true;
}


// Generate several integer schedules with different weights on the
// system and zonal capacity targets. Evaluate each in the unpooled LP.
struct Starter{
    vector<pair<double,Decisions>> candidates;
    bool project(Batch plan,int seed,int count){
        Decisions d;
        d.start=plan;
        coal(d);
        Dispatch lp;
        lp.create(d,true);
        if(!lp.solve())return false;
        logmsg("Grouped %.2f slack %.5f",lp.obj(),lp.slackSum());
        Projection pr;
        pr.setup(lp);
        auto scan=make_unique<Economic>();
        for(int i=0;i<count && left()>2;i++){
            d=pr.generate(lp,i+seed);
            if(!i)scan->make(d);else scan->set(d);
            if(!scan->compute())return !candidates.empty();
            double slack=scan->slackSum();
            double score=scan->obj()-(5000.-125.)*slack;
            logmsg("Projection %d value %.2f raw %.2f shortage %.3f weight %.2f %.2f",i,score,scan->obj()-5000.*slack,slack,pr.gpen,pr.lpen);
            candidates.emplace_back(score,d);
            if(scan->obj()<bestCost-.01 && slack<1.e-6){
                if(!scan->roundStorage())break;
                save(*scan);
            }else if(bestCost==INF && i==0){
                if(!scan->roundStorage())break;
                repair(*scan);
            }
        }
        sort(candidates.begin(),candidates.end(),[](const auto&a,const auto&b){return a.first<b.first;});
        return candidates.size();
    }
};


void improve(const Decisions& d,double duration){
    if(left()<2)return;
    auto search=make_unique<Search>();
    if(search->init(d))search->run(elapsed()+duration);
}
void runPhase(int k,Batch&initial){
    logmsg("Round %d",k);
    Starter start;
    double bias=k%4==0?.35:(k%4==1?.93:(k%4==2?.05:.55));
    {
        WorkPlan p;
        if(p.solve(k?8.:9.,bias,k)){
            auto b=p.batch(p.current);
            if(k==0)initial=b;
            start.project(b,11*k,k?8:12);
        }
    }
    if(bestCost==INF && !k)baseline();
    if(start.candidates.size())improve(start.candidates.front().second,30.);
    else if(bestCost<INF)improve(bestDecision,18.);
    logmsg("RoundEnd %d best %.2f",k,bestCost);
}
int main(int argc,char**argv){
    if(argc<3)return 1;
    outPath=argv[2];
    mps.read(argv[1]);init();initGrids();
    Batch initial;
    initial.fill(-1);
    for(int k=0;k<4 && (left()>64 || (k==0 || bestCost==INF));k++){
        if(left()<4)break;
        try{runPhase(k,initial);}
        catch(const exception& e){logmsg("Scheduling pass failed %s",e.what());}
    }
    if(initial[0]>=0 && (left()>92 || bestCost==INF)){
        try{
            Decisions d;
            logmsg("Separate generators");
            if(direct(initial,d))improve(d,32.);
            logmsg("Separate best %.3f",bestCost);
        }catch(const exception& e){logmsg("Individual dispatch error %s",e.what());}
    }
    if(bestCost==INF && left()>4){
        try{baseline();}
        catch(const exception& e){logmsg("Baseline error %s",e.what());}
    }
    if(bestCost<INF && left()>15){
        try{
            logmsg("Diversifying at %.2f",bestCost);
            auto local=make_unique<Search>();
            if(local->init(bestDecision))local->walk(left()-10.);
        }catch(const exception& e){logmsg("Walk error %s",e.what());}
    }
    if(bestCost<INF && left()>2.4){
        auto close=make_unique<Finish>();
        try{close->runFinal(bestDecision,left()-1.8);}
        catch(const exception& e){logmsg("Final dispatch error %s",e.what());}
    }
    logmsg("Finished best %.5f",bestCost);
    return 0;
}
