#pragma once
#include "plan.hpp"

// Enumerate feasible job orders and whole-hour starts within a line.
// Later changes in the full model can be as small as one quarter-hour.
struct Line{
    array<int,4> jobs{};
    struct Assignment{
        array<int,4> start;
        array<double,HH> load{};
        int operator[](int i)const{return start[i];}
    };
    vector<Assignment> sched;
    void build(int z){
        int n=0;
        for(int j=0;j<B;j++)if(job[j].z==z)jobs[n++]=j;
        auto fillLine=[&](auto&&self,Assignment a,int i,unsigned mask)->void{
            if(i==n){sched.push_back(a);return;}
            auto &b=job[jobs[i]];
            for(int t=b.first;t<=b.last;t+=4){
                unsigned m=((1u<<(b.dur/4))-1)<<(t/4);
                if(m&mask)continue;
                auto next=a;
                next.start[i]=t;
                for(int h=t;h<t+b.dur;h+=4)next.load[h/4]=b.load[t][h];
                self(self,next,i+1,mask|m);
            }
        };
        fillLine(fillLine,Assignment{},0,0);
    }
};
using FactoryPlan=Zones<int>;
struct WorkPlan {
    Zones<Line> line;
    struct Cut{
        Zones<Vec> val;
        double intercept;
        double eval(const FactoryPlan& s)const{
            double p=intercept;
            for(int z=0;z<Z;z++)p+=val[z][s[z]];
            return p;
        }
    };
    vector<Cut> cuts;
    struct Candidate{
        int z,i;double lb,dist;
    };
    Plan lp;
    FactoryPlan current{};
    double cost=INF;
    mt19937 rnd{8124};
    int evals=0,variant=0;
    bool failed=false;
    Batch batch(FactoryPlan s)const{
        Batch b;
        for(int z=0;z<Z;z++)for(int i=0;i<4;i++)b[line[z].jobs[i]]=line[z].sched[s[z]][i];
        return b;
    }
    bool seed(FactoryPlan &plan,double bias){
        Plan p;p.create(true,bias);
        plan.fill(-1);
        for(int k=0;k<Z;k++){
            if(!p.run())return false;
            double shake=variant%3==1?.16:(variant%3==2?.44:.24);
            int zone=-1,pick=-1;
            double best=-INF;
            auto &a=p.x();
            for(int z=0;z<Z;z++)if(plan[z]==-1){
                auto &l=line[z];
                double bonus=variant?shake*(double(rnd()%10000)/1500.-3.):0;
                for(int j=0;j<l.sched.size();j++){
                    double score=0;
                    for(int i=0;i<4;i++)score+=a[p.startCol[l.jobs[i]][l.sched[j][i]]];
                    if(variant)score+=bonus+shake*double(rnd()%1000)/1000.;
                    if(score>best)zone=z,pick=j,best=score;
                }
            }
            if(zone<0)return false;
            plan[zone]=pick;
            for(int i=0;i<4;i++)p.fix(p.startCol[line[zone].jobs[i]][line[zone].sched[pick][i]],1);
        }
        return true;
    }
    // A lower support of the pooled dispatch cost as a function of job
    // load. Its value on a new timetable is a sum over production lines.
    void support(const FactoryPlan& s){
        auto& cut=cuts.emplace_back();
        auto price=[&](int i){return lp.pi()[i];};
        cut.intercept=0;
        for(int z=0;z<Z;z++){
            auto& l=line[z];
            auto& c=cut.val[z];
            c.resize(l.sched.size());
            array<Day<double>,4> cum;
            for(int i=0;i<4;i++){
                auto& b=job[l.jobs[i]];
                for(int start=b.first;start<=b.last;start+=4){
                    double p=0.;
                    for(int t=start;t<start+b.dur;t+=4){
                        int h=t/4;
                        p+=(price(lp.balance[z][h])+b.upRate*price(lp.ups[h])+b.downRate*price(lp.dns[h]))*b.load[start][t];
                    }
                    cum[i][start]=p;
                }
            }
            for(int j=0;j<l.sched.size();j++){
                double v=0;
                for(int i=0;i<4;i++)v+=cum[i][l.sched[j][i]];
                c[j]=v;
            }
        }
        cut.intercept=lp.obj()-cut.eval(s);
    }
    bool probe(const FactoryPlan& s){
        evals++;
        if(!lp.set(batch(s))){failed=true;return false;}
        support(s);
        if(lp.obj()<cost-.01){
            cost=lp.obj();current=s;
            return true;
        }
        return false;
    }
    vector<Candidate> choices;
    void update(int h){
        auto &c=cuts[h];double d=c.eval(current)-cost;
        for(auto&a:choices)a.lb=max(a.lb,d+c.val[a.z][a.i]-c.val[a.z][current[a.z]]);
    }
    void reset(){
        choices.clear();
        for(int z=0;z<Z;z++){
            auto& l=line[z];auto&a=l.sched[current[z]];
            for(int i=0;i<l.sched.size();i++)if(i!=current[z]){
                double vol=0;
                for(int h=0;h<HH;h++)vol+=abs(a.load[h]-l.sched[i].load[h]);
                choices.push_back({z,i,-INF,.30*vol});
            }
        }
        for(int j=0;j<cuts.size();j++)update(j);
    }
    struct Couple{
        int a,b;
        double lb,reg;
        double key()const{return lb+reg;}
    };
    vector<Couple> couples;
    void pairs(){
        couples.clear();
        int m=cuts.size(),n=choices.size();
        vector<double> v(m*n),off(m);vector<int>worst(n);
        for(int j=0;j<m;j++){
            auto &c=cuts[j];
            off[j]=c.eval(current)-cost;
            for(int i=0;i<n;i++){
                auto &a=choices[i];
                double d=v[j*n+i]=c.val[a.z][a.i]-c.val[a.z][current[a.z]];
                if(d+off[j]>a.lb-.01)worst[i]=j;
            }
        }
        vector<int> order(m);iota(order.begin(),order.end(),0);
        sort(order.begin(),order.end(),[&](int a,int b){return off[a]>off[b];});
        auto active=&v[order[0]*n];
        for(int i=0;i<n;i++){
            auto& a=choices[i];
            if(active[i]>=0)continue;
            auto& l=line[a.z].sched;
            auto* w=&v[worst[i]*n];
            for(int j=0;j<n;j++)if(w[j]+a.lb<-1. && active[i]+active[j]<-1. && (active[j]>active[i] || (active[j]==active[i] && j>i))){
                auto &b=choices[j];if(b.z==a.z || b.lb+v[worst[j]*n+i]>=-1.)continue;
                double x=-INF;
                for(int c:order){
                    x=max(x,off[c]+v[c*n+i]+v[c*n+j]);
                    if(x>=-1.)break;
                }
                if(x>=-1.)continue;
                auto &r=line[b.z].sched;
                double vol=0;
                for(int h=0;h<HH;h++)vol+=abs(l[a.i].load[h]-l[current[a.z]].load[h]+r[b.i].load[h]-r[current[b.z]].load[h]);
                couples.push_back({i,j,x,.18*vol+.18*(a.dist+b.dist)});
            }
        }
    }
    bool solve(double duration,double bias=.35,int attempt=0){
        variant=attempt;if(attempt)rnd.seed(9872+attempt*71);
        double t=elapsed();
        FactoryPlan s;
        for(int z=0;z<Z;z++)line[z].build(z);
        if(!seed(s,bias))return false;
        lp.create(false,bias);
        if(!probe(s))return false;
        reset();
        logmsg("Hour plan initial %.2f %zu alternatives",cost,choices.size());
        bool paired=false;
        while(left()>5 && elapsed()<t+duration && cuts.size()<300){
            int best=-1;double score=INF;
            for(int i=0;i<choices.size();i++){
                auto &a=choices[i];double v=a.lb+a.dist;
                if(a.lb<-.1 && v<score)score=v,best=i;
            }
            s=current;
            if(best>=0){
                s[choices[best].z]=choices[best].i;
            }else{
                if(!paired){pairs();paired=true;}
                if(couples.empty())break;
                auto m=*min_element(couples.begin(),couples.end(),[](auto a,auto b){return a.key()<b.key();});
                auto &a=choices[m.a],&b=choices[m.b];
                s[a.z]=a.i;s[b.z]=b.i;
            }
            if(probe(s)){
                reset();paired=false;
                logmsg("Hour iter %d %.2f",evals,cost);
            }else if(failed)break;
            else if(!paired)update(cuts.size()-1);
            else{
                auto &c=cuts.back();double d=c.eval(current)-cost;
                erase_if(couples,[&](auto &p){
                    auto &a=choices[p.a],&b=choices[p.b];
                    p.lb=max(p.lb,d+c.val[a.z][a.i]-c.val[a.z][current[a.z]]+c.val[b.z][b.i]-c.val[b.z][current[b.z]]);
                    return p.lb>=-1.;
                });
            }
        }
        logmsg("Hour plan %.2f, LPs %d, %.3fs",cost,evals,elapsed()-t);
        return true;
    }
};
