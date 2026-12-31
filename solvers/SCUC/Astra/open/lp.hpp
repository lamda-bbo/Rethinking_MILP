#pragma once
#include "model.hpp"

// Linear expression in sparse coordinate form
struct Aff : Terms {
    double c=0;
    Aff()=default;
    Aff(double k):c(k){}
    Aff& term(int j,double a=1) {if(a!=0) emplace_back(j,a);return *this;}
    Aff& add(const Aff &x,double a=1){
        c+=a*x.c;
        for(auto [j,d]:x)term(j,a*d);
        return *this;
    }
    double eval(const Vec &x)const{
        double v=c;for(auto [j,a]:*this)v+=a*x[j];
        return v;
    }
    void normalize(){
        if(size()<2)return;
        sort(begin(),end());
        int n=0;
        for(auto [j,a]:*this){
            if(n && at(n-1).first==j)at(n-1).second+=a;
            else at(n++)={j,a};
        }
        resize(n);
        erase_if(*this,[](auto &p){return abs(p.second)<1.e-12;});
    }
};
struct LP {
    HighsLp lp;
    Highs hs;
    bool built=false;

    int nrun=0;
    int var(double cost=0,double ub=INF,double lb=0){
        lp.col_cost_.push_back(cost); lp.col_lower_.push_back(lb);lp.col_upper_.push_back(ub);
        return lp.num_col_++;
    }
    Aff variable(double cost=0,double ub=INF,double lb=0){
        if(ub==lb){lp.offset_+=cost*ub;return Aff(lb);}
        return Aff().term(var(cost,ub,lb));
    }
    void cost(const Aff &a,double weight){
        lp.offset_+=weight*a.c;
        for(auto [j,v]:a)lp.col_cost_[j]+=v*weight;
    }
    int row(Aff e,double lo,double hi){
        e.normalize();
        if(e.empty()){
            if(e.c<lo-1.e-7 || e.c>hi+1.e-7)throw runtime_error("infeasible fixed row");
            return -1;
        }
        lo-=e.c;hi-=e.c;
        if(built){
            vector<int> ix;Vec val;
            for(auto [j,a]:e){ix.push_back(j);val.push_back(a);}
            hs.addRow(lo,hi,val.size(),ix.data(),val.data());return hs.getNumRow()-1;
        }
        auto &m=lp.a_matrix_;
        lp.row_lower_.push_back(lo); lp.row_upper_.push_back(hi);
        for(auto [j,a]:e){
            m.index_.push_back(j);m.value_.push_back(a);
        }
        m.start_.push_back(m.index_.size());
        return lp.num_row_++;
    }
    int le(Aff a,double hi=0){return row(move(a),-INF,hi);}
    int ge(Aff a,double lo=0){return row(move(a),lo,INF);}
    int eq(Aff a,double b=0){return row(move(a),b,b);}
    void build(){
        lp.a_matrix_.format_=MatrixFormat::kRowwise;
        lp.a_matrix_.num_col_=lp.num_col_;lp.a_matrix_.num_row_=lp.num_row_;
        hs.setOptionValue("output_flag",false);
        hs.setOptionValue("threads",1);
        hs.setOptionValue("primal_feasibility_tolerance",1.e-8);
        hs.setOptionValue("dual_feasibility_tolerance",1.e-7);
        hs.setOptionValue("solver","simplex");
        hs.setOptionValue("simplex_dual_edge_weight_strategy",2);
        if(hs.passModel(move(lp))!=HighsStatus::kOk)throw runtime_error("model import failed");
        built=true;
    }
    void bounds(int j,double lo,double hi){hs.changeColBounds(j,lo,hi);}
    void fix(int j,double x){hs.changeColBounds(j,x,x);}
    void fix(const Aff &a,double x){
        if(a.empty()){
            if(abs(a.c-x)>1.e-6)throw runtime_error("invalid fixing");
        }else if(a.size()==1)fix(a.front().first,(x-a.c)/a.front().second);
        else eq(a,x);
    }
    const Vec& x() const{return hs.getSolution().col_value;}
    const Vec& pi() const{return hs.getSolution().row_dual;}
    double obj() const{return hs.getObjectiveValue();}
    bool run(){
        if(left()<0.8)return false;
        if(!built)build();
        hs.setOptionValue("time_limit",hs.getRunTime()+max(.01,left()-.75));
        double t=elapsed();
        ++nrun;
        if(nrun==2)hs.setOptionValue("simplex_dual_edge_weight_strategy",1);
        hs.run();
        bool ok=hs.getModelStatus()==HighsModelStatus::kOptimal;
        if(!ok || elapsed()-t>.6)
            logmsg("LP %d  %dx%d  it=%lld  %.3fs  %s %.3f",nrun,(int)hs.getNumRow(),(int)hs.getNumCol(),
                (long long)hs.getInfo().simplex_iteration_count,elapsed()-t,hs.modelStatusToString(hs.getModelStatus()).c_str(),obj());
        return ok;
    }
};
using Batch=array<int,B>;
using Thermal=array<Day<int>,G>;
using Modes=Zones<Day<int>>;  // -1 discharge, 0 idle, 1 charge, 2 free
const double PENALTY=1000.;
struct Decisions {
    Batch start;
    Thermal on;
    Modes mode;
    Decisions(){
        start.fill(-1);
        for(int g=0;g<G;g++)on[g]=gen[g].fixed;
        for(auto& a:mode)a.fill(2);
    }
};
struct ThermalVars {
    Day<Aff> on,v,w,x;
    Unit unit;
    vector<int> members;
};
struct BatteryVars {
    int ch,dis,soc,up,dn,relief,less;
};
struct Dispatch: LP {
    Zones<Day<int>> balance,curt,theta;
    Day<int> upRow,dnRow;
    Zones<Day<BatteryVars>> battery;
    Zones<Day<Aff>> power;
    Day<Aff> up,dn;
    array<Day<int>,B> batch;
    vector<ThermalVars> us;
    array<int,G> cluster;
    vector<int> artificial;
    vector<Day<bool>> secured;
    Decisions dec;
    int slack(double scale=1){
        int j=var(scale*PENALTY);
        artificial.push_back(j);return j;
    }
    double slackSum()const{
        double r=0;
        for(int j:artificial)r+=x()[j];
        return r;
    }
    void batches(){
        Zones<Day<Aff>> used;
        for(int j=0;j<B;j++){
            auto &b=job[j];
            Aff choose;
            batch[j].fill(-1);
            for(int s=b.first;s<=b.last;s++){
                if(b.col[s]<0 || (dec.start[j]!=-1 && dec.start[j]!=s))continue;
                int k=batch[j][s]=var(0,1,dec.start[j]==s?1:0);
                choose.term(k);
                for(int t=s;t<s+b.dur;t++){
                    used[b.z][t].term(k);
                    power[b.z][t].term(k,-b.load[s][t]);
                    up[t].term(k,mps.row("reserve_req",t).coeff(b.col[s]));
                    dn[t].term(k,mps.row("down_req",t).coeff(b.col[s]));
                }
            }
            eq(choose,1);
        }
        for(auto& r:used)for(auto& a:r)if(a.size()>1)le(move(a),1);
    }
    void batteries(){
        for(int z=0;z<Z;z++){
            for(int t=0;t<T;t++){
                auto& b=battery[z][t];int mode=dec.mode[z][t];
                b.ch=var(.25,(mode==1||mode==2)?batMax:0);
                b.dis=var(.25,(mode==-1||mode==2)?batMax:0);
                b.soc=var(0,batCap,t==T-1?batCap*.5:0);
                Aff a;
                a.term(b.soc).term(b.ch,-effIn[z]).term(b.dis,effOut[z]);
                if(t>0)a.term(battery[z][t-1].soc,-1);
                eq(a,t==0?batCap*.5:0);
                power[z][t].term(b.ch,-1).term(b.dis);
                b.up=var(0,mode==1?0:batMax);
                b.dn=var(0,mode==-1?0:batMax);
                b.relief=var(0,mode==1||mode==2?batMax:0);
                b.less=var(0,mode==-1||mode==2?batMax:0);
                Aff e;
                if(mode==2)e.term(b.ch).term(b.dis);
                else if(mode==-1)e.term(b.dis);
                else if(mode==1)e.term(b.ch);
                le(Aff(e).term(b.up),batMax);
                le(Aff(e).term(b.dn),batMax);
                le(Aff().term(b.relief).term(b.ch,-1));
                le(Aff().term(b.less).term(b.dis,-1));
                le(Aff().term(b.up,effOut[z]).term(b.relief,effIn[z]).term(b.soc,-1));
                le(Aff().term(b.dn,effIn[z]).term(b.less,effOut[z]).term(b.soc),batCap);
                up[t].term(b.up).term(b.relief);
                dn[t].term(b.dn).term(b.less);
            }
        }
    }
    Aff flow(int l,int t){
        auto &b=net.line[l];
        return Aff().term(theta[b.u][t],b.gain).term(theta[b.v][t],-b.gain);
    }
    void secure(int k,int t){
        auto &v=net.security[k];
        Aff a;
        for(int l=0;l<L;l++)if(v[l]!=0)a.add(flow(l,t),v[l]);
        row(move(a),-1000,1000);
        secured[k][t]=true;
    }
    void network(){
        secured.resize(net.security.size());
        for(int t=0;t<T;t++){
            for(int z=0;z<Z;z++)theta[z][t]=var(0,z?3141.592653589793:0,z?-3141.592653589793:0);
            for(int l=0;l<L;l++){
                auto& b=net.line[l];auto f=flow(l,t);
                power[b.u][t].add(f,-1);
                power[b.v][t].add(f);
                secure(l,t);
            }
            for(int z=0;z<Z;z++){
                auto& p=power[z][t];
                curt[z][t]=var(curtCost,curtMax[z][t]);
                p.term(curt[z][t],-1).term(slack()).term(slack(),-1);
                balance[z][t]=eq(move(p),demand[z][t]-hydro[z][t]);
            }
            upRow[t]=ge(up[t].term(slack()),reqUp[t]);
            dnRow[t]=ge(dn[t].term(slack()),reqDn[t]);
        }
    }
    // Separate all N-1 constraints against each trial dispatch.
    bool solve(){
        while(run()){
            vector<pair<int,int>> todo;
            for(int t=0;t<T;t++){
                double f[L];
                for(int l=0;l<L;l++)f[l]=flow(l,t).eval(x());
                for(int k=L;k<net.security.size();k++)if(!secured[k][t]){
                    double v=inner_product(f,f+L,net.security[k].begin(),0.);
                    if(abs(v)>1000+1.e-7)todo.emplace_back(k,t);
                }
            }
            if(todo.empty())return true;
            for(auto [k,t]:todo)secure(k,t);
        }
        return false;
    }
    void group(bool aggregate){
        us.reserve(G);
        map<tuple<int,int,int,int>,int> groups;
        for(int g=0;g<G;g++){
            const Unit &u=gen[g];
            bool plain=all_of(dec.on[g].begin(),dec.on[g].end(),[&](int v){return v==dec.on[g][0];});
            int idx=us.size();
            if(aggregate && plain){
                auto k=make_tuple(u.z,u.mint,u.initial,dec.on[g][0]);
                auto it=groups.emplace(k,idx);idx=it.first->second;
            }
            if(idx==us.size()){us.emplace_back();us[idx].unit=u;}
            else{
                auto& a=us[idx].unit;
                double f=u.cap/(a.cap+u.cap);
                a.a0+=f*(u.a0-a.a0);a.a1+=f*(u.a1-a.a1);a.b0+=u.b0;a.b1+=u.b1;
                a.cold+=u.cold;a.hot+=u.hot;a.stop+=u.stop;
                a.p0+=u.p0;a.cap+=u.cap;a.pm+=u.pm;a.ramp+=u.ramp;a.res+=u.res;a.knee+=u.knee;
            }
            cluster[g]=idx;us[idx].members.push_back(g);
        }
    }
    void commitment(ThermalVars &a,int step){
        auto &u=a.unit;
        auto &choice=dec.on[a.members.front()];
        Aff prev(u.initial);
        bool fixed=none_of(choice.begin(),choice.end(),[](int x){return x<0;});
        if(u.mint==24 && !fixed){
            // Restart as soon as the scheduled outage ends, or leave it off.
            int off=0;
            while(off<T && choice[off]==1)off++;
            int resume=off;
            while(resume<T && choice[resume]==0)resume++;
            Aff start=variable(resume-off<u.window?u.hot:u.cold,1);
            for(int t=0;t<T;t++){
                if(t<off)a.on[t]=1;
                if(t==off)a.w[t]=1,lp.offset_+=u.stop;
                if(t==resume)a.v[t]=start;
                if(t>=resume)a.on[t]=start;
            }
            return;
        }
        Aff coldSum;
        for(int t=0;t<T;t++){
            if(t<2 && u.initial && (u.p0-u.pm>t*u.ramp+1.e-7))a.on[t]=1;
            else if(choice[t]!=-1)a.on[t]=choice[t];
            else if(t%step==0 || t==2 || choice[t-1]!=-1)a.on[t]=variable(0,1);
            else {a.on[t]=prev;continue;}
            auto &on=a.on[t],&v=a.v[t],&w=a.w[t];
            if(prev.empty() && on.empty()){
                v.c=on.c>prev.c;w.c=on.c<prev.c;
                if(!fixed)lp.offset_+=w.c*u.stop+v.c*u.cold;
            } else {
                if((prev.size() || prev.c==0) && (on.size() || on.c==1))v=variable(u.hot,1);
                if((on.size() || on.c==0) && (prev.size() || prev.c==1))w=variable(u.stop,1);
                eq(Aff(on).add(prev,-1).add(v,-1).add(w));
                if(!v.empty()){
                    Aff warm;
                    for(int k=max(1,t-u.window+1);k<=t-u.mind;k++)warm.add(a.w[k]);
                    Aff cold;
                    if(warm.empty() && !warm.c){
                        cost(v,u.cold-u.hot);cold=v;
                    } else {
                        cold=variable(u.cold-u.hot,1);
                        ge(Aff(cold).add(warm).add(v,-1));
                        le(Aff(cold).add(v,-1));
                    }
                    if(!u.initial){
                        coldSum.add(cold);
                        ge(Aff(coldSum).add(on,-1));
                    }
                }
            }
            if(!fixed){
                Aff mu,md;
                for(int k=max(0,t-u.mint+1);k<=t;k++)mu.add(a.v[k]);
                for(int k=max(0,t-u.mind+1);k<=t;k++)md.add(a.w[k]);
                if(!mu.empty()||mu.c)le(mu.add(on,-1));
                if(!md.empty()||md.c)le(md.add(on),1);
            }
            prev=on;
        }
        if(fixed)lp.offset_+=u.cost(choice);
    }
    void thermal(ThermalVars &a){
        // x is production above minimum. The first block counts toward
        // downward reserve and unused capacity in the last block gives
        // upward reserve. The two inner blocks meet at the fuel cost kink.
        // Filling them in order is optimal and maximizes reserve provision.
        auto &u=a.unit;double r=u.res;
        double len[]={r,u.knee-u.pm-r,u.cap-u.knee-r,r};
        for(int t=0;t<T;t++){
            auto &on=a.on[t], &x=a.x[t];
            Aff active(on);active.add(a.v[t],-1);
            if(t<T-1)active.add(a.w[t+1],-1);
            cost(on,.25*u.fuel(u.pm));
            auto &p=power[u.z][t];
            p.add(on,u.pm);
            up[t].add(active,r);
            if(!active.empty()||active.c>0){
                for(int i=0;i<4;i++){
                    double cap=len[i];
                    int j=var(.25*(i<2?u.a0:u.a1),cap);
                    if(!active.empty())le(Aff().term(j).add(active,-cap));
                    x.term(j);
                    if(i==0)dn[t].term(j);
                    if(i==3)up[t].term(j,-1);
                }
                p.add(x);
            }
            // Above-minimum production is zero on entry and on the last period before shutdown.
            Aff delta(x);
            if(t)delta.add(a.x[t-1],-1);
            else delta.c-=u.p0-u.initial*u.pm;
            Aff both(on);both.add(a.v[t],-1);
            if(both.empty())row(delta,-u.ramp*both.c,u.ramp*both.c);
            else {
                le(Aff(delta).add(both,-u.ramp));
                ge(Aff(delta).add(both,u.ramp));
            }

        }
    }
    void create(const Decisions &d,bool aggregate=false,int step=4){
        dec=d;
        batches();batteries();group(aggregate);
        for(auto &a:us){
            commitment(a,step);
            thermal(a);
        }
        network();
        logmsg("Created dispatch LP with %zu generators, %d rows, %d cols",us.size(),(int)lp.num_row_,(int)lp.num_col_);
    }
    // Recover the startup tier and the reserve dispatch from the final
    // integral trajectory, and undo the angle scaling.
    Vec reconstruct()const{
        auto&m=mps;
        Vec y=hydroSol;
        for(int j=0;j<B;j++)y[job[j].col.at(dec.start[j])]=1;
        for(int g=0;g<G;g++){
            auto &u=gen[g];
            auto &a=us[cluster[g]];
            int last=-T,prev=u.initial;
            for(int t=0;t<T;t++){
                int on=dec.on[g][t];
                y[m.id("u",g,t)]=on;
                if(on>prev){
                    y[m.id("v",g,t)]=1;
                    y[m.id("sigma",g,t,int(t-last<=u.window))]=1;
                }else if(on<prev)y[m.id("w",g,t)]=1;
                if(on){
                    double p=u.pm+a.x[t].eval(x());
                    bool interior=prev && (t==T-1||dec.on[g][t+1]);
                    y[m.id("p",g,t)]=p;
                    y[m.id("r",g,t)]=interior?min(u.cap,p+u.res):p;
                    y[m.id("thermal_down",g,t)]=max(u.pm,p-u.res);
                    y[m.id("fuel",g,t)]=u.fuel(p);
                    last=t;
                }
                prev=on;
            }
        }
        for(int g=G;m.cid.count(key("u",g,0));g++)for(int t=0;t<T;t++)y[m.id("u",g,t)]=1;
        for(int t=0;t<T;t++){
            for(int l=0;l<L;l++){
                auto &b=net.line[l];
                y[m.id("flow",l,t)]=b.gain*(x()[theta[b.u][t]]-x()[theta[b.v][t]]);
            }
            for(int z=0;z<Z;z++){
                y[m.id("theta",z,t)]=x()[theta[z][t]]*.001;
                double c=x()[curt[z][t]];
                for(int i=2*z;i<2*z+2;++i){
                    double v=min(c,m.row("curt_lim",i,t).rhs());
                    y[m.id("curt",i,t)]=v;c-=v;
                }
                auto &b=battery[z][t];
                y[m.id("soc",z,t)]=x()[b.soc];
                y[m.id("ch",z,t)]=x()[b.ch];y[m.id("dis",z,t)]=x()[b.dis];
                if(dec.mode[z][t]==1)y[m.id("ych",z,t)]=y[m.id("battery_hour",z,t/4)]=1;
                if(dec.mode[z][t]==-1)y[m.id("ydis",z,t)]=1;
                y[m.id("dis_res",z,t)]=x()[b.up];y[m.id("charge_more",z,t)]=x()[b.dn];
                y[m.id("charge_relief",z,t)]=x()[b.relief];y[m.id("discharge_less",z,t)]=x()[b.less];
            }
        }
        return y;
    }
    void fixBattery(int z,int t,int m){
        auto &b=battery[z][t];
        if(m==1){fix(b.dis,0);fix(b.up,0);}
        else if(m==-1){fix(b.ch,0);fix(b.dn,0);}
        else{fix(b.ch,0);fix(b.dis,0);}
        dec.mode[z][t]=m;
    }
    void setBattery(){
        auto sol=x();
        for(int z=0;z<Z;z++)for(int h=0;h<T;h+=4){
            double q=0;
            for(int t=h;t<h+4;t++){
                auto &b=battery[z][t];q+=sol[b.ch]-sol[b.dis];
            }
            for(int t=h;t<h+4;t++){
                auto &b=battery[z][t];
                int s=(q>0 && sol[b.ch]>1.e-6)?1:(q<0 && sol[b.dis]>1.e-6)?-1:0;
                fixBattery(z,t,s);
            }
        }
    }
};
