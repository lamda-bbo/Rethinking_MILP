#pragma once
#include <bits/stdc++.h>
#include <Highs.h>
using namespace std;
double clocknow(){
    timespec ts;
    clock_gettime(CLOCK_MONOTONIC,&ts);
    return ts.tv_sec + ts.tv_nsec*1.e-9;
}
const double T0=clocknow();
double elapsed(){return clocknow()-T0;}
double deadline=getenv("MEB_CASE_DEADLINE")?atof(getenv("MEB_CASE_DEADLINE")):T0+300;
double left(){return deadline-clocknow();}
void logmsg(const char *fmt,...){
#ifdef QUIET
    return;
#endif
    fprintf(stderr,"[%8.3f] ",elapsed());
    va_list args;va_start(args,fmt);
    vfprintf(stderr,fmt,args);va_end(args);
    fprintf(stderr,"\n");
}
constexpr double INF=numeric_limits<double>::infinity();
constexpr int T=96, Z=6, G=108, B=24, L=9, H=3;
template<class T1> using Day=array<T1,T>;
template<class T1> using Zones=array<T1,Z>;
using Vec=vector<double>;
template<class... Args>
string key(const string& n,int idx,Args... args){
    string s(n+"["+to_string(idx));
    ((s+=(","+to_string(args))),...);
    return s+"]";
}
using Term=pair<int,double>;
using Terms=vector<Term>;
struct Row {
    double lo=-INF,hi=INF;
    Terms a;
    string name;
    double rhs() const{return lo>-INF?lo:hi;}
    double coeff(int j) const {for(auto [k,x]:a) if(j==k)return x;return 0;}
    double activity(const Vec& sol) const {
        double v=0;
        for(auto [j,x]:a) v+=sol[j]*x;
        return v;
    }
};
struct Variable{
    string name;
    double cost=0,lo=0,hi=INF;
    bool integer=false;
};
struct MPS {
    vector<Row> rows;
    vector<Variable> cols;
    unordered_map<string,int> rid,cid;
    template<class... Args> const Row& row(const string& n, Args... a) const {return rows.at(rid.at(key(n,a...)));}
    template<class... Args> int id(const string& n, Args... a) const {return cid.at(key(n,a...));}
    // Free MPS. Keep every original row for an independent check before saving.
    void read(const char* path){
        FILE *fp=fopen(path,"rb");
        if(!fp)throw runtime_error("missing input");
        rows.reserve(300000); cols.reserve(120000);
        rid.reserve(300000);cid.reserve(120000);
        char line[8192];
        string section,prev,obj;
        bool isint=false; int j=-1;
        while(fgets(line,sizeof(line),fp)){
            if(line[0]=='*')continue;
            char *w[6]; int n=0;
            char *p=line;
            while(*p && n<6){
                while(*p && *p<=' ') ++p;
                if(!*p || *p=='$')break;
                w[n++]=p;
                while(*p>' ') ++p;
                if(*p) *p++=0;
            }
            if(!n) continue;
            if(w[0]==line && n<3){section=w[0];continue;}
            auto number=[&](int i){
                double v;
                auto res=from_chars(w[i],w[i]+strlen(w[i]),v);
                if(res.ec!=errc()) v=strtod(w[i],nullptr);
                return v;
            };
            if(section=="ROWS"){
                char t=w[0][0];
                if(t=='N'){obj=w[1];continue;}
                rid[w[1]]=rows.size();rows.emplace_back();
                auto& r=rows.back();r.name=w[1];
                r.lo=(t=='L'?-INF:0); r.hi=(t=='G'?INF:0);
            } else if(section=="COLUMNS"){
                if(!strcmp(w[1],"'MARKER'")){isint=!strcmp(w[2],"'INTORG'");continue;}
                if(prev!=w[0]){
                    prev=w[0];j=cols.size();cid[prev]=j;
                    cols.push_back({prev,0,0,isint?1.:INF,isint});
                }
                for(int i=1;i<n;i+=2){
                    double v=number(i+1);
                    if(obj==w[i])cols[j].cost=v;
                    else rows[rid.at(w[i])].a.emplace_back(j,v);
                }
            } else if(section=="RHS"){
                for(int i=1;i<n;i+=2){
                    if(obj==w[i])continue;
                    auto& r=rows[rid.at(w[i])]; double v=number(i+1);
                    if(r.lo!=-INF)r.lo=v;
                    if(r.hi!=INF)r.hi=v;
                }
            } else if(section=="BOUNDS"){
                auto& c=cols[cid.at(w[2])];
                string_view b=w[0]; double v=n>3?number(3):0;
                if(b=="FR"){c.lo=-INF;c.hi=INF;}
                // Binary declarations can follow individual fixed bounds.
                // Intersect their domains so that an outage stays fixed.
                else if(b=="BV"){c.integer=true;c.lo=max(c.lo,0.);c.hi=min(c.hi,1.);}
                else if(b=="FX"){c.lo=c.hi=v;}
                else if(b=="LO")c.lo=v;
                else if(b=="UP")c.hi=v;
                else throw runtime_error("unknown bound");
            }
        }
        fclose(fp);
        logmsg("Read %zu variables %zu constraints",cols.size(),rows.size());
    }
    double check(const Vec& x, bool verbose=true) const {
        double err=0; string name;
        auto violation=[&](const string &s,double v,double lo,double hi){
            double d=max(lo-v,v-hi);
            if(!isfinite(v))d=INF;
            if(d>err){err=d;name=s;}
        };
        double cost=0;
        for(int j=0;j<cols.size();++j){
            auto &c=cols[j];
            violation(c.name,x[j],c.lo,c.hi);
            if(c.integer)violation(c.name,x[j],round(x[j]),round(x[j]));
            cost+=x[j]*c.cost;
        }
        for(auto& r:rows)violation(r.name,r.activity(x),r.lo,r.hi);
        if(verbose || err>5.e-7)logmsg("Cost %.5f  max error %.4g (%s)",cost,err,name.c_str());
        return err<=5.e-7?cost:INF;
    }
    bool write(const Vec &x,const string& path) const {
        string temp=path+".tmp";
        FILE* f=fopen(temp.c_str(),"w");
        if(!f) throw runtime_error("opening output");
        bool first=true;
        for(int j=0;j<x.size();++j) if(x[j]!=0){
            fprintf(f,"%c\"%s\":%.17g",first?'{':',',cols[j].name.c_str(),x[j]);
            first=false;
        }
        fprintf(f,"}\n");
        bool good=!ferror(f);
        if(fclose(f) || !good || rename(temp.c_str(),path.c_str())){
            remove(temp.c_str());
            return false;
        }
        return true;
    }
} mps;
struct Unit {
    int z,initial,mint,mind,window;
    double cap,pm,ramp,res,p0,cold,hot,stop,a0,a1,b0,b1,knee;
    Day<int> fixed;
    void init(int g){
        auto &m=mps;
        int u=m.id("u",g,0),p=m.id("p",g,0);
        z=-1;
        for(int i=0;i<Z;++i)if(m.row("zone_balance",i,0).coeff(p))z=i;
        initial=lround(m.row("startup_logic",g,0).rhs());
        cap=-m.row("gen_hi_start",g,0).coeff(u);
        pm=-m.row("gen_lo",g,0).coeff(u);
        ramp=-m.row("ramp_dn",g,0).coeff(u);
        res=m.row("reserve_ru",g,0).rhs();
        p0=-m.row("ramp_dn",g,0).rhs();
        mint=m.row("min_up_agg",g,T-1).a.size()-1;
        mind=m.row("min_down_agg",g,T-1).a.size()-1;
        window=m.row("tier_offline",g,T-1,1).a.size()-1;
        cold=m.cols[m.id("sigma",g,0,0)].cost;
        hot=m.cols[m.id("sigma",g,0,1)].cost;
        stop=m.cols[m.id("w",g,0)].cost;
        auto &l=m.row("offer",g,0,0),&r=m.row("offer",g,0,1);
        a0=-l.coeff(p);a1=-r.coeff(p);b0=-l.coeff(u);b1=-r.coeff(u);
        knee=(b0-b1)/(a1-a0);
        for(int t=0;t<T;++t){
            auto &c=m.cols[m.id("u",g,t)];
            fixed[t]=c.hi==c.lo?(int)c.lo:-1;
        }
    }
    double fuel(double p) const {return max(a0*p+b0,a1*p+b1);}
    double cost(const Day<int> &on) const {
        int prev=initial,last=-T;
        double c=0;
        for(int t=0;t<T;t++){
            int u=on[t],v=u>prev,w=u<prev,hot1=t-last<=window;
            if(u<0 || (fixed[t]!=-1 && u!=fixed[t]))return INF;
            if(t>0 && v && t-last<=mind)return INF;
            if(w) c+=stop;
            if(v) c+=hot1?hot:cold;
            if(u)last=t;
            prev=u;
        }
        return c;
    }
};
struct Job {
    int z,dur,first,last;
    Day<int> col;
    Day<Day<double>> load;
    double upRate,downRate;
};
struct Network {
    // entries for a single instant, scaled angles for the dispatch problem
    struct Branch {int u,v;double gain,limit;};
    array<Branch,L> line;
    vector<array<double,L>> security; // scaled to limit 1000
    void init(){
        auto&m=mps;
        for(int l=0;l<L;l++){
            auto&r=m.row("flow_def",l,0);auto& b=line[l];
            for(int z=0;z<Z;z++){
                double a=r.coeff(m.id("theta",z,0));
                if(a<0)b.u=z,b.gain=-a/1000;
                if(a>0)b.v=z;
            }
            b.limit=m.row("flow_lim",l,0).rhs();
            array<double,L> a{};a[l]=1000/b.limit;security.push_back(a);
        }
        for(int l=0;l<L;l++)for(int k=0;k<L;k++)if(l!=k){
            auto &r=m.row("security_hi",l,k,0);
            array<double,L> a{};
            for(int i=0;i<L;i++)a[i]=r.coeff(m.id("flow",i,0))*1000/r.rhs();
            security.push_back(a);
        }
    }
};
array<Unit,G> gen;
array<Job,B> job;
Network net;
Zones<Day<double>> demand,curtMax;
Day<double> reqUp,reqDn;
Vec hydroSol;
Zones<Day<double>> hydro;
double batCap,batMax,curtCost; Zones<double> effIn,effOut;
void init(){
    auto &m=mps;
    for(int g=0;g<G;++g)gen[g].init(g);
    for(int j=0;j<B;j++){
        auto &b=job[j];b.first=T;b.last=-1;b.col.fill(-1);b.z=-1;b.dur=0;
        for(auto [i,c]:m.row("batch_once",j).a){
            auto &s=m.cols[i].name;
            int t=atoi(s.c_str()+s.find(',')+1);
            b.first=min(t,b.first);b.last=max(t,b.last);b.col[t]=i;
        }
    }
    for(int t=0;t<T;t++){
        reqUp[t]=m.row("reserve_req",t).rhs();reqDn[t]=m.row("down_req",t).rhs();
        for(int z=0;z<Z;z++){
            auto&r=m.row("zone_balance",z,t);
            demand[z][t]=r.rhs();
            curtMax[z][t]=m.row("curt_lim",2*z,t).rhs()+m.row("curt_lim",2*z+1,t).rhs();
            for(auto [i,c]:r.a){
                auto&s=m.cols[i].name;
                if(s.starts_with("batch[")){
                    int j=atoi(s.c_str()+6),start=atoi(s.c_str()+s.find(',')+1);
                    auto& b=job[j];b.z=z;b.dur=max(b.dur,t-start+1);b.load[start][t]=-c;
                }
            }
        }
    }
    // The job reserve coefficients are proportional to the load profile.
    for(auto &j:job){
        int t=j.first;
        double output=j.load[t][t];
        j.upRate=round(-1e12*m.row("reserve_req",t).coeff(j.col[t])/output)*1.e-12;
        j.downRate=round(-1e12*m.row("down_req",t).coeff(j.col[t])/output)*1.e-12;
    }
    net.init();
    batMax=-m.row("ch_lim",0,0).coeff(m.id("ych",0,0));
    batCap=m.cols[m.id("soc",0,0)].hi;
    for(int z=0;z<Z;z++)effIn[z]=-m.row("soc_bal",z,0).coeff(m.id("ch",z,0));
    for(int z=0;z<Z;z++)effOut[z]=m.row("soc_bal",z,0).coeff(m.id("dis",z,0));
    curtCost=m.cols[m.id("curt",0,0)].cost;
    // Middle reservoir level, no pumping. Water leaving a reservoir
    // appears in the next one's balance in the same period.
    hydroSol.assign(m.cols.size(),0);
    for(int t=0;t<T;t++){
        double q=0;
        for(int h=0;h<H;h++){
            double level=-m.row("hydro_head_level",h,t).coeff(m.id("lamv",h,t,1));
            q+=(m.row("hydro_bal",h,t).rhs()-(t==0?level:0))*4;
            double a=-m.row("hydro_head_out",h,t).coeff(m.id("qband",h,t,1));
            double pg=a*q;
            hydroSol[m.id("vol",h,t)]=level;
            hydroSol[m.id("lamv",h,t,1)]=hydroSol[m.id("zband",h,t,1)]=1;
            hydroSol[m.id("releas",h,t)]=hydroSol[m.id("qband",h,t,1)]=q;
            hydroSol[m.id("pg",h,t)]=pg;hydroSol[m.id("yhyd",h,t)]=1;
            for(int z=0;z<Z;z++) hydro[z][t]+=m.row("zone_balance",z,t).coeff(m.id("pg",h,t))*pg;
        }
    }
}
