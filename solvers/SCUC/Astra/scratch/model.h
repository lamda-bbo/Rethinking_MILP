#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <charconv>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <limits>
#include <map>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>
using namespace std;
constexpr double Inf=1.e14;
constexpr int T=96, G=108, Z=6, H=3, L=9, J=24;
template<class V> using Series=array<V,T>;
template<class V> using Zones=array<V,Z>;
using Curve=Series<double>;
double now(){
    timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts);
    return ts.tv_sec+ts.tv_nsec*1.e-9;
}
double beginTime=now(), endTime;
double elapsed(){return now()-beginTime;}
double remaining(){return endTime-now();}
thread_local mt19937 rng(641283);
double rand01(){return rng()*(1./4294967296.);}
int irand(int n){return int((uint64_t(rng())*n)>>32);}
struct Term {int i; double a;};

struct MPS {
    struct Var{
        string_view name;
        double lo=0,hi=Inf,c=0,x=0;
        bool integer=false;
    };
    struct Row{
        string_view name;
        char type;
        double rhs=0;
        vector<Term> terms;
        double coef(int j)const{
            for(auto e:terms)if(e.i==j)return e.a;
            return 0;
        }
    };
    vector<Var> vars;
    vector<Row> rows;
    unordered_map<string_view,int> cols,keys;
    string file;
    void read(const char* path){
        FILE *f=fopen(path,"rb");
        if(!f)throw runtime_error("MPS file error");
        fseek(f,0,SEEK_END); file.resize(ftell(f)+1); rewind(f);
        if(fread(file.data(),1,file.size()-1,f)!=file.size()-1)throw runtime_error("short read");
        fclose(f);
        file.back()='\n';
        keys.reserve(300000); cols.reserve(120000); rows.reserve(300000); vars.reserve(120000);
        string_view last;
        int sec=0,idx=-1;
        bool integer=false;
        char *p=file.data(),*end=p+file.size();
        auto number=[](string_view s)->double{
            double x=0;
            if(s[0]=='+') s.remove_prefix(1);
            if(from_chars(s.data(),s.data()+s.size(),x).ec!=errc()) throw runtime_error("bad number");
            return x;
        };
        while(p<end){
            string_view a[8];
            int n=0;
            while(*p!='\n'){
                if(*p<=' '){++p;continue;}
                char* b=p; while(*p>' ')++p;
                if(n<8)a[n++]=string_view(b,p-b);
            }
            ++p;
            if(n==0 || a[0].front()=='*')continue;
            if(n==1){
                if(a[0]=="ROWS")sec=1;
                else if(a[0]=="COLUMNS")sec=2;
                else if(a[0]=="RHS")sec=3;
                else if(a[0]=="BOUNDS")sec=4;
                else if(a[0]=="ENDATA")break;
                else throw runtime_error("unknown section");
                continue;
            }
            if(sec==1){
                keys[a[1]]=rows.size();
                rows.push_back({a[1],a[0][0],0,{}});
            }else if(sec==2){
                if(a[1]=="'MARKER'"){integer=(a[2]=="'INTORG'");continue;}
                if(last!=a[0]){
                    idx=vars.size();last=a[0];
                    cols[last]=idx;
                    vars.push_back({last,0,Inf,0,0,integer});
                }
                for(int k=1;k+1<n;k+=2){
                    auto &r=rows[keys.at(a[k])];
                    double v=number(a[k+1]);
                    if(r.type=='N')vars[idx].c=v;
                    else r.terms.push_back({idx,v});
                }
            }else if(sec==3){
                for(int k=1;k+1<n;k+=2)rows[keys.at(a[k])].rhs=number(a[k+1]);
            }else if(sec==4){
                auto &x=vars[cols.at(a[2])];
                double v=n>3?number(a[3]):0;
                if(a[0]=="BV"){x.integer=true;x.hi=min(x.hi,1.);x.lo=max(x.lo,0.);}
                else if(a[0]=="UP" || a[0]=="UI")x.hi=v;
                else if(a[0]=="LO" || a[0]=="LI")x.lo=v;
                else if(a[0]=="FX")x.lo=x.hi=v;
                else if(a[0]=="FR"){x.lo=-Inf;x.hi=Inf;}
                else if(a[0]=="MI")x.lo=-Inf;
                else if(a[0]!="PL")throw runtime_error("unknown bound");
            }
        }
        fprintf(stderr,"Read %zu rows and %zu variables at %.3f\n",rows.size(),vars.size(),elapsed());
    }
    Row& row(string_view name){return rows[keys.at(name)];}
    int col(string_view name){return cols.at(name);}
    double &val(string_view name){return vars[col(name)].x;}
    double cost(string_view name){return vars[col(name)].c;}
    double rhs(string_view name){return row(name).rhs;}
    double coef(string_view name,string_view var){return row(name).coef(col(var));}
    double check(){
        double obj=0;
        int bad=0;
        for(auto &v:vars){
            if(!isfinite(v.x)||v.x<v.lo-7e-7||v.x>v.hi+7e-7||(v.integer&&abs(v.x-round(v.x))>1e-8)){
                if(bad++<6)fprintf(stderr,"invalid %.*s %.12g [%.8g %.8g]\n",int(v.name.size()),v.name.data(),v.x,v.lo,v.hi);
            }
            obj+=v.c*v.x;
        }
        for(auto &r:rows){
            double d=-r.rhs;
            for(auto [j,c]:r.terms)d+=c*vars[j].x;
            if((r.type=='E'&&abs(d)>7e-7)||(r.type=='L'&&d>7e-7)||(r.type=='G'&&d< -7e-7)){
                if(bad++<6)fprintf(stderr,"viol %.*s %.12g\n",int(r.name.size()),r.name.data(),d);
            }
        }
        if(bad)fprintf(stderr,"%d violations\n",bad);
        return bad?Inf:obj;
    }
    void write(string path){
        string out;
        out.reserve(2000000);
        out+="{";
        for(auto &v:vars)if(v.x!=0){
            if(out.size()>1)out+=',';
            out+='"';out+=v.name;out+="\":";
            char buf[64];
            auto z=to_chars(buf,buf+64,v.x);
            out.append(buf,z.ptr);
        }
        out+="}\n";
        string temp=path+".tmp";
        FILE *f=fopen(temp.c_str(),"wb");
        if(!f)throw runtime_error("output error");
        if(fwrite(out.data(),1,out.size(),f)!=out.size()||fclose(f)||rename(temp.c_str(),path.c_str()))
            throw runtime_error("output error");
    }
} mps;
string ix(int i){return "["+to_string(i)+"]";}
string ix(int i,int t){return "["+to_string(i)+","+to_string(t)+"]";}
string ix(int i,int t,int k){return "["+to_string(i)+","+to_string(t)+","+to_string(k)+"]";}

struct Thermal{
    int z=-1, minup,mindown,window;
    double lo,hi,ramp,res,prev,st[2],stop;
    double base[2],slope[2],kink;
    bool init;
    Series<int> fixed;
    array<double,4> width,price;
    double cost(double p)const{return max(base[0]+slope[0]*p,base[1]+slope[1]*p);}
} gen[G];
struct Battery{double cap,E,ch,dis,E0,Eend,cch,cdis;} bat[Z];
struct Job{
    int z=-1,first=T,last=-1,len=0;
    Curve power{},up{},dn{};
} job[J];
struct Hydro{int z=-1;Curve maxpg{},total{},eff{};double level;} hyd[H];
struct NetworkRow{Zones<double> a; double b;};
struct Grid{
    Zones<Curve> load{};
    Curve up{},down{};
    Zones<double> flow[L]{};
    vector<NetworkRow> limits;
    double scale=1500;
    array<Curve,Z*2> curt{},curtPrice{};
    array<int,Z*2> cz{};
} grid;

// Translate the named MPS rows into thermal blocks and per-period data.
void extract(){
    auto &m=mps;
    for(int z=0;z<Z;z++){
        for(auto [j,a]:m.row("zone_balance"+ix(z,0)).terms){
            auto name=m.vars[j].name;
            int i=atoi(name.data()+name.find('[')+1);
            if(name.starts_with("p[")&&i<G)gen[i].z=z;
            if(name.starts_with("curt["))grid.cz[i]=z;
            if(name.starts_with("pg["))hyd[i].z=z;
        }
        for(int t=0;t<T;t++)grid.load[z][t]=m.rhs("zone_balance"+ix(z,t));
        string s=ix(z,0);
        auto &b=bat[z];
        b.cap=m.rhs("dis_cap"+s); b.E=m.vars[m.col("soc"+s)].hi;
        b.ch=-m.coef("soc_bal"+s,"ch"+s);b.dis=m.coef("soc_bal"+s,"dis"+s);
        b.E0=m.rhs("soc_bal"+s);b.Eend=m.rhs("soc_lim"+ix(z));
        b.cch=m.cost("ch"+s);b.cdis=m.cost("dis"+s);
    }
    for(int t=0;t<T;t++){
        grid.up[t]=m.rhs("reserve_req"+ix(t));grid.down[t]=m.rhs("down_req"+ix(t));
        for(int i=0;i<2*Z;i++){
            grid.curt[i][t]=m.rhs("curt_lim"+ix(i,t));
            grid.curtPrice[i][t]=m.cost("curt"+ix(i,t));
        }
        double flow=0;
        for(int i=0;i<H;i++){
            auto &h=hyd[i];
            string s=ix(i,t),k=ix(i,t,1);
            h.level=-m.coef("hydro_head_level"+s,"lamv"+k);
            flow+=4*(m.rhs("hydro_bal"+s)-(t?0:h.level));
            h.total[t]=flow;
            h.eff[t]=-m.coef("hydro_head_out"+s,"qband"+k);
            h.maxpg[t]=min(flow,-m.coef("head_release"+k,"zband"+k))*h.eff[t];
        }
    }
    for(int i=0;i<G;i++){
        auto &g=gen[i];string s=ix(i,0),e=ix(i,T-1);
        g.init=m.rhs("startup_logic"+s)>0.5;
        g.prev=-m.rhs("ramp_dn"+s);
        g.lo=-m.coef("gen_lo"+s,"u"+s);g.hi=-m.coef("gen_hi_start"+s,"u"+s);
        g.ramp=-m.coef("ramp_dn"+s,"u"+s);g.res=m.rhs("reserve_ru"+s);
        g.minup=m.row("min_up_agg"+e).terms.size()-1;
        g.mindown=m.row("min_down_agg"+e).terms.size()-1;
        g.window=m.row("tier_offline"+ix(i,T-1,1)).terms.size()-1;
        g.stop=m.cost("w"+s);
        for(int k=0;k<2;k++){
            string ss=ix(i,0,k);
            g.st[k]=m.cost("sigma"+ss);
            g.base[k]=-m.coef("offer"+ss,"u"+s)*m.cost("fuel"+s);
            g.slope[k]=-m.coef("offer"+ss,"p"+s)*m.cost("fuel"+s);
        }
        g.kink=(g.base[0]-g.base[1])/(g.slope[1]-g.slope[0]);
        g.width={g.res,g.kink-g.lo-g.res,g.hi-g.res-g.kink,g.res};
        g.price={g.slope[0],g.slope[0],g.slope[1],g.slope[1]};
        for(int t=0;t<T;t++){
            auto &x=m.vars[m.col("u"+ix(i,t))];
            g.fixed[t]=x.lo==x.hi?int(x.lo):-1;
        }
        if(g.z<0||g.width[1]<0||g.width[2]<0)throw runtime_error("invalid thermal data");
    }
    for(int i=0;i<J;i++){
        auto &b=job[i];
        for(auto [j,a]:m.row("batch_once"+ix(i)).terms){
            auto s=m.vars[j].name;
            int t=atoi(s.data()+s.find(',')+1);
            b.first=min(b.first,t);b.last=max(b.last,t);
        }
        string v="batch"+ix(i,b.first);
        for(int z=0;z<Z;z++)if(m.coef("zone_balance"+ix(z,b.first),v))b.z=z;
        for(int t=b.first;t<T;t++){
            double w=-m.coef("zone_balance"+ix(b.z,t),v);
            if(!w)break;
            b.power[b.len]=w;
            b.up[b.len]=-m.coef("reserve_req"+ix(t),v);
            b.dn[b.len++]=-m.coef("down_req"+ix(t),v);
        }
    }
    for(int l=0;l<L;l++)for(int z=0;z<Z;z++)grid.flow[l][z]=-m.coef("flow_def"+ix(l,0),"theta"+ix(z,0))/grid.scale;
    for(int l=0;l<L;l++)for(int k=-1;k<L;k++)if(k!=l){
        auto &r=m.row(k<0?"flow_lim"+ix(l,0):"security_hi"+ix(l,k,0));
        NetworkRow lim{{},r.rhs};
        for(int d=0;d<L;d++){
            double a=r.coef(m.col("flow"+ix(d,0)));
            for(int z=0;z<Z;z++)lim.a[z]+=a*grid.flow[d][z];
        }
        grid.limits.push_back(lim);
    }
}
using Bits=Series<unsigned char>;
struct Plan{
    array<Bits,G> on{};
    array<int,J> start{};
    // -1 charging, 1 discharging, 0 idle, 2 LP relaxation.
    // In the battery branching routine 3 and 4 allow charging or
    // discharging respectively, with reserves still relaxed.
    Zones<Series<signed char>> mode{};
    double unitCost(int i)const{
        auto &g=gen[i];double c=0;
        int last=-1000;
        bool prev=g.init;
        for(int t=0;t<T;t++){
            if(on[i][t]){
                if(!prev)c+=g.st[t-last<=g.window];
                c+=g.cost(g.lo);
                last=t;
            }else if(prev)c+=g.stop;
            prev=on[i][t];
        }
        return c;
    }
    bool flex(int i,int t)const{
        return on[i][t] && (t?bool(on[i][t-1]):gen[i].init) && (t==T-1 || on[i][t+1]);
    }
};
