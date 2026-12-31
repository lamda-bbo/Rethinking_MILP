#include "mps.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <array>
#include <cstring>
#include <fstream>
#include <functional>
#include <limits>
#include <numeric>
#include <queue>
#include <random>
#include <sstream>
#include <string>
#include <unordered_map>
#include <utility>
#include <unistd.h>
#include <stdexcept>
#include <time.h>
#include <vector>

using std::vector;
using std::string;
using std::pair;

static constexpr double INF = 1e100;

static double mono_now() {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static inline int parse_bracket_ints(const string& name, int* out, int maxn) {
    size_t a = name.find('[');
    size_t b = name.find(']', a == string::npos ? 0 : a);
    if (a == string::npos || b == string::npos) return 0;
    int n = 0;
    const char* p = name.c_str() + a + 1;
    const char* e = name.c_str() + b;
    while (p < e && n < maxn) {
        while (p < e && (*p == ' ' || *p == ',')) ++p;
        if (p >= e) break;
        char* q = nullptr;
        long v = std::strtol(p, &q, 10);
        if (q == p) return n;
        out[n++] = (int)v;
        p = q;
        while (p < e && *p != ',') { if (*p == ']') break; ++p; }
    }
    return n;
}

struct SmallLP {
    int n = 0, m = 0;
    vector<double> lb, ub, c;
    vector<vector<pair<int,double>>> rows;
    vector<double> rlo, rhi;
    vector<double> init;
};

struct SmallResult {
    vector<double> x;
    double max_row_viol = INF;
    double max_bound_viol = INF;
    int iters = 0;
    bool timed_out = false;
};

static SmallResult solve_small_pdhg(SmallLP lp, int max_iters=40000, double obj_scale=1.0) {
    int n = lp.n, m = lp.m;
    vector<int> rp(m+1,0), cp(n+1,0);
    struct E { int r,c; double v; };
    vector<E> es;
    for (int i=0;i<m;++i) { rp[i+1]=rp[i]+(int)lp.rows[i].size(); }
    es.reserve(rp[m]);
    for (int i=0;i<m;++i) for (auto [j,a]:lp.rows[i]) es.push_back({i,j,a});
    for (auto &e:es) cp[e.c+1]++;
    for (int j=0;j<n;++j) cp[j+1]+=cp[j];
    vector<int> rc(es.size()), rcur(rp.begin(),rp.end()-1);
    vector<double> rv(es.size());
    for (auto &e:es) { int p=rcur[e.r]++; rc[p]=e.c; rv[p]=e.v; }
    vector<int> cr(es.size()), ccur(cp.begin(),cp.end()-1);
    vector<double> cv(es.size());
    for (auto &e:es) { int p=ccur[e.c]++; cr[p]=e.r; cv[p]=e.v; }

    vector<double> rowsum(m,0), colsum(n,0), sig(m), tau(n), c(n);
    for (int i=0;i<m;++i) { double s=0; for(int p=rp[i];p<rp[i+1];++p)s+=fabs(rv[p]); rowsum[i]=s; }
    for (int j=0;j<n;++j) { double s=0; for(int p=cp[j];p<cp[j+1];++p)s+=fabs(cv[p]); colsum[j]=s; c[j]=lp.c[j]*obj_scale; }
    for (int i=0;i<m;++i) sig[i]=1.0/std::max(1e-12,rowsum[i]);
    for (int j=0;j<n;++j) tau[j]=1.0/std::max(1e-12,colsum[j]);

    // Spectral scaling of diag(sqrt(sig)) A diag(sqrt(tau)).
    vector<double> vv(n), w(m), z(n);
    for (int j=0;j<n;++j) vv[j]=sin(0.137*(j+1));
    double nv=0; for(double q:vv)nv+=q*q; nv=sqrt(std::max(1e-30,nv)); for(double &q:vv)q/=nv;
    for (int it=0;it<25;++it) {
        for (int i=0;i<m;++i) {
            double a=0; for(int p=rp[i];p<rp[i+1];++p) a+=rv[p]*sqrt(tau[rc[p]])*vv[rc[p]];
            w[i]=sqrt(sig[i])*a;
        }
        for (int j=0;j<n;++j) {
            double a=0; for(int p=cp[j];p<cp[j+1];++p) a+=cv[p]*sqrt(sig[cr[p]])*w[cr[p]];
            z[j]=sqrt(tau[j])*a;
        }
        double zn=0; for(double q:z)zn+=q*q; zn=sqrt(zn);
        if(zn>1e-30) for(int j=0;j<n;++j) vv[j]=z[j]/zn;
    }
    double sv2=0;
    for (int i=0;i<m;++i) {
        double a=0; for(int p=rp[i];p<rp[i+1];++p) a+=rv[p]*sqrt(tau[rc[p]])*vv[rc[p]];
        w[i]=sqrt(sig[i])*a; sv2+=w[i]*w[i];
    }
    double snorm=sqrt(sv2), scale=0.4/std::max(1.0,snorm);
    for(int j=0;j<n;++j)tau[j]*=scale;
    for(int i=0;i<m;++i)sig[i]*=scale;

    vector<double> x(n), xo(n), xb(n), y(m,0), grad(n), Ax(m);
    for (int j=0;j<n;++j) {
        if ((int)lp.init.size()==n) x[j]=lp.init[j];
        else if (std::isfinite(lp.lb[j]) && std::isfinite(lp.ub[j])) x[j]=0.5*(lp.lb[j]+lp.ub[j]);
        else if (std::isfinite(lp.lb[j])) x[j]=lp.lb[j];
        else if (std::isfinite(lp.ub[j])) x[j]=lp.ub[j];
        else x[j]=0.0;
        if (x[j]<lp.lb[j]) x[j]=lp.lb[j];
        if (x[j]>lp.ub[j]) x[j]=lp.ub[j];
    }
    xo=x; xb=x;

    auto eval_viol=[&]() {
        double mv=0;
        for (int i=0;i<m;++i) {
            double a=0; for(int p=rp[i];p<rp[i+1];++p) a+=rv[p]*x[rc[p]];
            double e=std::max(0.0,std::max(lp.rlo[i]-a, a-lp.rhi[i]));
            if(e>mv)mv=e;
        }
        return mv;
    };

    int it=0;
    for (; it<max_iters; ++it) {
        for (int j=0;j<n;++j) xb[j]=x[j]+(x[j]-xo[j]);
        for (int i=0;i<m;++i) {
            double a=0; for(int p=rp[i];p<rp[i+1];++p) a+=rv[p]*x[rc[p]];
            Ax[i]=a;
        }
        for (int i=0;i<m;++i) {
            double si=sig[i], v=y[i]+si*Ax[i], t=v/si;
            double cl;
            if (t<lp.rlo[i]) cl=lp.rlo[i]; else if (t>lp.rhi[i]) cl=lp.rhi[i]; else cl=t;
            y[i]=v-si*cl;
        }
        for (int j=0;j<n;++j) grad[j]=c[j];
        for (int i=0;i<m;++i) {
            double yi=y[i]; if(yi==0) continue;
            for(int p=rp[i];p<rp[i+1];++p) grad[rc[p]]+=rv[p]*yi;
        }
        for (int j=0;j<n;++j) {
            xo[j]=x[j];
            double v=x[j]-tau[j]*grad[j];
            if(v<lp.lb[j])v=lp.lb[j]; if(v>lp.ub[j])v=lp.ub[j];
            x[j]=v;
        }
        if ((it&1023)==1023) {
            double mv=eval_viol();
            if (mv < 1e-7) break;
        }
    }
    SmallResult res;
    res.x=x; res.iters=it+1;
    res.max_row_viol=0; res.max_bound_viol=0;
    for (int i=0;i<m;++i) {
        double a=0; for(int p=rp[i];p<rp[i+1];++p) a+=rv[p]*x[rc[p]];
        res.max_row_viol=std::max(res.max_row_viol,std::max(0.0,std::max(lp.rlo[i]-a,a-lp.rhi[i])));
    }
    for (int j=0;j<n;++j) res.max_bound_viol=std::max(res.max_bound_viol,std::max(0.0,std::max(lp.lb[j]-x[j],x[j]-lp.ub[j])));
    return res;
}

static SmallResult solve_small_dykstra(const SmallLP& lp, int max_sweeps=30000, double tol=1e-8,
                                       bool raw_init=false, double stop_time=1e100, double hard_stop=1e100) {
    bool trace = (std::getenv("SOLVER_TRACE_DYKSTRA")!=nullptr);
    struct Set {
        vector<int> idx;
        vector<double> a;
        vector<double> corr;
        double b;
        bool eq;
    };
    vector<Set> sets;
    sets.reserve(lp.m*2);
    auto add_set=[&](vector<pair<int,double>> terms,double b,bool eq){
        if(terms.empty()) return;
        sort(terms.begin(),terms.end());
        Set h; h.eq=eq; h.b=b;
        for(size_t k=0;k<terms.size();){
            int j=terms[k].first; double val=0;
            while(k<terms.size()&&terms[k].first==j){val+=terms[k].second;++k;}
            if(fabs(val)>1e-15){h.idx.push_back(j);h.a.push_back(val);}
        }
        if(h.idx.empty()) return;
        h.corr.assign(h.idx.size(),0.0);
        sets.push_back(std::move(h));
    };
    for(int i=0;i<lp.m;++i){
        bool iseq = (lp.rlo[i]>-1e90 && lp.rhi[i]<1e90 && fabs(lp.rlo[i]-lp.rhi[i])<1e-9);
        if(iseq){
            add_set(lp.rows[i],0.5*(lp.rlo[i]+lp.rhi[i]),true);
        } else {
            if(lp.rhi[i]<1e90) add_set(lp.rows[i],lp.rhi[i],false);
            if(lp.rlo[i]>-1e90){
                vector<pair<int,double>> neg; neg.reserve(lp.rows[i].size());
                for(auto [j,a]:lp.rows[i]) neg.push_back({j,-a});
                add_set(std::move(neg),-lp.rlo[i],false);
            }
        }
    }
    int n=lp.n;
    vector<double> x(n,0.0), pbox(n,0.0);
    for(int j=0;j<n;++j){
        if((int)lp.init.size()==n) x[j]=lp.init[j];
        if(!raw_init) x[j]=std::min(std::max(x[j],lp.lb[j]),lp.ub[j]);
    }
    int M=sets.size();
    auto violation=[&](){
        double mv=0;
        for(auto &h:sets){
            double val=0;for(size_t q=0;q<h.idx.size();++q)val+=h.a[q]*x[h.idx[q]];
            if(h.eq) mv=std::max(mv,fabs(val-h.b));
            else mv=std::max(mv,val-h.b);
        }
        for(int j=0;j<n;++j){
            if(x[j]<lp.lb[j])mv=std::max(mv,lp.lb[j]-x[j]);
            if(x[j]>lp.ub[j])mv=std::max(mv,x[j]-lp.ub[j]);
        }
        return mv;
    };
    int sweep=0;
    bool timed_out=false;
    double prev_track=0.0;
    for(sweep=0;sweep<max_sweeps;++sweep){
        for(int j=0;j<n;++j){
            double old=x[j]+pbox[j];
            double y=old; if(y<lp.lb[j])y=lp.lb[j]; if(y>lp.ub[j])y=lp.ub[j];
            pbox[j]=old-y; x[j]=y;
        }
        for(int k=0;k<M;++k){
            auto &h=sets[k];
            double val=0,den=0;
            for(size_t q=0;q<h.idx.size();++q){
                double z=x[h.idx[q]]+h.corr[q];
                val+=h.a[q]*z; den+=h.a[q]*h.a[q];
            }
            bool active = h.eq ? (fabs(val-h.b)>1e-13) : (val>h.b);
            if(den>1e-24 && active){
                double sh=(val-h.b)/den;
                for(size_t q=0;q<h.idx.size();++q){
                    int j=h.idx[q]; double old=x[j]+h.corr[q];
                    double y=old-h.a[q]*sh;
                    h.corr[q]=old-y; x[j]=y;
                }
            } else {
                for(double &c:h.corr) c=0.0;
            }
        }
        if((sweep&255)==255){
            double v=violation();
            int done=sweep+1;
            if(trace && (done%8192==0)) fprintf(stderr,"[dyk] sweep=%d viol=%.4g\n",done,v);
            if(v<tol) { ++sweep; break; }
            if(done%8192==0){
                if(done==65536 && v>5.0){ ++sweep; break; }
                if(done==98304 && v>1e-4 && v>0.9*prev_track){ ++sweep; break; }
                if(done==131072 && v>0.5){ ++sweep; break; }
                prev_track=v;
            }
            double now=mono_now();
            if(now>=stop_time){
                if(now>=hard_stop || v>=0.05){ timed_out=true; ++sweep; break; }
            }
        }
    }
    SmallResult res; res.x=x; res.iters=sweep+1; res.timed_out=timed_out;
    res.max_row_viol=0; res.max_bound_viol=0;
    for(int i=0;i<lp.m;++i){
        double a=0;for(auto [j,v]:lp.rows[i])a+=v*x[j];
        res.max_row_viol=std::max(res.max_row_viol,std::max(0.0,std::max(lp.rlo[i]-a,a-lp.rhi[i])));
    }
    for(int j=0;j<n;++j)res.max_bound_viol=std::max(res.max_bound_viol,std::max(0.0,std::max(lp.lb[j]-x[j],x[j]-lp.ub[j])));
    return res;
}

// ---------- Model access helpers ----------
struct ModelView {
    MpsModel m;
    int T = 0, nThermal = 0, nU = 0, nZone = 0, nLine = 0, nBatt = 0, nHydro = 0, nCurt = 0, nBatch = 0;
    vector<vector<int>> uIdx, vIdx, wIdx, pIdx, rIdx, tdIdx, fuelIdx;
    vector<vector<std::array<int,2>>> sigIdx;
    vector<vector<int>> zoneBal, flowDef, flowLim, flowLimLo, batchOnce, lineBusy;
    vector<int> angleRef;
    vector<vector<int>> hydBal, hydVolFloor, hydVolLim, hydRelLim, hydPumpLim;
    vector<vector<int>> waterHour, yhyd, ypump, vol, releaseIdx, pumpIdx, spillIdx, pgIdx;
    vector<vector<std::array<int,3>>> qband, lamv, zband;
    vector<vector<int>> batteryHour, ych, ydis, ch, dis, soc, disRes, chargeRelief, chargeMore, dischargeLess;
    vector<vector<int>> curt, curtIdx;
    // Batch candidates: [group][start] -> col idx, profile and masks
    struct BatchCand {
        int group=-1, start=-1, col=-1, zone=-1;
        vector<pair<int,double>> impact; // (time, positive supply MW)
        uint64_t maskLo=0, maskHi=0;
    };
    vector<vector<BatchCand>> batchCands;
    vector<int> batchGroupZone;
    vector<int> batteryZone;

    // Extract data
    int getCol(const string& s) const { return m.find_col(s); }
    static string nm2(const char* p, int a, int b) {
        char buf[128]; std::snprintf(buf,sizeof(buf),"%s[%d,%d]",p,a,b); return string(buf);
    }
    static string nm3(const char* p, int a, int b, int c) {
        char buf[160]; std::snprintf(buf,sizeof(buf),"%s[%d,%d,%d]",p,a,b,c); return string(buf);
    }

    bool prepare(MpsModel&& mm) {
        m = std::move(mm);
        // scan rows / columns
        std::unordered_map<string,int> rprefix_max, cprefix_max;
        // dimension scans from variable names
        for (int j=0;j<m.num_cols;++j) {
            int ids[4]; int n=parse_bracket_ints(m.col_names[j],ids,4);
            string pref = m.col_names[j].substr(0, m.col_names[j].find('['));
            if (n>=2) {
                cprefix_max["max1:"+pref]=std::max(cprefix_max["max1:"+pref],ids[0]);
                cprefix_max["max2:"+pref]=std::max(cprefix_max["max2:"+pref],ids[1]);
            }
            if (n>=3) cprefix_max["max3:"+pref]=std::max(cprefix_max["max3:"+pref],ids[2]);
        }
        nU = cprefix_max["max1:u"]+1;
        nThermal = cprefix_max["max1:fuel"]+1;
        if(nThermal<=1) nThermal = cprefix_max["max1:gen_lo"]+1;
        T = cprefix_max["max2:u"]+1;
        nZone = 0; nLine=0; nBatt=0; nHydro=0; nCurt=0; nBatch=0;
        for (auto &kv:cprefix_max) {
            if (kv.first.rfind("max1:",0)!=0) continue;
            string pref=kv.first.substr(5);
            if (pref=="theta" || pref=="zone_balance") nZone=std::max(nZone,kv.second+1);
            else if (pref=="flow") nLine=std::max(nLine,kv.second+1);
            else if (pref=="ch" || pref=="soc") nBatt=std::max(nBatt,kv.second+1);
            else if (pref=="vol") nHydro=std::max(nHydro,kv.second+1);
            else if (pref=="curt") nCurt=std::max(nCurt,kv.second+1);
            else if (pref=="batch") nBatch=std::max(nBatch,kv.second+1);
        }
        if (nZone==0) nZone=6; if (nLine==0) nLine=9; if (nBatt==0) nBatt=6; if (nHydro==0)nHydro=3; if(nCurt==0)nCurt=12;
        // allocate arrays
        auto alloc2 = [&](vector<vector<int>>& a){ a.assign(nU, vector<int>(T,-1)); };
        alloc2(uIdx); alloc2(vIdx); alloc2(wIdx); alloc2(pIdx); alloc2(rIdx); alloc2(tdIdx); alloc2(fuelIdx);
        sigIdx.assign(nU, vector<std::array<int,2>>(T, {-1,-1}));
        zoneBal.assign(nZone, vector<int>(T,-1));
        flowDef.assign(nLine, vector<int>(T,-1)); flowLim=flowDef; flowLimLo=flowDef;
        angleRef.assign(T,-1);
        curt.assign(nCurt, vector<int>(T,-1));
        curtIdx.assign(nCurt, vector<int>(T,-1));
        hydBal.assign(nHydro, vector<int>(T,-1)); hydVolFloor=hydBal; hydVolLim=hydBal; hydRelLim=hydBal; hydPumpLim=hydBal;
        waterHour.assign(nHydro, vector<int>(24,-1)); yhyd.assign(nHydro, vector<int>(T,-1)); ypump=yhyd; vol=yhyd; releaseIdx=yhyd; pumpIdx=yhyd; spillIdx=yhyd; pgIdx=yhyd;
        qband.assign(nHydro, vector<std::array<int,3>>(T, {-1,-1,-1}));
        lamv=qband; zband=qband;
        batteryHour.assign(nBatt, vector<int>(24,-1));
        ych.assign(nBatt, vector<int>(T,-1)); ydis=ych; ch=ych; dis=ych; soc=ych; disRes=ych; chargeRelief=ych; chargeMore=ych; dischargeLess=ych;

        // columns
        for (int j=0;j<m.num_cols;++j) {
            const string& cn=m.col_names[j];
            if (cn.find('[')==string::npos) continue;
            int ids[4]; int n=parse_bracket_ints(cn,ids,4);
            string pref=cn.substr(0,cn.find('['));
            if (pref=="u"&&n>=2&&ids[0]<nU&&ids[1]<T) uIdx[ids[0]][ids[1]]=j;
            else if(pref=="v"&&n>=2&&ids[0]<nU&&ids[1]<T) vIdx[ids[0]][ids[1]]=j;
            else if(pref=="w"&&n>=2&&ids[0]<nU&&ids[1]<T) wIdx[ids[0]][ids[1]]=j;
            else if(pref=="p"&&n>=2&&ids[0]<nU&&ids[1]<T) pIdx[ids[0]][ids[1]]=j;
            else if(pref=="r"&&n>=2&&ids[0]<nU&&ids[1]<T) rIdx[ids[0]][ids[1]]=j;
            else if(pref=="thermal_down"&&n>=2&&ids[0]<nU&&ids[1]<T) tdIdx[ids[0]][ids[1]]=j;
            else if(pref=="fuel"&&n>=2&&ids[0]<nU&&ids[1]<T) fuelIdx[ids[0]][ids[1]]=j;
            else if(pref=="sigma"&&n>=3&&ids[0]<nU&&ids[1]<T&&ids[2]<2) sigIdx[ids[0]][ids[1]][ids[2]]=j;
            else if(pref=="flow"&&n>=2&&ids[0]<nLine&&ids[1]<T) { /* filled from rows too */ }
            else if(pref=="curt"&&n>=2&&ids[0]<nCurt&&ids[1]<T) curtIdx[ids[0]][ids[1]]=j;
        }

        // rows
        for (int r=0;r<m.num_rows;++r) {
            const string& rn=m.row_names[r];
            if (rn.find('[')==string::npos) continue;
            int ids[4]; int n=parse_bracket_ints(rn,ids,4);
            string pref=rn.substr(0,rn.find('['));
            if (pref=="zone_balance"&&n>=2) { if(ids[0]<nZone&&ids[1]<T) zoneBal[ids[0]][ids[1]]=r; }
            else if(pref=="flow_def"&&n>=2) { if(ids[0]<nLine&&ids[1]<T) flowDef[ids[0]][ids[1]]=r; }
            else if(pref=="flow_lim"&&n>=2) { if(ids[0]<nLine&&ids[1]<T) flowLim[ids[0]][ids[1]]=r; }
            else if(pref=="flow_lim_lo"&&n>=2) { if(ids[0]<nLine&&ids[1]<T) flowLimLo[ids[0]][ids[1]]=r; }
            else if(pref=="angle_ref"&&n>=1) { if(ids[0]<T) angleRef[ids[0]]=r; }
            else if(pref=="curt_lim"&&n>=2) { if(ids[0]<nCurt&&ids[1]<T) curt[ids[0]][ids[1]]=r; }
            else if(pref=="hydro_bal"&&n>=2) { if(ids[0]<nHydro&&ids[1]<T) hydBal[ids[0]][ids[1]]=r; }
            else if(pref=="hydro_vol_floor"&&n>=2) { if(ids[0]<nHydro&&ids[1]<T) hydVolFloor[ids[0]][ids[1]]=r; }
            else if(pref=="hydro_vol_lim"&&n>=2) { if(ids[0]<nHydro&&ids[1]<T) hydVolLim[ids[0]][ids[1]]=r; }
            else if(pref=="hydro_release_lim"&&n>=2) { if(ids[0]<nHydro&&ids[1]<T) hydRelLim[ids[0]][ids[1]]=r; }
            else if(pref=="hydro_pump_lim"&&n>=2) { if(ids[0]<nHydro&&ids[1]<T) hydPumpLim[ids[0]][ids[1]]=r; }
            else if(pref=="line_busy"&&n>=2) { /* read per batch col */ }
        }
        // assign hydro/battery vars (reuse generic scan)
        for (int j=0;j<m.num_cols;++j) {
            const string& cn=m.col_names[j];
            if (cn.find('[')==string::npos) continue;
            int ids[4]; int n=parse_bracket_ints(cn,ids,4);
            string pref=cn.substr(0,cn.find('['));
            if(pref=="water_hour"&&n>=2&&ids[0]<nHydro&&ids[1]<24) waterHour[ids[0]][ids[1]]=j;
            else if(pref=="yhyd"&&n>=2&&ids[0]<nHydro&&ids[1]<T) yhyd[ids[0]][ids[1]]=j;
            else if(pref=="ypump"&&n>=2&&ids[0]<nHydro&&ids[1]<T) ypump[ids[0]][ids[1]]=j;
            else if(pref=="vol"&&n>=2&&ids[0]<nHydro&&ids[1]<T) vol[ids[0]][ids[1]]=j;
            else if(pref=="releas"&&n>=2&&ids[0]<nHydro&&ids[1]<T) releaseIdx[ids[0]][ids[1]]=j;
            else if(pref=="pump"&&n>=2&&ids[0]<nHydro&&ids[1]<T) pumpIdx[ids[0]][ids[1]]=j;
            else if(pref=="spill"&&n>=2&&ids[0]<nHydro&&ids[1]<T) spillIdx[ids[0]][ids[1]]=j;
            else if(pref=="pg"&&n>=2&&ids[0]<nHydro&&ids[1]<T) pgIdx[ids[0]][ids[1]]=j;
            else if(pref=="qband"&&n>=3&&ids[0]<nHydro&&ids[1]<T&&ids[2]<3) qband[ids[0]][ids[1]][ids[2]]=j;
            else if(pref=="lamv"&&n>=3&&ids[0]<nHydro&&ids[1]<T&&ids[2]<3) lamv[ids[0]][ids[1]][ids[2]]=j;
            else if(pref=="zband"&&n>=3&&ids[0]<nHydro&&ids[1]<T&&ids[2]<3) zband[ids[0]][ids[1]][ids[2]]=j;
            else if(pref=="battery_hour"&&n>=2&&ids[0]<nBatt&&ids[1]<24) batteryHour[ids[0]][ids[1]]=j;
            else if(pref=="ych"&&n>=2&&ids[0]<nBatt&&ids[1]<T) ych[ids[0]][ids[1]]=j;
            else if(pref=="ydis"&&n>=2&&ids[0]<nBatt&&ids[1]<T) ydis[ids[0]][ids[1]]=j;
            else if(pref=="ch"&&n>=2&&ids[0]<nBatt&&ids[1]<T) ch[ids[0]][ids[1]]=j;
            else if(pref=="dis"&&n>=2&&ids[0]<nBatt&&ids[1]<T) dis[ids[0]][ids[1]]=j;
            else if(pref=="soc"&&n>=2&&ids[0]<nBatt&&ids[1]<T) soc[ids[0]][ids[1]]=j;
            else if(pref=="dis_res"&&n>=2&&ids[0]<nBatt&&ids[1]<T) disRes[ids[0]][ids[1]]=j;
            else if(pref=="charge_relief"&&n>=2&&ids[0]<nBatt&&ids[1]<T) chargeRelief[ids[0]][ids[1]]=j;
            else if(pref=="charge_more"&&n>=2&&ids[0]<nBatt&&ids[1]<T) chargeMore[ids[0]][ids[1]]=j;
            else if(pref=="discharge_less"&&n>=2&&ids[0]<nBatt&&ids[1]<T) dischargeLess[ids[0]][ids[1]]=j;
        }

        // Batch candidates from batch columns
        batchCands.assign(nBatch, {});
        vector<int> batchZone(nBatch,-1);
        for (int j=0;j<m.num_cols;++j) {
            const string& cn=m.col_names[j];
            if (cn.rfind("batch[",0)!=0) continue;
            int ids[4]; int n=parse_bracket_ints(cn,ids,4); if(n<2)continue;
            BatchCand bc; bc.group=ids[0]; bc.start=ids[1]; bc.col=j;
            for (int p=m.col_ptr[j];p<m.col_ptr[j+1];++p) {
                int r=m.col_row[p]; const string& rn=m.row_names[r];
                if (rn.rfind("zone_balance[",0)==0) {
                    int ri[2]; parse_bracket_ints(rn,ri,2);
                    if (bc.zone<0) bc.zone=ri[0];
                    bc.impact.push_back({ri[1], -m.col_val[p]});
                }
            }
            for (auto &it:bc.impact) {
                int t=it.first; if(t<64) bc.maskLo |= (1ULL<<t); else bc.maskHi |= (1ULL<<(t-64));
            }
            std::sort(bc.impact.begin(),bc.impact.end());
            batchCands[bc.group].push_back(bc);
            if(bc.zone>=0) batchZone[bc.group]=bc.zone;
        }
        batchGroupZone=batchZone;
        for (auto &v:batchCands) std::sort(v.begin(),v.end(),[](const BatchCand&a,const BatchCand&b){return a.start<b.start;});
        batteryZone.assign(nBatt,-1);
        for(int i=0;i<nBatt;++i){
            int col=ch[i][0]; if(col<0) continue;
            for(int z=0;z<nZone;++z) for(int rr=0;rr<T;++rr){
                int row=zoneBal[z][rr]; if(row<0) continue;
                for(int pp=m.row_ptr[row];pp<m.row_ptr[row+1];++pp) if(m.row_col[pp]==col) batteryZone[i]=z;
                if(batteryZone[i]>=0) break;
            }
        }
        return true;
    }
};

// ===================== Structured solver =====================
struct UnitParams {
    double pmax=0, pmin=0, init=0;
    double shut=0, startup_hot=0, startup_cold=0;
    double A0=0,B0=0,A1=0,B1=0;
    double ramp_frac=0, ramp_dn_frac=0, pmin_frac=0;
    int min_up=1, min_down=1;
};

struct SolverOptions {
    bool debug = false;
    double deadline = 1e100;
    double attempt_deadline = 1e100;
    double attempt_hard_deadline = 1e100;
};

struct Solver {
    ModelView mv;
    vector<double> x, lo, hi;
    vector<char> row_dead;
    vector<UnitParams> up;
    vector<int> chosenBatch;
    vector<char> forceOn;
    vector<vector<char>> plannedU;
    bool use_planned_commit=false;
    vector<vector<double>> batchPenalty;
    vector<double> ucD, ucReserveR, ucDownR, ucZAllow;
    vector<vector<double>> ucDz;
    vector<double> failUpNeed, failDownNeed, failZoneNeed;
    vector<vector<double>> failUpZ, failDownZ;
    vector<int> failZoneTime;
    int lastFailT=-1, lastFailZ=-1, lastFailKind=0;
    double lastFailAmt=0.0;
    vector<vector<double>> lpuRes, lpdRes;
    vector<double> bestX;
    double bestObj=INF, lastUcScore=INF;
    bool haveBest=false;

    static double clampd(double v,double a,double b){ return v<a?a:(v>b?b:v); }

    double row_coef(int r, int c) const {
        double s=0; for(int p=mv.m.row_ptr[r];p<mv.m.row_ptr[r+1];++p) if(mv.m.row_col[p]==c) s+=mv.m.row_val[p];
        return s;
    }
    double row_rhs(int r) const { return r<0?0.0:mv.m.rhs[r]; }

    void fix(int j,double v) {
        if(j<0) return;
        double a=clampd(v,mv.m.lb[j],mv.m.ub[j]);
        // Preserve MPS fixed bounds exactly.
        if(mv.m.lb[j] >= mv.m.ub[j]-1e-12) a=mv.m.lb[j];
        x[j]=a; lo[j]=a; hi[j]=a;
    }

    bool extract_unit_params() {
        up.assign(mv.nThermal, {});
        for(int i=0;i<mv.nThermal;++i){
            // gen_lo -> pmin
            int r=mv.m.find_row(ModelView::nm2("gen_lo",i,0));
            int ui=mv.uIdx[i][0];
            if(r>=0 && ui>=0){ double c=row_coef(r,ui); if(c<0) up[i].pmin=-c; }
            r=mv.m.find_row(ModelView::nm2("gen_hi_start",i,0));
            if(r>=0 && ui>=0){ double c=row_coef(r,ui); if(c<0) up[i].pmax=-c; }
            int sl=mv.m.find_row(ModelView::nm2("startup_logic",i,0));
            if(sl>=0) up[i].init = (mv.m.rhs[sl] > 0.5) ? 1.0 : 0.0;
            // Offer rows
            for(int k=0;k<2;++k){
                int ro=mv.m.find_row(ModelView::nm3("offer",i,0,k));
                if(ro<0) continue;
                double A=0,B=0;
                for(int p=mv.m.row_ptr[ro];p<mv.m.row_ptr[ro+1];++p){
                    int j=mv.m.row_col[p]; double a=mv.m.row_val[p];
                    const string& cn=mv.m.col_names[j];
                    if(cn.rfind("u[",0)==0) A=-a;
                    else if(cn.rfind("p[",0)==0) B=-a;
                }
                if(k==0){up[i].A0=A;up[i].B0=B;}else{up[i].A1=A;up[i].B1=B;}
            }
            // Costs from objective
            if(mv.wIdx[i][0]>=0) up[i].shut=mv.m.cost[mv.wIdx[i][0]];
            if(mv.sigIdx[i][0][1]>=0) up[i].startup_hot=mv.m.cost[mv.sigIdx[i][0][1]];
            if(mv.sigIdx[i][0][0]>=0) up[i].startup_cold=mv.m.cost[mv.sigIdx[i][0][0]];
            // ramp fractions from ramp_up[i,1] / ramp_dn[i,1]
            r=mv.m.find_row(ModelView::nm2("ramp_up",i,1));
            if(r>=0 && mv.uIdx[i][0]>=0){
                double a=row_coef(r,mv.uIdx[i][0]);
                if(up[i].pmax>0) up[i].ramp_frac=-a/up[i].pmax;
            }
            r=mv.m.find_row(ModelView::nm2("ramp_dn",i,1));
            if(r>=0 && mv.uIdx[i][1]>=0){
                double a=row_coef(r,mv.uIdx[i][1]);
                if(up[i].pmax>0) up[i].ramp_dn_frac=-a/up[i].pmax;
            }
            if(up[i].ramp_frac<=0) up[i].ramp_frac=0.2;
            if(up[i].ramp_dn_frac<=0) up[i].ramp_dn_frac=up[i].ramp_frac;
            if(up[i].pmax>0) up[i].pmin_frac=up[i].pmin/up[i].pmax;
            // Extract minimum up/down window lengths from aggregate constraints.
            int du=1, dd=1;
            for(int t=0;t<mv.T;++t){
                int ru=mv.m.find_row(ModelView::nm2("min_up_agg",i,t));
                if(ru>=0){int cnt=0;for(int p=mv.m.row_ptr[ru];p<mv.m.row_ptr[ru+1];++p){const string&cn=mv.m.col_names[mv.m.row_col[p]];if(cn.rfind("v[",0)==0)cnt++;}du=std::max(du,cnt);}
                int rd=mv.m.find_row(ModelView::nm2("min_down_agg",i,t));
                if(rd>=0){int cnt=0;for(int p=mv.m.row_ptr[rd];p<mv.m.row_ptr[rd+1];++p){const string&cn=mv.m.col_names[mv.m.row_col[p]];if(cn.rfind("w[",0)==0)cnt++;}dd=std::max(dd,cnt);}
            }
            up[i].min_up=std::max(1,du);
            up[i].min_down=std::max(1,dd);
        }
        return true;
    }

    // Marginal segment curve for batch flattening: sorted slopes and cumulative capacities.
    struct Seg { double slope, cap; };
    vector<Seg> cost_segs;
    vector<double> seg_cum;
    void build_cost_curve(double alpha=0.0) {
        cost_segs.clear();
        for(int i=0;i<mv.nThermal;++i){
            auto &u=up[i];
            if(u.pmax<=u.pmin) continue;
            double pb = (fabs(u.B1-u.B0)>1e-12)?(u.A0-u.A1)/(u.B1-u.B0):(u.pmin+u.pmax)*0.5;
            pb=clampd(pb,u.pmin,u.pmax);
            if(pb>u.pmin+1e-9) cost_segs.push_back({0.25*u.B0, pb-u.pmin});
            if(u.pmax>pb+1e-9) cost_segs.push_back({0.25*u.B1, u.pmax-pb});
        }
        std::sort(cost_segs.begin(),cost_segs.end(),[](const Seg&a,const Seg&b){return a.slope<b.slope;});
        seg_cum.assign(cost_segs.size()+1,0);
        for(size_t k=0;k<cost_segs.size();++k) seg_cum[k+1]=seg_cum[k]+cost_segs[k].cap;
    }
    double approx_cost(double Q) const {
        if(Q<=0) return 0;
        double total_cap=seg_cum.empty()?0:seg_cum.back();
        double rem=Q, cost=0;
        for(size_t k=0;k<cost_segs.size();++k){
            double take=std::min(rem,cost_segs[k].cap);
            cost += take*cost_segs[k].slope;
            rem-=take; if(rem<=1e-12) break;
        }
        if(rem>0 && !cost_segs.empty()) cost += rem*cost_segs.back().slope;
        // Tiny smoothing to break ties toward flatter profiles.
        cost += 1e-5*Q*Q/std::max(1.0,total_cap);
        return cost;
    }

    bool init_thermal_schedule() {
        if((int)forceOn.size()!=mv.nU) forceOn.assign(mv.nU,0);
        for(int i=0;i<mv.nU;++i){
            double init=(i<mv.nThermal)?up[i].init:1.0;
            bool havePlanned=(use_planned_commit && i<(int)plannedU.size() && (int)plannedU[i].size()==mv.T);
            double base = (forceOn[i] || init>0.5 || i>=mv.nThermal) ? 1.0 : 0.0;
            vector<double> us(mv.T, base);
            for(int t=0;t<mv.T;++t){
                if(havePlanned) us[t]=plannedU[i][t]?1.0:0.0;
                int uj=mv.uIdx[i][t]; if(uj<0) continue;
                if(mv.m.lb[uj]>=mv.m.ub[uj]-1e-12) us[t]=mv.m.lb[uj];
                else us[t]=us[t];
            }
            // Resume after a forced outage when using the baseline all-day commitment.
            if(!havePlanned && base>0.5){
                bool seen_off=false;
                for(int t=0;t<mv.T;++t){
                    int uj=mv.uIdx[i][t];
                    if(uj>=0 && mv.m.lb[uj]>=mv.m.ub[uj]-1e-12 && mv.m.lb[uj]<0.5) seen_off=true;
                    if(seen_off && uj>=0 && mv.m.lb[uj]<mv.m.ub[uj]-1e-12) us[t]=1.0;
                }
            }
            double prev=init;
            for(int t=0;t<mv.T;++t){
                double ut=us[t];
                double vt=std::max(0.0,ut-prev), wt=std::max(0.0,prev-ut);
                double sg0=0,sg1=0;
                if(vt>0.5){
                    double recent=0;
                    for(int ss=std::max(0,t-32);ss<t;++ss) recent+=us[ss];
                    if(recent>0.5) sg1=1.0; else sg0=1.0;
                }
                if(mv.uIdx[i][t]>=0) fix(mv.uIdx[i][t],ut);
                if(mv.vIdx[i][t]>=0) fix(mv.vIdx[i][t],vt);
                if(mv.wIdx[i][t]>=0) fix(mv.wIdx[i][t],wt);
                if(mv.sigIdx[i][t][0]>=0) fix(mv.sigIdx[i][t][0],sg0);
                if(mv.sigIdx[i][t][1]>=0) fix(mv.sigIdx[i][t][1],sg1);
                prev=ut;
            }
        }
        return true;
    }

    // Initialize batches with packed earliest feasible starts.
    bool init_batches_greedy() {
        int G=mv.nBatch;
        chosenBatch.assign(G,-1);
        vector<uint64_t> usedLo(mv.nZone,0), usedHi(mv.nZone,0);
        for(int g=0;g<G;++g){
            int z=mv.batchGroupZone[g];
            if(z<0||z>=mv.nZone) return false;
            for(auto &c:mv.batchCands[g]){
                if((c.maskLo&usedLo[z])==0 && (c.maskHi&usedHi[z])==0){
                    chosenBatch[g]=c.col; usedLo[z]|=c.maskLo; usedHi[z]|=c.maskHi; break;
                }
            }
            if(chosenBatch[g]<0) return false;
        }
        return true;
    }

    // Coordinate descent to flatten total net demand.
    bool optimize_batches(const SolverOptions& opt, bool reset_start=false) {
        if(mv.nBatch<=0) return true;
        build_cost_curve();
        if(reset_start || (int)chosenBatch.size()!=mv.nBatch || chosenBatch[0]<0){
            if(!init_batches_greedy()) return false;
        }
        vector<double> Dsum(mv.T,0);
        for(int t=0;t<mv.T;++t) for(int z=0;z<mv.nZone;++z) {
            int r=mv.zoneBal[z][t]; if(r>=0) Dsum[t]+=mv.m.rhs[r];
        }
        auto get_zone_profile = [&](int z, vector<double>& out){
            out.assign(mv.T,0);
            for(int g=0;g<mv.nBatch;++g) if(mv.batchGroupZone[g]==z){
                int col=chosenBatch[g];
                for(auto &v:mv.batchCands[g]) if(v.col==col){
                    for(auto [t,p]:v.impact) out[t]+=p;
                    break;
                }
            }
        };
        if(opt.debug){
            vector<int> zc(mv.nZone,0); for(int g=0;g<mv.nBatch;++g){if(mv.batchGroupZone[g]>=0&&mv.batchGroupZone[g]<mv.nZone)zc[mv.batchGroupZone[g]]++;}
            fprintf(stderr,"[batch] nBatch=%d zones:",mv.nBatch); for(int z=0;z<mv.nZone;++z)fprintf(stderr," %d",zc[z]); fprintf(stderr,"\n");
        }
        for(int sweep=0;sweep<5;++sweep){
            bool changed=false;
            for(int z=0;z<mv.nZone;++z){
                if(opt.debug) fprintf(stderr,"[batch] sweep=%d zone=%d\n",sweep,z);
                vector<double> zoneProf(mv.T,0), totalProf(mv.T,0);
                for(int zz=0;zz<mv.nZone;++zz){
                    vector<double> tmp; get_zone_profile(zz,tmp);
                    for(int t=0;t<mv.T;++t) totalProf[t]+=tmp[t];
                }
                get_zone_profile(z,zoneProf);
                vector<double> baseNet(mv.T,0);
                for(int t=0;t<mv.T;++t) baseNet[t]=Dsum[t]+(totalProf[t]-zoneProf[t]);
                vector<int> groups;
                for(int g=0;g<mv.nBatch;++g) if(mv.batchGroupZone[g]==z) groups.push_back(g);
                int k=groups.size();
                if(k==0) continue;
                vector<vector<double>> gain(k);
                for(int gi=0;gi<k;++gi){
                    auto &cands=mv.batchCands[groups[gi]];
                    gain[gi].resize(cands.size());
                    int zg=mv.batchGroupZone[groups[gi]];
                    for(size_t ci=0;ci<cands.size();++ci){
                        double v=0;
                        for(auto [t,p]:cands[ci].impact) v += approx_cost(baseNet[t]+p)-approx_cost(baseNet[t]) + batchPenalty[zg][t]*p;
                        gain[gi][ci]=v;
                    }
                }
                double best=INF; vector<int> bestChoice(k,-1);
                const auto &g0=mv.batchCands[groups[0]];
                // Generic recursive enumeration with disjoint masks.
                vector<int> cur(k,-1);
                std::function<void(int,uint64_t,uint64_t,double)> dfs =
                    [&](int depth,uint64_t ml,uint64_t mh,double val){
                        if(val>=best) return;
                        if(depth==k){ best=val; bestChoice=cur; return; }
                        auto &cands=mv.batchCands[groups[depth]];
                        for(size_t ci=0;ci<cands.size();++ci){
                            auto &c=cands[ci];
                            if((c.maskLo&ml)||(c.maskHi&mh)) continue;
                            cur[depth]=(int)ci;
                            dfs(depth+1,ml|c.maskLo,mh|c.maskHi,val+gain[depth][ci]);
                        }
                    };
                dfs(0,0,0,0.0);
                if(bestChoice[0]>=0){
                    for(int gi=0;gi<k;++gi){
                        int oldc=chosenBatch[groups[gi]];
                        int newc=mv.batchCands[groups[gi]][bestChoice[gi]].col;
                        if(oldc!=newc){ chosenBatch[groups[gi]]=newc; changed=true; }
                    }
                }
                // update totalProf with new zone profile
                get_zone_profile(z,zoneProf);
                for(int t=0;t<mv.T;++t) totalProf[t]+=zoneProf[t]; // note totalProf already had old; fixed below
                // Actually totalProf currently had old contributions included; recompute cleanly next loop.
                vector<double> newTotal(mv.T,0);
                for(int zz=0;zz<mv.nZone;++zz){vector<double> tmp;get_zone_profile(zz,tmp);for(int t=0;t<mv.T;++t)newTotal[t]+=tmp[t];}
                totalProf=newTotal;
            }
            if(opt.debug && sweep==0){
                vector<double> total(mv.T,0); for(int zz=0;zz<mv.nZone;++zz){vector<double> tmp;get_zone_profile(zz,tmp);for(int t=0;t<mv.T;++t)total[t]+=tmp[t];}
                double mn=1e100,mx=-1e100; for(int t=0;t<mv.T;++t){double q=Dsum[t]+total[t];mn=std::min(mn,q);mx=std::max(mx,q);}
                fprintf(stderr,"[batch] sweep=%d net range=[%.1f,%.1f]\n",sweep,mn,mx);
            }
            if(!changed) break;
        }
        if(opt.debug) fprintf(stderr,"[batch] fixing cols\n");
        for(int g=0;g<mv.nBatch;++g){
            for(auto &c:mv.batchCands[g]) fix(c.col, c.col==chosenBatch[g]?1.0:0.0);
        }
        return true;
    }

    bool init_hydro_battery() {
        for(int i=0;i<mv.nHydro;++i){
            for(int h=0;h<24;++h) if(mv.waterHour[i][h]>=0) fix(mv.waterHour[i][h],1.0); // pump mode
            for(int t=0;t<mv.T;++t){
                if(mv.yhyd[i][t]>=0) fix(mv.yhyd[i][t],0.0);
                if(mv.ypump[i][t]>=0) fix(mv.ypump[i][t],1.0);
                int mid = (mv.zband[i][t][1]>=0)?1:0;
                for(int k=0;k<3;++k){
                    double vv=(k==mid)?1.0:0.0;
                    if(mv.zband[i][t][k]>=0) fix(mv.zband[i][t][k],vv);
                    if(mv.lamv[i][t][k]>=0) fix(mv.lamv[i][t][k],vv);
                    if(mv.qband[i][t][k]>=0) fix(mv.qband[i][t][k],0.0);
                }
            }
        }
        // Choose battery mode per zone/hour: charge when local minimum thermal output can
        // exceed local load, otherwise discharge/reserve mode.
        int H=std::max(1,mv.T/4), Z=mv.nZone;
        vector<vector<double>> bpz(Z, vector<double>(mv.T,0));
        for(int g=0;g<mv.nBatch;++g) if(chosenBatch[g]>=0){
            int z=mv.batchGroupZone[g]; if(z<0) continue;
            for(auto &c:mv.batchCands[g]) if(c.col==chosenBatch[g]){
                for(auto [t,p]:c.impact) bpz[z][t]+=p;
                break;
            }
        }
        vector<vector<double>> pminZ(Z, vector<double>(mv.T,0));
        for(int i=0;i<mv.nThermal;++i){
            int z=i%Z;
            for(int t=0;t<mv.T;++t){
                int uj=mv.uIdx[i][t]; if(uj<0) continue;
                double ut;
                if(mv.m.lb[uj]>=mv.m.ub[uj]-1e-12) ut=mv.m.lb[uj];
                else if(use_planned_commit && i<mv.nThermal && i<(int)plannedU.size() && (int)plannedU[i].size()==mv.T) ut=plannedU[i][t]?1.0:0.0;
                else ut=(forceOn[i]||up[i].init>0.5)?1.0:0.0;
                if(ut>0.5) pminZ[z][t]+=up[i].pmin;
            }
        }
        vector<vector<char>> chargeHourZ(Z, vector<char>(H,1));
        for(int z=0;z<Z;++z) for(int h=0;h<H;++h){
            bool charge=(h==0);
            for(int q=0;q<4 && 4*h+q<mv.T;++q){
                int t=4*h+q;
                double D=0; int r=mv.zoneBal[z][t]; if(r>=0) D=mv.m.rhs[r]+bpz[z][t];
                if(pminZ[z][t] > D + 1.0) charge=true;
            }
            chargeHourZ[z][h]=charge?1:0;
        }
        for(int i=0;i<mv.nBatt;++i){
            int bz=mv.batteryZone[i]; if(bz<0) bz=0;
            for(int h=0;h<H;++h) if(mv.batteryHour[i][h]>=0) fix(mv.batteryHour[i][h],chargeHourZ[bz][h]?1.0:0.0);
            for(int t=0;t<mv.T;++t){
                int h=t/4;
                bool cm=chargeHourZ[bz][h];
                if(mv.ych[i][t]>=0) fix(mv.ych[i][t],cm?1.0:0.0);
                if(mv.ydis[i][t]>=0) fix(mv.ydis[i][t],cm?0.0:1.0);
                if(mv.dis[i][t]>=0) fix(mv.dis[i][t],0.0);
                if(mv.dischargeLess[i][t]>=0) fix(mv.dischargeLess[i][t],0.0);
            }
        }
        for(int k=0;k<mv.nCurt;++k) for(int t=0;t<mv.T;++t) if(mv.curtIdx[k][t]>=0) x[mv.curtIdx[k][t]]=0.0;
        return true;
    }

    bool fix_remaining_integers() {
        for(int j=0;j<mv.m.num_cols;++j){
            if(!mv.m.is_int[j]) continue;
            if(lo[j]>=hi[j]-1e-12) continue;
            double v=std::round(x[j]);
            v=clampd(v,mv.m.lb[j],mv.m.ub[j]);
            fix(j,v);
        }
        return true;
    }

    int propagate_bounds(const SolverOptions& opt, int max_rounds=12) {
        int conflicts=0;
        for(int rnd=0;rnd<max_rounds;++rnd){
            bool changed=false;
            for(int r=0;r<mv.m.num_rows;++r){
                if(row_dead[r] || mv.m.row_type[r]=='N') continue;
                double fs=0; int nf=0, fj=-1; double fa=0;
                for(int p=mv.m.row_ptr[r];p<mv.m.row_ptr[r+1];++p){
                    int j=mv.m.row_col[p]; double a=mv.m.row_val[p];
                    if(lo[j]>=hi[j]-1e-11) fs+=a*lo[j];
                    else { nf++; fj=j; fa=a; }
                }
                if(nf==0){
                    if(fs<mv.m.row_lo[r]-1e-6 || fs>mv.m.row_hi[r]+1e-6){
                        conflicts++;
                        if(opt.debug) fprintf(stderr,"[prop] fixed conflict %s sum=%.6g [%.6g,%.6g]\n",mv.m.row_names[r].c_str(),fs,mv.m.row_lo[r],mv.m.row_hi[r]);
                    }
                    row_dead[r]=1; continue;
                }
                if(nf==1){
                    double nl,nu;
                    if(fa>0){
                        nl=(mv.m.row_lo[r]>-1e90)?(mv.m.row_lo[r]-fs)/fa:-INF;
                        nu=(mv.m.row_hi[r]< 1e90)?(mv.m.row_hi[r]-fs)/fa: INF;
                    } else {
                        nl=(mv.m.row_hi[r]< 1e90)?(mv.m.row_hi[r]-fs)/fa:-INF;
                        nu=(mv.m.row_lo[r]>-1e90)?(mv.m.row_lo[r]-fs)/fa: INF;
                    }
                    double oldl=lo[fj], oldu=hi[fj];
                    double nlo=std::max(oldl,nl), nhi=std::min(oldu,nu);
                    if(nlo>nhi+1e-6){
                        conflicts++;
                        if(opt.debug) fprintf(stderr,"[prop] conflict %s var=%s [%g,%g] vs [%g,%g]\n",mv.m.row_names[r].c_str(),mv.m.col_names[fj].c_str(),oldl,oldu,nl,nu);
                        nlo=nhi=clampd(0.5*(oldl+oldu),oldl,oldu);
                    }
                    if(nlo>oldl+1e-9 || nhi<oldu-1e-9){
                        changed=true; lo[fj]=nlo; hi[fj]=nhi;
                        x[fj]=clampd(x[fj],nlo,nhi);
                    }
                    row_dead[r]=1;
                }
            }
            if(!changed) break;
        }
        return conflicts;
    }

    // Compute total batch power profile from chosenBatch.
    vector<double> batch_profile() const {
        vector<double> prof(mv.T,0);
        for(int g=0;g<mv.nBatch;++g){
            int col=chosenBatch[g];
            for(auto &c:mv.batchCands[g]) if(c.col==col){
                for(auto [t,p]:c.impact) prof[t]+=p;
                break;
            }
        }
        return prof;
    }

    // Choose initially-off units to stay online all day so load, reserve, and zonal imports are feasible.
    void select_base_off_units(const SolverOptions& opt) {
        forceOn.assign(mv.nU,0);
        vector<double> bprof=batch_profile();
        vector<double> reserveR(mv.T,0);
        for(int t=0;t<mv.T;++t){
            int rr=mv.m.find_row(string("reserve_req[")+std::to_string(t)+"]");
            if(rr>=0) reserveR[t]=mv.m.rhs[rr];
        }
        double battRes=0.0; // charge-mode baseline: reserve capacity comes from thermal headroom
        int Z=mv.nZone;
        vector<vector<double>> Dz(Z, vector<double>(mv.T,0));
        vector<double> Dtot(mv.T,0), needTot(mv.T,0);
        for(int t=0;t<mv.T;++t){
            double sum=0;
            for(int z=0;z<Z;++z){
                int r=mv.zoneBal[z][t]; if(r>=0) Dz[z][t]=mv.m.rhs[r];
                sum+=Dz[z][t];
            }
            Dtot[t]=sum+bprof[t];
            needTot[t]=std::max(0.0, Dtot[t] + reserveR[t] + 0.08*bprof[t] - battRes);
        }
        auto planned_u=[&](int i,int t)->double{
            int uj=mv.uIdx[i][t]; if(uj<0) return 0.0;
            if(mv.m.lb[uj]>=mv.m.ub[uj]-1e-12) return mv.m.lb[uj];
            if(forceOn[i] || up[i].init>0.5) return 1.0;
            return 0.0;
        };
        auto unit_on_planned=[&](int i,int t)->double{ return planned_u(i,t); };
        auto unit_cap_planned=[&](int i,int t)->double{
            double ut=planned_u(i,t);
            if(ut<0.5) return 0.0;
            if(t==0){
                double init=up[i].init;
                if(init<0.5) return up[i].pmin; // start at minimum
                int rr=mv.m.find_row(ModelView::nm2("ramp_up",i,0));
                if(rr>=0 && mv.m.row_hi[rr]<1e90) return std::min(up[i].pmax, mv.m.row_hi[rr]);
                return up[i].pmax;
            }
            double prev=planned_u(i,t-1);
            double nxt=(t+1<mv.T)?planned_u(i,t+1):ut;
            bool starting=(ut>0.5 && prev<0.5);
            bool stopping_next=(ut>0.5 && nxt<0.5);
            if(starting||stopping_next) return up[i].pmin;
            return up[i].pmax;
        };
        const double allowance = 420.0;
        vector<pair<double,int>> cands;
        for(int i=0;i<mv.nThermal;++i){
            if(up[i].init>0.5) continue;
            double basecost = up[i].startup_cold + up[i].shut;
            basecost += mv.T * 0.25 * (up[i].A0 + up[i].B0*up[i].pmin);
            double score = basecost / std::max(1.0, up[i].pmax);
            cands.push_back({score,i});
        }
        std::sort(cands.begin(),cands.end());
        vector<vector<double>> DzWith(Z, vector<double>(mv.T,0));
        for(int z=0;z<Z;++z) for(int t=0;t<mv.T;++t) DzWith[z][t]=Dz[z][t];
        for(int g=0;g<mv.nBatch;++g) if(chosenBatch[g]>=0){
            int z=mv.batchGroupZone[g];
            for(auto &c:mv.batchCands[g]) if(c.col==chosenBatch[g]){
                for(auto [t,p]:c.impact) DzWith[z][t]+=p;
                break;
            }
        }
        int guard=0;
        while(guard++ < mv.nThermal){
            vector<double> capTot(mv.T,0);
            vector<vector<double>> capZ(Z, vector<double>(mv.T,0));
            for(int i=0;i<mv.nThermal;++i) for(int t=0;t<mv.T;++t){
                double c=unit_cap_planned(i,t); capTot[t]+=c; capZ[i%Z][t]+=c;
            }
            int worstZ=-1, worstT=-1; double worstGap=0;
            for(int t=0;t<mv.T;++t){
                double g=needTot[t]-capTot[t];
                if(g>worstGap){worstGap=g;worstT=t;worstZ=-1;}
            }
            for(int z=0;z<Z;++z) for(int t=1;t<mv.T;++t){
                double target=std::max(0.0, Dz[z][t]+bprof[t]/Z - allowance);
                // use actual zonal batch via recompute below
            }
            for(int z=0;z<Z;++z) for(int t=1;t<mv.T;++t){
                double g=DzWith[z][t]-allowance-capZ[z][t];
                if(g>worstGap){worstGap=g;worstT=t;worstZ=z;}
            }
            if(worstGap<=1e-6) break;
            int pick=-1;
            if(worstZ>=0){
                for(auto [sc,i]:cands) if(!forceOn[i] && i%Z==worstZ){pick=i;break;}
            }
            if(pick<0){
                for(auto [sc,i]:cands) if(!forceOn[i]){pick=i;break;}
            }
            if(pick<0) break;
            forceOn[pick]=1;
        }
        if(opt.debug){
            vector<int> zc(Z,0); int nadd=0;
            for(int i=0;i<mv.nThermal;++i) if(up[i].init<0.5&&forceOn[i]){nadd++;zc[i%Z]++;}
            double mn=1e100;int wt=-1;
            vector<double> capTot(mv.T,0);
            for(int i=0;i<mv.nThermal;++i)for(int t=0;t<mv.T;++t)capTot[t]+=unit_cap_planned(i,t);
            for(int t=0;t<mv.T;++t){double s=capTot[t]-needTot[t];if(s<mn){mn=s;wt=t;}}
            fprintf(stderr,"[commit] added=%d per_zone:",nadd);
            for(int x:zc)fprintf(stderr," %d",x);
            for(int i=0;i<mv.nThermal;++i) if(up[i].init<0.5&&forceOn[i]) fprintf(stderr," u%d",i);
            fprintf(stderr," global_min_slack=%.1f at t=%d\n",mn,wt);
            for(int z=0;z<Z;++z){
                double mns=1e100;int mt=-1;
                for(int t=1;t<mv.T;++t){
                    double cap=0;for(int i=z;i<mv.nThermal;i+=Z)cap+=unit_cap_planned(i,t);
                    double s=DzWith[z][t]-allowance-cap;if(s<mns){mns=s;mt=t;}
                }
                fprintf(stderr,"  z%d std::min(D-cap-allow)=%.1f at t=%d\n",z,mns,mt);
            }
        }
    }

    // Network precomputation and per-period injection solve.
    int nAng=0;
    vector<vector<double>> Binc, Mtheta, Ainv, Pptdf;
    struct Halfspace { vector<double> a; double b; }; // a.x <= b

    bool build_network(const SolverOptions& opt) {
        int Z=mv.nZone, L=mv.nLine;
        nAng=std::max(0,Z-1);
        Binc.assign(Z, vector<double>(L,0));
        for(int z=0;z<Z;++z){
            int r=mv.zoneBal[z][0]; if(r<0) return false;
            for(int p=mv.m.row_ptr[r];p<mv.m.row_ptr[r+1];++p){
                const string& cn=mv.m.col_names[mv.m.row_col[p]];
                if(cn.rfind("flow[",0)==0){int ids[2];parse_bracket_ints(cn,ids,2);if(ids[0]<L)Binc[z][ids[0]]=mv.m.row_val[p];}
            }
        }
        Mtheta.assign(L, vector<double>(nAng,0));
        for(int l=0;l<L;++l){
            int r=mv.flowDef[l][0]; if(r<0) return false;
            double aflow=1.0; vector<double> at(Z,0);
            for(int p=mv.m.row_ptr[r];p<mv.m.row_ptr[r+1];++p){
                const string& cn=mv.m.col_names[mv.m.row_col[p]];
                if(cn.rfind("flow[",0)==0) aflow=mv.m.row_val[p];
                else if(cn.rfind("theta[",0)==0){int ids[2];parse_bracket_ints(cn,ids,2);if(ids[0]<Z)at[ids[0]]=mv.m.row_val[p];}
            }
            for(int b=1;b<Z;++b) Mtheta[l][b-1] = -at[b]/aflow;
        }
        // BM = Binc * Mtheta (Z x nAng)
        vector<vector<double>> BM(Z, vector<double>(nAng,0));
        for(int z=0;z<Z;++z) for(int b=0;b<nAng;++b) for(int l=0;l<L;++l) BM[z][b]+=Binc[z][l]*Mtheta[l][b];
        // Invert leading nAng x nAng.
        Ainv.assign(nAng, vector<double>(nAng,0));
        if(nAng>0){
            vector<vector<double>> aug(nAng, vector<double>(2*nAng,0));
            for(int i=0;i<nAng;++i){
                for(int j=0;j<nAng;++j) aug[i][j]=BM[i][j];
                aug[i][nAng+i]=1.0;
            }
            for(int k=0;k<nAng;++k){
                int piv=k; for(int i=k+1;i<nAng;++i) if(fabs(aug[i][k])>fabs(aug[piv][k])) piv=i;
                if(fabs(aug[piv][k])<1e-12) return false;
                std::swap(aug[k],aug[piv]);
                double pv=aug[k][k]; for(int j=0;j<2*nAng;++j) aug[k][j]/=pv;
                for(int i=0;i<nAng;++i) if(i!=k){
                    double f=aug[i][k]; if(f==0) continue;
                    for(int j=0;j<2*nAng;++j) aug[i][j]-=f*aug[k][j];
                }
            }
            for(int i=0;i<nAng;++i) for(int j=0;j<nAng;++j) Ainv[i][j]=aug[i][nAng+j];
        }
        Pptdf.assign(L, vector<double>(nAng,0));
        for(int l=0;l<L;++l) for(int j=0;j<nAng;++j) for(int k=0;k<nAng;++k) Pptdf[l][j]+=Mtheta[l][k]*Ainv[k][j];
        return true;
    }

    // Build network halfspaces in Rred for every period.
    vector<vector<Halfspace>> net_cons_t;

    bool build_network_constraints(const SolverOptions& opt) {
        int Z=mv.nZone, L=mv.nLine, d=nAng;
        net_cons_t.assign(mv.T,{});
        for(int t=0;t<mv.T;++t){
            auto &cons=net_cons_t[t];
            // flow limits
            for(int l=0;l<L;++l){
                double lo=-INF, hi=INF;
                auto add_flow_bound = [&](int row){
                    if(row<0) return;
                    double af=1.0;
                    for(int p=mv.m.row_ptr[row];p<mv.m.row_ptr[row+1];++p){
                        const string&cn=mv.m.col_names[mv.m.row_col[p]];
                        if(cn.rfind("flow[",0)==0){int ids[2];parse_bracket_ints(cn,ids,2); if(ids[0]==l)af=mv.m.row_val[p];}
                    }
                    if(fabs(af)<1e-12) return;
                    double rl=mv.m.row_lo[row], rh=mv.m.row_hi[row];
                    double xl=-INF, xh=INF;
                    if(af>0){
                        if(rl>-1e90) xl=rl/af;
                        if(rh< 1e90) xh=rh/af;
                    } else {
                        if(rh< 1e90) xl=rh/af;
                        if(rl>-1e90) xh=rl/af;
                    }
                    lo=std::max(lo,xl);
                    hi=std::min(hi,xh);
                };
                add_flow_bound(mv.flowLim[l][t]);
                add_flow_bound(mv.flowLimLo[l][t]);
                vector<double> coeff=Pptdf[l];
                if(hi<1e90) cons.push_back({coeff,hi});
                if(lo>-1e90){ vector<double> neg(nAng); for(int j=0;j<nAng;++j)neg[j]=-coeff[j]; cons.push_back({neg,-lo}); }
            }
            // security constraints: scan all rows with prefix security_hi/security_lo and time t
            for(int r=0;r<mv.m.num_rows;++r){
                const string& rn=mv.m.row_names[r];
                if(rn.rfind("security_hi[",0)!=0 && rn.rfind("security_lo[",0)!=0) continue;
                int ids[3]; if(parse_bracket_ints(rn,ids,3)<3 || ids[2]!=t) continue;
                vector<double> coeff(nAng,0);
                for(int p=mv.m.row_ptr[r];p<mv.m.row_ptr[r+1];++p){
                    const string& cn=mv.m.col_names[mv.m.row_col[p]];
                    if(cn.rfind("flow[",0)==0){
                        int fi[2];parse_bracket_ints(cn,fi,2);
                        if(fi[0]<L){double a=mv.m.row_val[p];for(int j=0;j<nAng;++j)coeff[j]+=a*Pptdf[fi[0]][j];}
                    }
                }
                double lo=mv.m.row_lo[r], hi=mv.m.row_hi[r];
                if(hi<1e90) cons.push_back({coeff,hi});
                if(lo>-1e90){ for(int j=0;j<nAng;++j)coeff[j]=-coeff[j]; cons.push_back({coeff,-lo}); }
            }
        }
        return true;
    }

    bool unit_ramp_bounds(int i,int t,double& ru,double& rd) const {
        if(t<=0) return false;
        int rup=mv.m.find_row(ModelView::nm2("ramp_up",i,t));
        int rdn=mv.m.find_row(ModelView::nm2("ramp_dn",i,t));
        ru=INF; rd=INF;
        auto analyze=[&](int r,double& cpcur,double& cpprev,double& rhs){
            cpcur=cpprev=rhs=0;
            if(r<0) return;
            if(mv.m.row_hi[r]>=1e90) return;
            double fs=0;
            int ccur=mv.pIdx[i][t], cprev=mv.pIdx[i][t-1];
            for(int p=mv.m.row_ptr[r];p<mv.m.row_ptr[r+1];++p){
                int c=mv.m.row_col[p]; double a=mv.m.row_val[p];
                if(c==ccur) cpcur+=a;
                else if(c==cprev) cpprev+=a;
                else fs+=a*x[c];
            }
            rhs=mv.m.row_hi[r]-fs;
        };
        double a,b,rhs;
        analyze(rup,a,b,rhs);
        if(fabs(a)>1e-12) ru=rhs/a; // ramp_up row is p_cur - p_prev <= ru
        analyze(rdn,a,b,rhs);
        if(fabs(b)>1e-12) rd=rhs/b; // ramp_dn row is p_prev - p_cur <= rd
        return std::isfinite(ru) && std::isfinite(rd) && ru>=-1e-9 && rd>=-1e-9;
    }

    struct GlobalHS {
        vector<int> idx;
        vector<double> a;
        vector<double> corr;
        double b;
        int t=-1, z=-1, kind=0; // 0 network, 1 box, 2 abs relation, 3 temporal
    };

    bool solve_network_targets(vector<vector<double>>& S_target, vector<vector<double>>& Rfull,
                               vector<vector<double>>& pumpUsed, vector<vector<double>>& chargeUsed,
                               const SolverOptions& opt) {
        int Z=mv.nZone,L=mv.nLine,d=nAng;
        vector<double> bprof=batch_profile();
        vector<int> pumpZone(mv.nHydro,-1);
        for(int i=0;i<mv.nHydro;++i){
            int col=mv.pumpIdx[i][0]; if(col<0) continue;
            for(int z=0;z<Z;++z) for(int p=mv.m.row_ptr[mv.zoneBal[z][0]];p<mv.m.row_ptr[mv.zoneBal[z][0]+1];++p)
                if(mv.m.row_col[p]==col) pumpZone[i]=z;
        }
        S_target.assign(Z, vector<double>(mv.T,0));
        Rfull.assign(Z, vector<double>(mv.T,0));
        pumpUsed.assign(mv.nHydro, vector<double>(mv.T,0));
        chargeUsed.assign(mv.nBatt, vector<double>(mv.T,0));

        vector<vector<double>> D(mv.T, vector<double>(Z,0));
        vector<vector<double>> zlo(mv.T, vector<double>(Z,0)), zhi(mv.T, vector<double>(Z,0));
        vector<vector<double>> pcap(mv.T, vector<double>(Z,0)), ccap(mv.T, vector<double>(Z,0));
        for(int t=0;t<mv.T;++t){
            for(int z=0;z<Z;++z){int r=mv.zoneBal[z][t]; if(r>=0)D[t][z]=mv.m.rhs[r];}
            for(int g=0;g<mv.nBatch;++g) if(chosenBatch[g]>=0 && mv.batchGroupZone[g]>=0){
                int z=mv.batchGroupZone[g];
                for(auto &c:mv.batchCands[g]) if(c.col==chosenBatch[g]){
                    for(auto [tt,p]:c.impact) if(tt==t) D[t][z]+=p;
                    break;
                }
            }
            for(int z=0;z<Z;++z) for(int i=z;i<mv.nThermal;i+=Z){
                int c=mv.pIdx[i][t]; if(c>=0){zlo[t][z]+=lo[c];zhi[t][z]+=hi[c];}
            }
            for(int i=0;i<mv.nHydro;++i){
                int z=pumpZone[i]; if(z<0) continue;
                int c=mv.pumpIdx[i][t]; if(c>=0 && hi[c]>lo[c]) pcap[t][z]+=std::max(0.0,hi[c]);
            }
            for(int b=0;b<mv.nBatt;++b){
                int z=mv.batteryZone[b]; if(z<0) continue;
                int c=mv.ch[b][t]; if(c>=0 && hi[c]>lo[c]) ccap[t][z]+=std::max(0.0,hi[c]);
            }
        }

        // Exact per-unit forward/backward reachability intervals across the horizon.
        vector<vector<double>> reachLo(mv.nThermal, vector<double>(mv.T,0)), reachHi(mv.nThermal, vector<double>(mv.T,0));
        vector<vector<double>> Slo(mv.T, vector<double>(Z,0)), Shi(mv.T, vector<double>(Z,0));
        for(int i=0;i<mv.nThermal;++i){
            vector<double> fl(mv.T),fh(mv.T),bl(mv.T),bh(mv.T);
            int p0=mv.pIdx[i][0];
            if(p0<0){ for(int t=0;t<mv.T;++t){fl[t]=fh[t]=bl[t]=bh[t]=0;} }
            else {
                fl[0]=lo[p0]; fh[0]=hi[p0];
                for(int t=1;t<mv.T;++t){
                    int pc=mv.pIdx[i][t];
                    double ru=INF,rd=INF; unit_ramp_bounds(i,t,ru,rd);
                    double nl=lo[pc], nh=hi[pc];
                    if(std::isfinite(rd)) nl=std::max(nl, fl[t-1]-rd);
                    if(std::isfinite(ru)) nh=std::min(nh, fh[t-1]+ru);
                    if(nl>nh+1e-6){ if(opt.debug)fprintf(stderr,"[reach] forward conflict unit=%d t=%d %.3f>%.3f\n",i,t,nl,nh); lastFailT=t;lastFailZ=i%Z;return false; }
                    fl[t]=nl;fh[t]=nh;
                }
                int pT=mv.pIdx[i][mv.T-1];
                bl[mv.T-1]=lo[pT];bh[mv.T-1]=hi[pT];
                for(int t=mv.T-2;t>=0;--t){
                    int pc=mv.pIdx[i][t];
                    double ru=INF,rd=INF; unit_ramp_bounds(i,t+1,ru,rd);
                    double nl=lo[pc], nh=hi[pc];
                    if(std::isfinite(ru)) nl=std::max(nl, bl[t+1]-ru);
                    if(std::isfinite(rd)) nh=std::min(nh, bh[t+1]+rd);
                    if(nl>nh+1e-6){ if(opt.debug)fprintf(stderr,"[reach] backward conflict unit=%d t=%d %.3f>%.3f\n",i,t,nl,nh); lastFailT=t;lastFailZ=i%Z;return false; }
                    bl[t]=nl;bh[t]=nh;
                }
            }
            for(int t=0;t<mv.T;++t){
                double nl=std::max(fl[t],bl[t]), nh=std::min(fh[t],bh[t]);
                if(nl>nh+1e-6){nl=nh=0.5*(nl+nh);}
                reachLo[i][t]=nl; reachHi[i][t]=nh;
                Slo[t][i%Z]+=nl; Shi[t][i%Z]+=nh;
            }
        }

        int NR=mv.T*d, NS=mv.T*Z, N=NR+NS;
        auto Ridx=[&](int t,int j){return t*d+j;};
        auto Sidx=[&](int t,int z){return NR+t*Z+z;};
        auto add_hs=[&](vector<pair<int,double>> terms,double b,int t,int z,int kind, vector<GlobalHS>& ghs){
            if(terms.empty()) return;
            std::sort(terms.begin(),terms.end());
            vector<int> idx; vector<double> aa;
            for(size_t k=0;k<terms.size();){
                int v=terms[k].first; double s=0;
                while(k<terms.size()&&terms[k].first==v){s+=terms[k].second;++k;}
                if(fabs(s)>1e-14){idx.push_back(v);aa.push_back(s);}
            }
            if(idx.empty()) return;
            GlobalHS h; h.idx=std::move(idx); h.a=std::move(aa); h.corr.assign(h.idx.size(),0); h.b=b;h.t=t;h.z=z;h.kind=kind;
            ghs.push_back(std::move(h));
        };
        vector<GlobalHS> ghs;
        ghs.reserve(mv.T*(net_cons_t[0].size()+4*Z+2*Z)+2*mv.T*Z);

        // Network constraints on R.
        for(int t=0;t<mv.T;++t){
            int base=t*d;
            for(const auto& c:net_cons_t[t]){
                vector<pair<int,double>> terms;
                for(int j=0;j<d;++j) if(fabs(c.a[j])>1e-14) terms.push_back({base+j,c.a[j]});
                add_hs(std::move(terms),c.b,t,-1,0,ghs);
            }
        }
        // S box, and relation absorb = S - D + R in [0, pcap+ccap].
        for(int t=0;t<mv.T;++t){
            for(int z=0;z<Z;++z){
                double Acap=pcap[t][z]+ccap[t][z];
                vector<pair<int,double>> rz;
                if(z<d) rz.push_back({Ridx(t,z),1.0});
                else for(int j=0;j<d;++j) rz.push_back({Ridx(t,j),-1.0});

                // S >= zlo
                add_hs({{Sidx(t,z),-1.0}}, -Slo[t][z], t,z,1,ghs);
                // S <= zhi
                add_hs({{Sidx(t,z), 1.0}},  Shi[t][z], t,z,1,ghs);

                // absorb >= 0:  S - D + R >= 0  => -S - R <= -D
                vector<pair<int,double>> rel;
                rel.push_back({Sidx(t,z),-1.0});
                for(auto [j,a]:rz) rel.push_back({j,-a});
                add_hs(rel,-D[t][z],t,z,2,ghs);
                // absorb <= Acap: S + R <= D + Acap
                rel.clear();
                rel.push_back({Sidx(t,z),1.0});
                for(auto [j,a]:rz) rel.push_back({j,a});
                add_hs(rel,D[t][z]+Acap,t,z,2,ghs);
            }
        }

        // Exact aggregate two-period ramp polygon on S.
        for(int t=1;t<mv.T;++t){
            for(int z=0;z<Z;++z){
                double A=0,Bsum=0,C=0,Dfree=0,UpSum=0,LpSum=0;
                for(int i=z;i<mv.nThermal;i+=Z){
                    int pc=mv.pIdx[i][t], pp=mv.pIdx[i][t-1];
                    if(pc<0||pp<0) continue;
                    double Lp=reachLo[i][t-1],Up=reachHi[i][t-1],Lc=reachLo[i][t],Uc=reachHi[i][t];
                    double ru=INF,rd=INF;
                    unit_ramp_bounds(i,t,ru,rd);
                    if(!std::isfinite(ru)) ru=INF;
                    if(!std::isfinite(rd)) rd=INF;
                    double base0=std::max(Lc, (std::isfinite(rd)?Lp-rd:-INF));
                    double freeUp=std::max(0.0, std::min(Up, (std::isfinite(rd)?Lc+rd:INF)) - Lp);
                    double baseMax=std::min(Uc, (std::isfinite(ru)?Up+ru:INF));
                    double freeDn=std::max(0.0, Up - std::max(Lp, (std::isfinite(ru)?Uc-ru:-INF)));
                    A+=base0; Bsum+=Lp+freeUp; C+=baseMax; Dfree+=freeDn;
                    UpSum+=Up; LpSum+=Lp;
                }
                // S_t >= A
                add_hs({{Sidx(t,z),-1.0}},-A,t,z,3,ghs);
                // S_t <= C
                add_hs({{Sidx(t,z), 1.0}}, C,t,z,3,ghs);
                // S_t - S_{t-1} >= A - Bsum
                add_hs({{Sidx(t-1,z),1.0},{Sidx(t,z),-1.0}}, -(A-Bsum), t,z,3,ghs);
                // S_t - S_{t-1} <= C + Dfree - UpSum
                add_hs({{Sidx(t-1,z),-1.0},{Sidx(t,z),1.0}}, C+Dfree-UpSum, t,z,3,ghs);
            }
        }

        vector<double> vv(N,0.0);
        int M=ghs.size();
        // Warm start at minimal absorption: choose thermal totals close to demand with sum S = sum D when possible.
        for(int t=0;t<mv.T;++t){
            vector<double> S(Z), R(Z,0);
            double Dtot=0,Ltot=0,Utot=0,Atot=0;
            for(int z=0;z<Z;++z){Dtot+=D[t][z];Ltot+=Slo[t][z];Utot+=Shi[t][z];Atot+=pcap[t][z]+ccap[t][z];}
            if(Dtot<Ltot){
                for(int z=0;z<Z;++z) S[z]=Slo[t][z];
                double need=Ltot-Dtot, rem=need;
                for(int z=0;z<Z;++z){
                    double cap=pcap[t][z]+ccap[t][z];
                    double take=std::min(rem,cap);
                    R[z]=D[t][z]-S[z]+take; rem-=take;
                }
                // If no absorption capacity, still leave residual for Dykstra to flag.
            } else if(Dtot>Utot){
                for(int z=0;z<Z;++z){S[z]=Shi[t][z];R[z]=D[t][z]-S[z];}
                // Global deficit: baseline has no discharge; Dykstra will flag infeasibility.
            } else {
                for(int z=0;z<Z;++z)S[z]=clampd(D[t][z],Slo[t][z],Shi[t][z]);
                double sumS=0;for(int z=0;z<Z;++z)sumS+=S[z];
                double rem=Dtot-sumS;
                if(rem>0){
                    for(int z=0;z<Z&&rem>1e-10;++z){
                        double add=std::min(rem,Shi[t][z]-S[z]);S[z]+=add;rem-=add;
                    }
                } else if(rem<0){
                    rem=-rem;
                    for(int z=0;z<Z&&rem>1e-10;++z){
                        double sub=std::min(rem,S[z]-Slo[t][z]);S[z]-=sub;rem-=sub;
                    }
                }
                for(int z=0;z<Z;++z) R[z]=D[t][z]-S[z];
            }
            // Ensure R sums to zero by folding any leftover into the reference-injected last coordinate.
            double rsum=0;for(int z=0;z<Z;++z)rsum+=R[z];
            // If absorption was capped, shift residual into S last zone is impossible; leave R sum and let projection handle.
            for(int z=0;z<Z;++z) vv[Sidx(t,z)]=S[z];
            for(int j=0;j<d;++j) vv[Ridx(t,j)]=R[j];
        }
        double maxv=INF; int worstK=-1; int iters=0;
        for(iters=0;iters<40000;++iters){
            if((iters%20)==0){
                maxv=0;worstK=-1;
                for(int k=0;k<M;++k){
                    auto &h=ghs[k]; double val=0;
                    for(size_t q=0;q<h.idx.size();++q) val+=h.a[q]*vv[h.idx[q]];
                    double v=val-h.b;
                    if(v>maxv){maxv=v;worstK=k;}
                }
                if(maxv<1e-7) break;
            }
            for(int k=0;k<M;++k){
                auto &h=ghs[k];
                double val=0,den=0;
                for(size_t q=0;q<h.idx.size();++q){
                    double x=vv[h.idx[q]]+h.corr[q];
                    val+=h.a[q]*x; den+=h.a[q]*h.a[q];
                }
                if(den>1e-24 && val>h.b){
                    double sh=(val-h.b)/den;
                    for(size_t q=0;q<h.idx.size();++q){
                        int j=h.idx[q]; double old=vv[j]+h.corr[q]; double y=old-h.a[q]*sh;
                        h.corr[q]=old-y; vv[j]=y;
                    }
                } else {
                    for(double &c:h.corr) c=0.0;
                }
            }
        }
        maxv=0;worstK=-1;
        for(int k=0;k<M;++k){
            auto &h=ghs[k]; double val=0;
            for(size_t q=0;q<h.idx.size();++q) val+=h.a[q]*vv[h.idx[q]];
            double v=val-h.b;
            if(v>maxv){maxv=v;worstK=k;}
        }
        if(maxv>1e-5){
            if(opt.debug){
                auto &h=ghs[worstK];
                fprintf(stderr,"[net-global] INFEAS residual=%.6g iters=%d kind=%d t=%d z=%d b=%.3f\\n",maxv,iters,h.kind,h.t,h.z,h.b);
            }
            if(worstK>=0){lastFailT=ghs[worstK].t;lastFailZ=ghs[worstK].z;} else {lastFailT=-1;lastFailZ=-1;}
            return false;
        }
        if(opt.debug) fprintf(stderr,"[net-global] solved residual=%.3g iters=%d constraints=%d\\n",maxv,iters,M);

        for(int t=0;t<mv.T;++t){
            vector<double> R(Z,0);
            for(int j=0;j<d;++j) R[j]=vv[Ridx(t,j)];
            double sum=0;for(int j=0;j<d;++j)sum+=R[j];
            R[Z-1]=-sum;
            for(int z=0;z<Z;++z){
                Rfull[z][t]=R[z];
                double S=vv[Sidx(t,z)];
                S=clampd(S,zlo[t][z]-1e-7,zhi[t][z]+1e-7);
                S_target[z][t]=S;
                double absorb=S-D[t][z]+R[z];
                if(absorb<0 && absorb>-1e-6) absorb=0;
                if(absorb<0){
                    if(opt.debug) fprintf(stderr,"[net-global] neg absorb t=%d z=%d %.6g\\n",t,z,absorb);
                    lastFailT=t;lastFailZ=z;return false;
                }
                double pw=std::min(absorb,pcap[t][z]);
                double rem=pw;
                for(int i=0;i<mv.nHydro;++i) if(pumpZone[i]==z){
                    int c=mv.pumpIdx[i][t]; if(c<0) continue;
                    double cap=std::max(0.0,hi[c]);
                    double take=std::min(rem,cap);
                    pumpUsed[i][t]=take; rem-=take;
                }
                double needCh=std::max(0.0,absorb-pw);
                for(int b=0;b<mv.nBatt;++b) if(mv.batteryZone[b]==z){
                    int c=mv.ch[b][t]; if(c<0) continue;
                    double cap=std::max(0.0,hi[c]);
                    double take=std::min(needCh,cap);
                    chargeUsed[b][t]=take; needCh-=take;
                }
                if(needCh>1e-5){if(opt.debug)fprintf(stderr,"[net-global] absorb short t=%d z=%d %.6g\\n",t,z,needCh);lastFailT=t;lastFailZ=z;return false;}
            }
        }
        return true;
    }

    bool solve_zone_dispatch(const vector<vector<double>>& S_target, const SolverOptions& opt) {
        int Z=mv.nZone;
        for(int z=0;z<Z;++z){
            if(opt.debug) fprintf(stderr,"[disp] start z=%d\n",z);
            // collect free p vars
            vector<int> pcols; vector<pair<int,int>> pivots;
            vector<int> pmap(mv.m.num_cols,-1);
            for(int i=z;i<mv.nThermal;i+=Z) for(int t=0;t<mv.T;++t){
                int c=mv.pIdx[i][t];
                if(c>=0 && lo[c]<hi[c]-1e-10){ pmap[c]=(int)pcols.size(); pcols.push_back(c); pivots.push_back({i,t}); }
            }
            SmallLP lp; lp.n=pcols.size();
            lp.lb.resize(lp.n); lp.ub.resize(lp.n); lp.c.assign(lp.n,0.0); lp.init.resize(lp.n);
            for(int j=0;j<lp.n;++j){lp.lb[j]=lo[pcols[j]]; lp.ub[j]=hi[pcols[j]];}
            // time sum rows and warm-start
            vector<double> fixedp(mv.T,0);
            for(int i=z;i<mv.nThermal;i+=Z) for(int t=0;t<mv.T;++t){
                int c=mv.pIdx[i][t];
                if(c>=0 && lo[c]>=hi[c]-1e-10) fixedp[t]+=x[c];
            }
            for(int t=0;t<mv.T;++t){
                vector<pair<int,double>> terms;
                double sumlo=0,sumhi=0;
                for(int j=0;j<lp.n;++j) if(pivots[j].second==t){
                    terms.push_back({j,1.0}); sumlo+=lp.lb[j]; sumhi+=lp.ub[j];
                }
                double target=S_target[z][t]-fixedp[t];
                if(terms.empty()){
                    if(fabs(target)>1e-6){ if(opt.debug)fprintf(stderr,"[disp] z=%d t=%d no free p target=%.6g\n",z,t,target); lastFailT=t; lastFailZ=z; return false; }
                    continue;
                }
                if(target<sumlo-1e-6 || target>sumhi+1e-6){
                    if(opt.debug) fprintf(stderr,"[disp] z=%d t=%d target %.3f outside [%.3f,%.3f]\n",z,t,target,sumlo,sumhi);
                    lastFailT=t; lastFailZ=z; return false;
                }
                target=clampd(target,sumlo,sumhi);
                lp.rows.push_back(terms); lp.rlo.push_back(target); lp.rhi.push_back(target);
                double alpha=(sumhi-sumlo>1e-12)?(target-sumlo)/(sumhi-sumlo):0.0;
                for(auto [j,a]:terms) lp.init[j]=clampd(lp.lb[j]+alpha*(lp.ub[j]-lp.lb[j]),lp.lb[j],lp.ub[j]);
            }
            // ramp rows
            for(int r=0;r<mv.m.num_rows;++r){
                if(row_dead[r]) continue;
                const string& rn=mv.m.row_names[r];
                if(rn.rfind("ramp_up[",0)!=0 && rn.rfind("ramp_dn[",0)!=0) continue;
                double fs=0; vector<pair<int,double>> terms; bool ok=true;
                for(int p=mv.m.row_ptr[r];p<mv.m.row_ptr[r+1];++p){
                    int c=mv.m.row_col[p]; double a=mv.m.row_val[p];
                    if(lo[c]>=hi[c]-1e-11) fs+=a*x[c];
                    else if(pmap[c]>=0) terms.push_back({pmap[c],a});
                    else {ok=false;break;}
                }
                if(!ok||terms.empty()) continue;
                double rlo=(mv.m.row_lo[r]>-1e90)?mv.m.row_lo[r]-fs:-INF;
                double rhi=(mv.m.row_hi[r]< 1e90)?mv.m.row_hi[r]-fs: INF;
                // verify these are indeed p-only rows belonging to this zone
                lp.rows.push_back(terms); lp.rlo.push_back(rlo); lp.rhi.push_back(rhi);
            }
            lp.m=lp.rows.size();
            if(opt.debug && z==0){
                int ntim=0; for(int t=0;t<mv.T;++t){bool has=false;for(int j=0;j<lp.n;++j)if(pivots[j].second==t){has=true;break;} if(has)ntim++;}
                vector<double> ru(mv.T,0),rd(mv.T,0),sbound(mv.T,0);
                for(int t=0;t<mv.T;++t){for(int j=0;j<lp.n;++j)if(pivots[j].second==t && t<ntim){}}
                // time-sum rows are the first ntim rows in lp
                for(int ri=ntim;ri<lp.m;++ri){
                    if(lp.rows[ri].size()!=2)continue;
                    int j1=lp.rows[ri][0].first,j2=lp.rows[ri][1].first;
                    double a1=lp.rows[ri][0].second,a2=lp.rows[ri][1].second;
                    int t1=pivots[j1].second,t2=pivots[j2].second;
                    if(t2==t1+1 && a1==-1 && a2==1) ru[t2]+=lp.rhi[ri];
                    else if(t1==t2+1 && a1==1 && a2==-1) rd[t1]+=lp.rhi[ri];
                }
                fprintf(stderr,"[disp] z0 S[0..3]=%.2f %.2f %.2f %.2f\n",S_target[0][0],S_target[0][1],S_target[0][2],S_target[0][3]);
                fprintf(stderr,"[disp] z0 S&ramp around jumps:\n");
                for(int t=1;t<mv.T;++t){double jump=S_target[0][t]-S_target[0][t-1]; if(jump>ru[t]+1e-6||-jump>rd[t]+1e-6)fprintf(stderr," t=%d S=%.1f jump=%.1f ru=%.1f rd=%.1f\n",t,S_target[0][t],jump,ru[t],rd[t]);}
            }
            if(opt.debug) fprintf(stderr,"[disp] calling pdhg z=%d n=%d m=%d\n",z,lp.n,lp.m);
            SmallResult sr=solve_small_pdhg(lp, 80000, 0.0);
            if(opt.debug) fprintf(stderr,"[disp] z=%d vars=%d rows=%d iters=%d viol=%.3g\n",z,lp.n,lp.m,sr.iters,sr.max_row_viol);
            if(sr.max_row_viol>1e-6){
                if(opt.debug){
                    fprintf(stderr,"[disp] FAILED z=%d viol=%.6g; top rows:\n",z,sr.max_row_viol);
                    vector<pair<double,int>> vv;
                    for(int ri=0;ri<lp.m;++ri){
                        double a=0;for(auto [j,v]:lp.rows[ri])a+=v*sr.x[j];
                        double e=std::max(0.0,std::max(lp.rlo[ri]-a,a-lp.rhi[ri]));
                        if(e>1e-5)vv.push_back({-e,ri});
                    }
                    std::sort(vv.begin(),vv.end());
                    for(size_t k=0;k<std::min<size_t>(12,vv.size());++k){
                        int ri=vv[k].second; double a=0;for(auto [j,v]:lp.rows[ri])a+=v*sr.x[j];
                        fprintf(stderr,"  e=%.4g ri=%d n=%zu act=%.4g [%.4g,%.4g]\n",-vv[k].first,ri,lp.rows[ri].size(),a,lp.rlo[ri],lp.rhi[ri]);
                    }
                }
                lastFailT=-1;lastFailZ=z; return false;
            }
            for(int j=0;j<lp.n;++j) x[pcols[j]]=sr.x[j];
        }
        return true;
    }

    void set_network_variables(const vector<vector<double>>& Rfull) {
        int Z=mv.nZone,L=mv.nLine,d=nAng;
        for(int t=0;t<mv.T;++t){
            vector<double> Rred(d);
            for(int j=0;j<d;++j) Rred[j]=Rfull[j][t];
            vector<double> theta(d,0);
            for(int i=0;i<d;++i) for(int j=0;j<d;++j) theta[i]+=Ainv[i][j]*Rred[j];
            int c0=mv.m.find_col(ModelView::nm2("theta",0,t));
            if(c0>=0) x[c0]=0.0;
            for(int b=1;b<Z;++b){ int c=mv.m.find_col(ModelView::nm2("theta",b,t)); if(c>=0)x[c]=theta[b-1]; }
            for(int l=0;l<L;++l){
                double fl=0; for(int k=0;k<d;++k) fl+=Mtheta[l][k]*theta[k];
                int c=mv.m.find_col(ModelView::nm2("flow",l,t)); if(c>=0)x[c]=fl;
            }
        }
    }

    void complete_continuous(const vector<vector<double>>& pumpUsed, const vector<vector<double>>& chargeUsed) {
        // Set hydro pumps first.
        for(int i=0;i<mv.nHydro;++i) for(int t=0;t<mv.T;++t){
            int c=mv.pumpIdx[i][t]; if(c>=0) x[c]=pumpUsed[i][t];
        }
        // Thermal reserves, downward capacity, and fuel.
        for(int i=0;i<mv.nThermal;++i){
            for(int t=0;t<mv.T;++t){
                int pc=mv.pIdx[i][t]; if(pc<0) continue;
                double p=x[pc];
                int rr=mv.m.find_row(ModelView::nm2("reserve_ru",i,t));
                double ru_rhs=(rr>=0)?mv.m.rhs[rr]:0.1*up[i].pmax;
                int rc=mv.rIdx[i][t];
                if(rc>=0){
                    double r=std::min(hi[rc], p+ru_rhs);
                    r=std::max(r, std::max(lo[rc], p));
                    x[rc]=r;
                }
                int dc=mv.tdIdx[i][t];
                if(dc>=0){
                    double d=std::max(lo[dc], p-ru_rhs);
                    d=std::min(d,p);
                    x[dc]=d;
                }
                int fc=mv.fuelIdx[i][t];
                if(fc>=0){
                    double u=x[mv.uIdx[i][t]];
                    double f0=up[i].A0*u+up[i].B0*p;
                    double f1=up[i].A1*u+up[i].B1*p;
                    x[fc]=std::max(0.0,std::max(f0,f1));
                }
            }
        }
        // Hydro spill from water balance, upstream to downstream.
        for(int i=0;i<mv.nHydro;++i){
            for(int t=0;t<mv.T;++t){
                int r=mv.hydBal[i][t]; if(r<0) continue;
                int sc=mv.spillIdx[i][t]; if(sc<0) continue;
                double acc=0, asc=0;
                for(int p=mv.m.row_ptr[r];p<mv.m.row_ptr[r+1];++p){
                    int c=mv.m.row_col[p]; double a=mv.m.row_val[p];
                    if(c==sc) asc+=a; else acc+=a*x[c];
                }
                if(fabs(asc)>1e-12) x[sc]=(mv.m.rhs[r]-acc)/asc;
            }
        }
        // Set battery charging and SOC trajectories, then reserve variables.
        for(int i=0;i<mv.nBatt;++i){
            double socPrev=418.0;
            int r0=mv.m.find_row(ModelView::nm2("soc_bal",i,0));
            if(r0>=0) socPrev=mv.m.rhs[r0];
            double chargeCoeff=0.23332712777128564;
            for(int t=0;t<mv.T;++t){
                bool chargeMode = (mv.ych[i][t]>=0 && x[mv.ych[i][t]]>0.5);
                double chv = chargeMode ? chargeUsed[i][t] : 0.0;
                int cc=mv.ch[i][t]; if(cc>=0) x[cc]=chv;
                double disv=0.0;
                int dc=mv.dis[i][t]; if(dc>=0) x[dc]=disv;
                int r=mv.m.find_row(ModelView::nm2("soc_bal",i,t));
                if(r>=0){
                    for(int p=mv.m.row_ptr[r];p<mv.m.row_ptr[r+1];++p){
                        int col=mv.m.row_col[p];
                        if(col==cc) chargeCoeff=-mv.m.row_val[p];
                        else if(col==dc && fabs(mv.m.row_val[p])>1e-12){}
                    }
                }
                double socv=socPrev + chargeCoeff*chv;
                int sc=mv.soc[i][t]; if(sc>=0) x[sc]=socv;
                socPrev=socv;
                int dr=mv.disRes[i][t];
                if(dr>=0){
                    double cap=std::isfinite(hi[dr])?std::max(0.0,hi[dr]):0.0;
                    if(chargeMode) cap=0.0;
                    else {
                        // energy_late: soc - eff*dis_res >= 0
                        int el=mv.m.find_row(ModelView::nm2("energy_late",i,t));
                        if(el>=0){
                            double coeff=0.0;
                            for(int p=mv.m.row_ptr[el];p<mv.m.row_ptr[el+1];++p) if(mv.m.row_col[p]==dr) coeff=-mv.m.row_val[p];
                            if(coeff>1e-12) cap=std::min(cap,std::max(0.0,socv/coeff));
                        }
                    }
                    x[dr]=std::max(0.0,cap);
                }
                int cm=mv.chargeMore[i][t];
                if(cm>=0){
                    double cap=std::isfinite(hi[cm])?std::max(0.0,hi[cm]):0.0;
                    if(!chargeMode) cap=0.0;
                    else {
                        int dp=mv.m.find_row(ModelView::nm2("down_power",i,t));
                        if(dp>=0) cap=std::min(cap,std::max(0.0,mv.m.rhs[dp]-chv));
                        int dl=mv.m.find_row(ModelView::nm2("down_late",i,t));
                        if(dl>=0){
                            double coeff=0.0;
                            for(int p=mv.m.row_ptr[dl];p<mv.m.row_ptr[dl+1];++p) if(mv.m.row_col[p]==cm) coeff=mv.m.row_val[p];
                            if(coeff>1e-12) cap=std::min(cap,std::max(0.0,(836.0-socv)/coeff));
                        }
                    }
                    x[cm]=std::max(0.0,cap);
                }
                int cr=mv.chargeRelief[i][t];
                if(cr>=0){
                    double cap=0.0;
                    if(chargeMode){
                        cap=std::min(chv,std::isfinite(hi[cr])?std::max(0.0,hi[cr]):chv);
                        int el=mv.m.find_row(ModelView::nm2("energy_late",i,t));
                        if(el>=0){
                            double coeff=0.0;
                            for(int p=mv.m.row_ptr[el];p<mv.m.row_ptr[el+1];++p) if(mv.m.row_col[p]==cr) coeff=-mv.m.row_val[p];
                            if(coeff>1e-12) cap=std::min(cap,std::max(0.0,socv/coeff));
                        }
                    }
                    x[cr]=std::max(0.0,cap);
                }
                int dl=mv.dischargeLess[i][t]; if(dl>=0) x[dl]=0.0;
            }
        }
    }

    // Solve the complete thermal + network + hydro-pump + battery-charge feasibility LP directly.
    bool solve_direct_dispatch(vector<vector<double>>& Rfull,
                               vector<vector<double>>& pumpUsed,
                               const SolverOptions& opt) {
        if(mono_now() >= opt.attempt_deadline - 2.0) return false;
        int Z=mv.nZone,L=mv.nLine,d=nAng;
        Rfull.assign(Z, vector<double>(mv.T,0));
        pumpUsed.assign(mv.nHydro, vector<double>(mv.T,0));
        vector<int> vmap(mv.m.num_cols,-1);
        SmallLP lp;
        auto add_var=[&](int col,double a,double b,double initv){
            if(col<0) return -1;
            int id=lp.n++;
            vmap[col]=id;
            lp.lb.push_back(a);lp.ub.push_back(b);lp.c.push_back(0.0);lp.init.push_back(clampd(initv,a,b));
            return id;
        };
        auto add_lp_var=[&](double a,double b,double initv){
            int id=lp.n++;
            lp.lb.push_back(a);lp.ub.push_back(b);lp.c.push_back(0.0);lp.init.push_back(clampd(initv,a,b));
            return id;
        };
        // Thermal p variables.
        for(int i=0;i<mv.nThermal;++i) for(int t=0;t<mv.T;++t){
            int c=mv.pIdx[i][t]; if(c<0||lo[c]>=hi[c]-1e-10) continue;
            double mid=0.5*(lo[c]+hi[c]);
            add_var(c,lo[c],hi[c],mid);
        }
        // Warm-start p close to local demand with R=0 and no absorption.
        {
            vector<vector<double>> bpz(Z, vector<double>(mv.T,0));
            for(int g=0;g<mv.nBatch;++g) if(chosenBatch[g]>=0){
                int z=mv.batchGroupZone[g]; if(z<0) continue;
                for(auto &c:mv.batchCands[g]) if(c.col==chosenBatch[g]){
                    for(auto [t,p]:c.impact) bpz[z][t]+=p;
                    break;
                }
            }
            for(int t=0;t<mv.T;++t) for(int z=0;z<Z;++z){
                int rb=mv.zoneBal[z][t]; if(rb<0) continue;
                double D=mv.m.rhs[rb]+bpz[z][t];
                double sumL=0,sumU=0;
                for(int i=z;i<mv.nThermal;i+=Z){
                    int c=mv.pIdx[i][t]; if(c>=0 && vmap[c]>=0){sumL+=lo[c];sumU+=hi[c];}
                }
                double target=clampd(D,sumL,sumU);
                double alpha=(sumU-sumL>1e-12)?(target-sumL)/(sumU-sumL):0.0;
                for(int i=z;i<mv.nThermal;i+=Z){
                    int c=mv.pIdx[i][t]; if(c>=0 && vmap[c]>=0) lp.init[vmap[c]]=clampd(lo[c]+alpha*(hi[c]-lo[c]),lo[c],hi[c]);
                }
            }
        }
        // Curtailment variables.
        vector<vector<int>> curtVar(mv.nCurt, vector<int>(mv.T,-1));
        for(int k=0;k<mv.nCurt;++k) for(int t=0;t<mv.T;++t){
            int c=mv.curtIdx[k][t];
            if(c>=0 && lo[c]<hi[c]-1e-10) curtVar[k][t]=add_var(c,lo[c],hi[c],clampd(0.0,lo[c],hi[c]));
        }
        // Thermal up/down reserve variables.
        vector<vector<int>> uResVar(mv.nThermal, vector<int>(mv.T,-1));
        vector<vector<int>> dResVar(mv.nThermal, vector<int>(mv.T,-1));
        vector<vector<double>> uResCap(mv.nThermal, vector<double>(mv.T,0));
        vector<vector<double>> dResCap(mv.nThermal, vector<double>(mv.T,0));
        vector<double> pMinOn(mv.nThermal,0);
        for(int i=0;i<mv.nThermal;++i){
            int u0=mv.uIdx[i][0];
            double init=up[i].init;
            // Pmin*u at each time is derived in the loops below.
            (void)u0;(void)init;
        }
        // Network injection Rred variables.
        vector<vector<int>> Rvar(mv.T, vector<int>(d,-1));
        for(int t=0;t<mv.T;++t) for(int j=0;j<d;++j){
            int id=lp.n++;
            Rvar[t][j]=id;lp.lb.push_back(-INF);lp.ub.push_back(INF);lp.c.push_back(0.0);lp.init.push_back(0.0);
        }
        // Hydro pump variables that are not fixed.
        vector<vector<int>> pumpVar(mv.nHydro, vector<int>(mv.T,-1));
        for(int i=0;i<mv.nHydro;++i) for(int t=0;t<mv.T;++t){
            int c=mv.pumpIdx[i][t]; if(c<0||lo[c]>=hi[c]-1e-10) continue;
            pumpVar[i][t]=add_var(c,lo[c],hi[c],clampd(0.0,lo[c],hi[c]));
        }
        // Battery charge and SOC variables in charge-mode periods.
        vector<vector<int>> chVar(mv.nBatt, vector<int>(mv.T,-1)), socVar(mv.nBatt, vector<int>(mv.T,-1));
        for(int b=0;b<mv.nBatt;++b){
            bool anyCharge=false;
            for(int t=0;t<mv.T;++t){
                int cmode=(mv.ych[b][t]>=0 && x[mv.ych[b][t]]>0.5)?1:0;
                anyCharge |= (cmode!=0);
            }
            if(!anyCharge) continue;
            for(int t=0;t<mv.T;++t){
                int c=mv.ch[b][t];
                if(c>=0 && lo[c]<hi[c]-1e-10) chVar[b][t]=add_var(c,lo[c],hi[c],clampd(0.0,lo[c],hi[c]));
                int sc=mv.soc[b][t];
                if(sc>=0 && lo[sc]<hi[sc]-1e-10){
                    double sc_lo=lo[sc], sc_hi=hi[sc];
                    if(t==mv.T-1){
                        int rlim=mv.m.find_row(string("soc_lim[")+std::to_string(b)+"]");
                        if(rlim>=0) sc_lo=std::max(sc_lo,mv.m.rhs[rlim]);
                    }
                    socVar[b][t]=add_var(sc,sc_lo,sc_hi,clampd(418.0,sc_lo,sc_hi));
                }
            }
        }
        // Upward reserve variables: u_res = r - p, bounded by 0.1 Pmax and r cap.
        for(int i=0;i<mv.nThermal;++i){
            for(int t=0;t<mv.T;++t){
                int pc=mv.pIdx[i][t], rc=mv.rIdx[i][t];
                if(pc<0||rc<0) continue;
                double ru_rhs=0.1*up[i].pmax;
                int rr=mv.m.find_row(ModelView::nm2("reserve_ru",i,t));
                if(rr>=0) ru_rhs=mv.m.rhs[rr];
                double rcap=std::isfinite(hi[rc])?hi[rc]:up[i].pmax;
                double pfixed=(lo[pc]>=hi[pc]-1e-10)?lo[pc]:0.0;
                double ub=std::min(ru_rhs, std::max(0.0, rcap-(vmap[pc]>=0?lo[pc]:pfixed)));
                if(ub>1e-9){
                    uResVar[i][t]=add_lp_var(0.0,ub,0.0);
                    uResCap[i][t]=rcap;
                }
            }
        }
        // Downward reserve variables: d_res = p - thermal_down, capped at 0.1 Pmax.
        for(int i=0;i<mv.nThermal;++i){
            for(int t=0;t<mv.T;++t){
                int pc=mv.pIdx[i][t], dc=mv.tdIdx[i][t];
                if(pc<0||dc<0) continue;
                int uj=mv.uIdx[i][t];
                double pminOn=(uj>=0 && x[uj]>0.5)?up[i].pmin:0.0;
                double ru_rhs=0.1*up[i].pmax;
                int rr=mv.m.find_row(ModelView::nm2("reserve_ru",i,t));
                if(rr>=0) ru_rhs=mv.m.rhs[rr];
                double ub=std::min(ru_rhs, std::max(0.0, hi[pc]-pminOn));
                if(ub>1e-9){
                    dResVar[i][t]=add_lp_var(0.0,ub,0.0);
                    dResCap[i][t]=ub;
                }
            }
        }
        // Approximate convex fuel cost with average marginal slopes, plus storage/pump/curtail costs.
        for(int i=0;i<mv.nThermal;++i){
            double c_avg=0.25*0.5*(up[i].B0+up[i].B1);
            for(int t=0;t<mv.T;++t){
                int c=mv.pIdx[i][t]; if(c>=0 && vmap[c]>=0) lp.c[vmap[c]]=c_avg;
            }
        }
        for(int b=0;b<mv.nBatt;++b) for(int t=0;t<mv.T;++t) if(chVar[b][t]>=0) lp.c[chVar[b][t]]=0.25;
        for(int i=0;i<mv.nHydro;++i) for(int t=0;t<mv.T;++t) if(pumpVar[i][t]>=0) lp.c[pumpVar[i][t]]=0.125;
        for(int k=0;k<mv.nCurt;++k) for(int t=0;t<mv.T;++t) if(curtVar[k][t]>=0) lp.c[curtVar[k][t]]=0.25;

        double cost_alpha=1000.0;
        if(const char* ca=std::getenv("SOLVER_ALPHA")) cost_alpha=std::atof(ca);
        if(cost_alpha>0.0){
            for(int j=0;j<lp.n;++j) if(lp.c[j]!=0.0) lp.init[j] -= cost_alpha*lp.c[j];
        }
        int nv=lp.n;

        auto add_eq_from_terms=[&](vector<pair<int,double>> terms,double loB,double hiB){
            if(terms.empty()) return;
            lp.rows.push_back(std::move(terms)); lp.rlo.push_back(loB); lp.rhi.push_back(hiB);
        };
        auto add_var_bound_row=[&](int id,double loB,double hiB){
            lp.rows.push_back({{id,1.0}});lp.rlo.push_back(loB);lp.rhi.push_back(hiB);
        };

        int rampStart=lp.rows.size();
        vector<int> directRampIds;
        // Thermal ramp rows (all live rows restricted to p variables).
        for(int r=0;r<mv.m.num_rows;++r){
            if(row_dead[r]) continue;
            const string& rn=mv.m.row_names[r];
            if(rn.rfind("ramp_up[",0)!=0 && rn.rfind("ramp_dn[",0)!=0) continue;
            vector<pair<int,double>> terms; double fs=0; bool ok=true;
            for(int p=mv.m.row_ptr[r];p<mv.m.row_ptr[r+1];++p){
                int c=mv.m.row_col[p];double a=mv.m.row_val[p];
                if(vmap[c]>=0 && mv.m.col_names[c].rfind("p[",0)==0) terms.push_back({vmap[c],a});
                else if(lo[c]>=hi[c]-1e-11) fs+=a*x[c];
                else if(mv.m.col_names[c].rfind("p[",0)==0) {} // fixed p handled above
                else { ok=false; break; }
            }
            if(!ok||terms.empty()) continue;
            double rlo=(mv.m.row_lo[r]>-1e90)?mv.m.row_lo[r]-fs:-INF;
            double rhi=(mv.m.row_hi[r]< 1e90)?mv.m.row_hi[r]-fs: INF;
            add_eq_from_terms(std::move(terms),rlo,rhi);
            directRampIds.push_back(r);
        }
        int rampRowsEnd=lp.rows.size(), resLinkStart=rampRowsEnd;
        vector<pair<int,int>> resLinkMeta; // (type 0=up 1=down, pack unit*T+t)
        // Reserve variable linking rows.
        for(int i=0;i<mv.nThermal;++i) for(int t=0;t<mv.T;++t){
            if(uResVar[i][t]>=0){
                int pc=mv.pIdx[i][t];
                vector<pair<int,double>> terms={{uResVar[i][t],1.0}};
                double fs=0;
                if(vmap[pc]>=0) terms.push_back({vmap[pc],1.0}); else fs+=x[pc];
                // p + u_res <= rcap
                add_eq_from_terms(std::move(terms),-INF,uResCap[i][t]-fs);
                resLinkMeta.push_back({0,i*mv.T+t});
            }
            if(dResVar[i][t]>=0){
                int pc=mv.pIdx[i][t]; int uj=mv.uIdx[i][t];
                double pminOn=(uj>=0 && x[uj]>0.5)?up[i].pmin:0.0;
                vector<pair<int,double>> terms={{dResVar[i][t],1.0}};
                double fs=0;
                if(vmap[pc]>=0) terms.push_back({vmap[pc],-1.0}); else fs-=x[pc];
                // d_res - p <= -pminOn
                add_eq_from_terms(std::move(terms),-INF,-pminOn-fs);
                resLinkMeta.push_back({1,i*mv.T+t});
            }
        }
        int resLinkEnd=lp.rows.size();
        int rampEnd=lp.rows.size(), zbStart=rampEnd;
        // Zone balance rows, using R_z in place of the sum of flow terms.
        for(int t=0;t<mv.T;++t){
            for(int z=0;z<Z;++z){
                int r=mv.zoneBal[z][t]; if(r<0) continue;
                vector<pair<int,double>> terms; double fs=0; bool sawFlow=false;
                for(int p=mv.m.row_ptr[r];p<mv.m.row_ptr[r+1];++p){
                    int c=mv.m.row_col[p];double a=mv.m.row_val[p];
                    const string& cn=mv.m.col_names[c];
                    if(cn.rfind("flow[",0)==0){ sawFlow=true; continue; }
                    if(vmap[c]>=0) terms.push_back({vmap[c],a});
                    else fs+=a*x[c];
                }
                if(sawFlow){
                    if(z<d) terms.push_back({Rvar[t][z],1.0});
                    else for(int j=0;j<d;++j) terms.push_back({Rvar[t][j],-1.0});
                }
                double loB=(mv.m.row_lo[r]>-1e90)?mv.m.row_lo[r]-fs:-INF;
                double hiB=(mv.m.row_hi[r]< 1e90)?mv.m.row_hi[r]-fs: INF;
                add_eq_from_terms(std::move(terms),loB,hiB);
            }
        }

        int zbEnd=lp.rows.size(), socStart=zbEnd;
        // Battery SOC balance rows.
        for(int b=0;b<mv.nBatt;++b){
            bool anyCharge=false;for(int t=0;t<mv.T;++t)if(chVar[b][t]>=0)anyCharge=true;
            if(!anyCharge) continue;
            for(int t=0;t<mv.T;++t){
                int r=mv.m.find_row(ModelView::nm2("soc_bal",b,t)); if(r<0) continue;
                vector<pair<int,double>> terms;double fs=0;
                for(int p=mv.m.row_ptr[r];p<mv.m.row_ptr[r+1];++p){
                    int c=mv.m.row_col[p];double a=mv.m.row_val[p];
                    if(vmap[c]>=0) terms.push_back({vmap[c],a});
                    else fs+=a*x[c];
                }
                double loB=(mv.m.row_lo[r]>-1e90)?mv.m.row_lo[r]-fs:-INF;
                double hiB=(mv.m.row_hi[r]< 1e90)?mv.m.row_hi[r]-fs: INF;
                add_eq_from_terms(std::move(terms),loB,hiB);
            }
        }

        int socEnd=lp.rows.size(), resStart=socEnd;
        // Global upward-reserve requirements.
        for(int t=0;t<mv.T;++t){
            vector<pair<int,double>> terms; double constantPart=0.0;
            for(int i=0;i<mv.nThermal;++i){
                if(uResVar[i][t]>=0) terms.push_back({uResVar[i][t],1.0});
            }
            for(int b=0;b<mv.nBatt;++b){
                bool cm=(mv.ych[b][t]>=0 && x[mv.ych[b][t]]>0.5);
                if(cm){
                    if(chVar[b][t]>=0) terms.push_back({chVar[b][t],1.0});
                } else {
                    int dr=mv.disRes[b][t];
                    double cap=(dr>=0 && std::isfinite(hi[dr]))?std::max(0.0,hi[dr]):0.0;
                    constantPart+=cap;
                }
            }
            // Batch terms are fixed variables in the original reserve_req row.
            int rr=mv.m.find_row(string("reserve_req[")+std::to_string(t)+"]");
            double rhs=mv.m.rhs[rr];
            double fs=0;
            for(int p=mv.m.row_ptr[rr];p<mv.m.row_ptr[rr+1];++p){
                int c=mv.m.row_col[p];double a=mv.m.row_val[p];
                const string& cn=mv.m.col_names[c];
                if(cn.rfind("batch[",0)==0) fs+=a*x[c];
            }
            fs += constantPart;
            add_eq_from_terms(std::move(terms), rhs-fs+1e-4, INF);
        }
        // Global downward-reserve requirements (thermal contribution).
        for(int t=0;t<mv.T;++t){
            vector<pair<int,double>> terms;
            for(int i=0;i<mv.nThermal;++i) if(dResVar[i][t]>=0) terms.push_back({dResVar[i][t],1.0});
            int rr=mv.m.find_row(string("down_req[")+std::to_string(t)+"]");
            double rhs=mv.m.rhs[rr];
            double fs=0;
            for(int p=mv.m.row_ptr[rr];p<mv.m.row_ptr[rr+1];++p){
                int c=mv.m.row_col[p];double a=mv.m.row_val[p];const string&cn=mv.m.col_names[c];
                if(cn.rfind("batch[",0)==0) fs+=a*x[c];
            }
            if(!terms.empty()) add_eq_from_terms(std::move(terms),rhs-fs+1e-4,INF);
        }
        int resEnd=lp.rows.size(), netStart=resEnd;
        // Network flow/security halfspaces.
        for(int t=0;t<mv.T;++t){
            for(const auto& c:net_cons_t[t]){
                vector<pair<int,double>> terms;
                for(int j=0;j<d;++j) if(fabs(c.a[j])>1e-14) terms.push_back({Rvar[t][j],c.a[j]});
                add_eq_from_terms(std::move(terms),-INF,c.b);
            }
        }
        lp.m=lp.rows.size();
        if(opt.debug) fprintf(stderr,"[direct] vars=%d rows=%d ranges ramp[%d,%d) zb[%d,%d) soc[%d,%d) res[%d,%d) net[%d,%d)\n",lp.n,lp.m,rampStart,rampEnd,zbStart,zbEnd,socStart,socEnd,resStart,resEnd,netStart,lp.m);
        int max_sweeps=200000;
        if(const char* ms=std::getenv("SOLVER_MAXSWEEPS")) max_sweeps=std::atoi(ms);
        double stop_time=std::min(opt.attempt_deadline, opt.deadline-4.0);
        double hard_stop=std::min(opt.attempt_hard_deadline, opt.deadline-4.0);
        if(hard_stop<stop_time) hard_stop=stop_time;
        SmallResult sr=solve_small_dykstra(lp, max_sweeps, 1e-8, cost_alpha>0.0, stop_time, hard_stop);
        if(opt.debug) fprintf(stderr,"[direct] dykstra sweeps=%d viol=%.4g bound=%.4g timeout=%d\n",sr.iters,sr.max_row_viol,sr.max_bound_viol,(int)sr.timed_out);
        if(sr.max_row_viol>2e-6 || sr.max_bound_viol>2e-6){
            vector<pair<double,int>> allv;
            for(int ri=0;ri<lp.m;++ri){
                double a=0;for(auto [j,v]:lp.rows[ri])a+=v*sr.x[j];
                double e=std::max(0.0,std::max(lp.rlo[ri]-a,a-lp.rhi[ri]));
                if(e>1e-5)allv.push_back({-e,ri});
            }
            std::sort(allv.begin(),allv.end());
            lastFailT=-1;lastFailZ=-1;lastFailKind=0;lastFailAmt=sr.max_row_viol;
            failUpNeed.assign(mv.T,0.0); failDownNeed.assign(mv.T,0.0);
            failUpZ.assign(mv.nZone,vector<double>(mv.T,0.0));
            failDownZ.assign(mv.nZone,vector<double>(mv.T,0.0));
            failZoneNeed.assign(mv.nZone,0.0); failZoneTime.assign(mv.nZone,-1);
            double totalUp=0,totalDown=0,totalZone=0;
            for(auto &ve:allv){
                int ri=ve.second; double e=-ve.first;
                if(ri>=resLinkStart && ri<resLinkEnd){
                    auto [tp,it]=resLinkMeta[ri-resLinkStart];
                    int tt=it%mv.T,ii=it/mv.T,zz=ii%mv.nZone;
                    if(tp==0){failUpNeed[tt]+=e;failUpZ[zz][tt]+=e;totalUp+=e;}
                    else {failDownNeed[tt]+=e;failDownZ[zz][tt]+=e;totalDown+=e;}
                } else if(ri>=zbStart && ri<zbEnd){
                    int q=ri-zbStart,tt=q/Z,zz=q%Z;
                    if(e>failZoneNeed[zz]){failZoneNeed[zz]=e;failZoneTime[zz]=tt;}
                    totalZone+=e;
                }
            }
            int tUp=-1,tDown=-1;double maxUp=0,maxDown=0;
            for(int t=0;t<mv.T;++t){
                if(failUpNeed[t]>maxUp){maxUp=failUpNeed[t];tUp=t;}
                if(failDownNeed[t]>maxDown){maxDown=failDownNeed[t];tDown=t;}
            }
            int zMax=-1;double maxZone=0;
            for(int z=0;z<mv.nZone;++z) if(failZoneNeed[z]>maxZone){maxZone=failZoneNeed[z];zMax=z;}
            if(maxZone>=maxUp && maxZone>=maxDown && zMax>=0){
                lastFailKind=3;lastFailZ=zMax;lastFailT=failZoneTime[zMax];
            } else if(maxUp>=maxDown && tUp>=0){
                lastFailKind=1;lastFailT=tUp;lastFailZ=-2;
            } else if(tDown>=0){
                lastFailKind=2;lastFailT=tDown;lastFailZ=-2;
            }
            // Fallback to row-level metadata if violations were all below the scan threshold.
            if(lastFailKind==0){
                for(size_t k=0;k<std::min<size_t>(30,allv.size());++k){
                    int ri=allv[k].second;
                    if(ri>=resLinkStart && ri<resLinkEnd){
                        auto [tp,it]=resLinkMeta[ri-resLinkStart];
                        lastFailKind=(tp==0?1:2);lastFailT=it%mv.T;lastFailZ=-2;break;
                    } else if(ri>=zbStart && ri<zbEnd){
                        int q=ri-zbStart;lastFailKind=3;lastFailT=q/Z;lastFailZ=q%Z;break;
                    } else if(ri>=rampStart && ri<rampRowsEnd){
                        const string&rn=mv.m.row_names[directRampIds[ri-rampStart]];
                        int ids[2];parse_bracket_ints(rn,ids,2);
                        lastFailKind=4;lastFailT=ids[1];lastFailZ=ids[0]%mv.nZone;break;
                    }
                }
            }
            if(opt.debug && (maxUp>0||maxDown>0||maxZone>0)){
                fprintf(stderr,"[direct] deficits up=%.3f@%d down=%.3f@%d zone=%.3f@z%d,t%d\n",maxUp,tUp,maxDown,tDown,maxZone,zMax,zMax>=0?failZoneTime[zMax]:-1);
                fprintf(stderr,"[direct] need detail:");
                for(int t=0;t<mv.T;++t) if(failUpNeed[t]>0.05) fprintf(stderr," U%.3f@%d",failUpNeed[t],t);
                for(int t=0;t<mv.T;++t) if(failDownNeed[t]>0.05) fprintf(stderr," D%.3f@%d",failDownNeed[t],t);
                for(int z=0;z<mv.nZone;++z) if(failZoneNeed[z]>0.05) fprintf(stderr," Z%.3f@%d,t%d",failZoneNeed[z],z,failZoneTime[z]);
                fprintf(stderr,"\n");
            }
            if(sr.timed_out){lastFailKind=0;lastFailT=-1;lastFailZ=-1;}
            if(opt.debug) fprintf(stderr,"[direct] fail kind=%d t=%d z=%d amt=%.6g\n",lastFailKind,lastFailT,lastFailZ,lastFailAmt);
            if(opt.debug){
                vector<pair<double,int>> vv;
                for(int ri=0;ri<lp.m;++ri){
                    double a=0;for(auto [j,v]:lp.rows[ri])a+=v*sr.x[j];
                    double e=std::max(0.0,std::max(lp.rlo[ri]-a,a-lp.rhi[ri]));
                    if(e>1e-5)vv.push_back({-e,ri});
                }
                std::sort(vv.begin(),vv.end());
                for(size_t k=0;k<std::min<size_t>(12,vv.size());++k){
                    int ri=vv[k].second;double a=0;for(auto [j,v]:lp.rows[ri])a+=v*sr.x[j];
                    fprintf(stderr,"  direct e=%.4g ri=%d n=%zu act=%.4g [%.4g,%.4g]",-vv[k].first,ri,lp.rows[ri].size(),a,lp.rlo[ri],lp.rhi[ri]);
                    if(ri>=zbStart&&ri<zbEnd){
                        int q=ri-zbStart,tt=q/Z,zz=q%Z;
                        double D=0;int zr=mv.zoneBal[zz][tt];if(zr>=0)D=mv.m.rhs[zr];
                        vector<double> bprof=batch_profile();
                        D+=bprof[tt]; // note: bprof is total system, get zonal below
                        D=mv.m.rhs[zr];
                        for(int g=0;g<mv.nBatch;++g)if(mv.batchGroupZone[g]==zz&&chosenBatch[g]>=0){for(auto &c:mv.batchCands[g])if(c.col==chosenBatch[g]){for(auto [t2,pp]:c.impact)if(t2==tt)D+=pp;break;}}
                        double pl=0,ph=0,chcap=0,pucap=0;
                        for(int ii=zz;ii<mv.nThermal;ii+=Z){int c=mv.pIdx[ii][tt];if(c>=0){pl+=lo[c];ph+=hi[c];}}
                        for(int bb=0;bb<mv.nBatt;++bb)if(mv.batteryZone[bb]==zz){int c=mv.ch[bb][tt];if(c>=0)chcap+=std::max(0.0,hi[c]);}
                        fprintf(stderr," ZONEBAL z=%d t=%d D=%.1f P=[%.1f,%.1f] chcap=%.1f",zz,tt,D,pl,ph,chcap);
                    }
                    else if(ri>=rampStart&&ri<rampRowsEnd){
                        const string& rn=mv.m.row_names[directRampIds[ri-rampStart]];
                        int ids[2];parse_bracket_ints(rn,ids,2);
                        fprintf(stderr," RAMP %s u[%d,t-2..t+2]=",rn.c_str(),ids[0]);
                        for(int tt=std::max(0,ids[1]-2);tt<=std::min(mv.T-1,ids[1]+2);++tt)fprintf(stderr,"%d",(int)(mv.uIdx[ids[0]][tt]>=0?x[mv.uIdx[ids[0]][tt]]:0));
                        fprintf(stderr," p[%d,t-1]=%.1f p[t]=%.1f",ids[0],(ids[1]>0?x[mv.pIdx[ids[0]][ids[1]-1]]:0),x[mv.pIdx[ids[0]][ids[1]]]);
                    }
                    else if(ri>=resLinkStart&&ri<resLinkEnd){
                        auto [tp,it]=resLinkMeta[ri-resLinkStart];
                        fprintf(stderr," RESLINK tp=%d u=%d t=%d",tp,it/mv.T,it%mv.T);
                    }
                    else if(ri>=socStart&&ri<socEnd)fprintf(stderr," SOC");
                    else if(ri>=resStart&&ri<resEnd)fprintf(stderr," RES");
                    else if(ri>=netStart)fprintf(stderr," NET");
                    fprintf(stderr,"\n");
                }
            }
            return false;
        }
        // Extract solution.
        lpuRes.assign(mv.nThermal, vector<double>(mv.T,0));
        lpdRes.assign(mv.nThermal, vector<double>(mv.T,0));
        for(int i=0;i<mv.nThermal;++i) for(int t=0;t<mv.T;++t){
            if(uResVar[i][t]>=0) lpuRes[i][t]=sr.x[uResVar[i][t]];
            if(dResVar[i][t]>=0) lpdRes[i][t]=sr.x[dResVar[i][t]];
        }
        for(int c=0;c<mv.m.num_cols;++c) if(vmap[c]>=0) x[c]=sr.x[vmap[c]];
        for(int t=0;t<mv.T;++t){
            vector<double> R(Z,0);
            for(int j=0;j<d;++j) R[j]=sr.x[Rvar[t][j]];
            double sum=0;for(int j=0;j<d;++j)sum+=R[j];
            R[Z-1]=-sum;
            for(int z=0;z<Z;++z) Rfull[z][t]=R[z];
        }
        for(int i=0;i<mv.nHydro;++i) for(int t=0;t<mv.T;++t) if(pumpVar[i][t]>=0) pumpUsed[i][t]=sr.x[pumpVar[i][t]];
        return true;
    }

    void complete_direct(const vector<vector<double>>& Rfull, const vector<vector<double>>& pumpUsed) {
        set_network_variables(Rfull);
        // Hydro pumps and spills.
        for(int i=0;i<mv.nHydro;++i) for(int t=0;t<mv.T;++t){
            int c=mv.pumpIdx[i][t]; if(c>=0) x[c]=pumpUsed[i][t];
        }
        // Thermal reserves, down capacity, and fuel.
        for(int i=0;i<mv.nThermal;++i) for(int t=0;t<mv.T;++t){
            int pc=mv.pIdx[i][t]; if(pc<0) continue;
            double pv=x[pc];
            int rr=mv.m.find_row(ModelView::nm2("reserve_ru",i,t));
            double ru_rhs=(rr>=0)?mv.m.rhs[rr]:0.1*up[i].pmax;
            int rc=mv.rIdx[i][t];
            if(rc>=0){
                x[rc]=pv + ((i<(int)lpuRes.size())?lpuRes[i][t]:0.0);
            }
            int dc=mv.tdIdx[i][t];
            if(dc>=0){
                x[dc]=pv - ((i<(int)lpdRes.size())?lpdRes[i][t]:0.0);
            }
            int fc=mv.fuelIdx[i][t];
            if(fc>=0){double uv=x[mv.uIdx[i][t]];double f0=up[i].A0*uv+up[i].B0*pv;double f1=up[i].A1*uv+up[i].B1*pv;x[fc]=std::max(0.0,std::max(f0,f1));}
        }
        // Hydro spills in cascade order.
        for(int i=0;i<mv.nHydro;++i) for(int t=0;t<mv.T;++t){
            int r=mv.hydBal[i][t]; if(r<0) continue;
            int sc=mv.spillIdx[i][t]; if(sc<0) continue;
            double acc=0,asc=0;
            for(int p=mv.m.row_ptr[r];p<mv.m.row_ptr[r+1];++p){
                int c=mv.m.row_col[p];double a=mv.m.row_val[p];
                if(c==sc)asc+=a;else acc+=a*x[c];
            }
            if(fabs(asc)>1e-12)x[sc]=(mv.m.rhs[r]-acc)/asc;
        }
        // Battery reserve variables using the solved ch/soc trajectory.
        for(int b=0;b<mv.nBatt;++b) for(int t=0;t<mv.T;++t){
            bool cm=(mv.ych[b][t]>=0 && x[mv.ych[b][t]]>0.5);
            double chv=(mv.ch[b][t]>=0)?x[mv.ch[b][t]]:0.0;
            double socv=(mv.soc[b][t]>=0)?x[mv.soc[b][t]]:418.0;
            int dr=mv.disRes[b][t];
            if(dr>=0){
                double cap=std::isfinite(hi[dr])?std::max(0.0,hi[dr]):0.0;
                if(cm)cap=0.0;
                else {
                    int el=mv.m.find_row(ModelView::nm2("energy_late",b,t));
                    if(el>=0){double coef=0;for(int p=mv.m.row_ptr[el];p<mv.m.row_ptr[el+1];++p)if(mv.m.row_col[p]==dr)coef=-mv.m.row_val[p];if(coef>1e-12)cap=std::min(cap,std::max(0.0,socv/coef));}
                }
                x[dr]=std::max(0.0,cap);
            }
            int cmv=mv.chargeMore[b][t];
            if(cmv>=0){
                double cap=std::isfinite(hi[cmv])?std::max(0.0,hi[cmv]):0.0;
                if(!cm)cap=0.0;
                else {
                    int dp=mv.m.find_row(ModelView::nm2("down_power",b,t));
                    if(dp>=0)cap=std::min(cap,std::max(0.0,mv.m.rhs[dp]-chv));
                    int dl=mv.m.find_row(ModelView::nm2("down_late",b,t));
                    if(dl>=0){double coef=0;for(int p=mv.m.row_ptr[dl];p<mv.m.row_ptr[dl+1];++p)if(mv.m.row_col[p]==cmv)coef=mv.m.row_val[p];if(coef>1e-12)cap=std::min(cap,std::max(0.0,(836.0-socv)/coef));}
                }
                x[cmv]=std::max(0.0,cap);
            }
            int cr=mv.chargeRelief[b][t];
            if(cr>=0){
                double cap=0.0;
                if(cm){
                    cap=std::min(chv,std::isfinite(hi[cr])?std::max(0.0,hi[cr]):chv);
                    int el=mv.m.find_row(ModelView::nm2("energy_late",b,t));
                    if(el>=0){double coef=0;for(int p=mv.m.row_ptr[el];p<mv.m.row_ptr[el+1];++p)if(mv.m.row_col[p]==cr)coef=-mv.m.row_val[p];if(coef>1e-12)cap=std::min(cap,std::max(0.0,socv/coef));}
                }
                x[cr]=std::max(0.0,cap);
            }
            int dlv=mv.dischargeLess[b][t];if(dlv>=0)x[dlv]=0.0;
        }
    }

    struct UcSeg { double slope; int unit; int phase; };
    double fuel_cost_unit(int i,double p) const {
        double u=1.0;
        double f0=up[i].A0*u+up[i].B0*p, f1=up[i].A1*u+up[i].B1*p;
        return 0.25*std::max(f0,f1);
    }
    vector<double> unit_eff_caps(int i,const vector<char>& u) const {
        int T=mv.T;
        vector<double> f(T,0),b(T,0),cap(T,0);
        double pmax=up[i].pmax,pmin=up[i].pmin;
        double ru=up[i].ramp_frac*pmax, rd=up[i].ramp_dn_frac*pmax;
        if(u[0]){
            if(up[i].init>0.5){
                int rr=mv.m.find_row(ModelView::nm2("ramp_up",i,0));
                double p0max=pmax;
                if(rr>=0 && mv.m.row_hi[rr]<1e90) p0max=std::min(pmax,mv.m.row_hi[rr]);
                f[0]=p0max;
            } else f[0]=pmin;
        }
        for(int t=1;t<T;++t){
            if(!u[t])f[t]=0;
            else if(!u[t-1])f[t]=pmin;
            else f[t]=std::min(pmax,f[t-1]+ru);
        }
        if(u[T-1])b[T-1]=pmax;
        for(int t=T-2;t>=0;--t){
            if(!u[t])b[t]=0;
            else if(!u[t+1])b[t]=pmin;
            else b[t]=std::min(pmax,b[t+1]+rd);
        }
        for(int t=0;t<T;++t){
            if(!u[t])cap[t]=0;
            else cap[t]=std::max(pmin,std::min(f[t],b[t]));
        }
        return cap;
    }

    void reserve_capacity(const vector<vector<double>>& ec,const vector<vector<char>>& U,int t,int skip,double D,double& upCap,double& downCap) const {
        int N=mv.nThermal,T=mv.T;
        double sumPmin=0,sumEc=0,sumKeep=0,fullUp=0,fullDown=0;
        for(int i=0;i<N;++i){
            if(i==skip || !U[i][t]) continue;
            double pmin=up[i].pmin, hi=ec[i][t];
            if(hi<=pmin+1e-12){ sumPmin+=pmin; sumEc+=hi; sumKeep+=pmin; continue; }
            bool prevOn=(t==0)?(up[i].init>0.5):(U[i][t-1]!=0);
            bool nextOn=(t+1<T)?(U[i][t+1]!=0):true;
            bool transition = (!prevOn) || (t+1<T && !nextOn);
            double rcap = transition? pmin : up[i].pmax;
            double r0u = std::min(0.1*up[i].pmax, std::max(0.0,rcap-pmin));
            double r0d = std::min(0.1*up[i].pmax, std::max(0.0,hi-pmin));
            fullUp += r0u; fullDown += r0d;
            double keepP = std::min(hi, rcap-r0u);
            if(keepP<pmin) keepP=pmin;
            sumKeep += keepP;
            sumPmin += pmin; sumEc += hi;
        }
        double E=std::min(std::max(D,sumPmin),sumEc);
        upCap = std::max(0.0, fullUp - std::max(0.0,E-sumKeep));
        downCap = std::min(fullDown, std::max(0.0,E-sumPmin));
    }

    void unit_best_dispatch(int i,double lam,double mu,double capAt,double& profitOut,double& pOut,double& resProfitOut) const {
        double best=-INF, bp=up[i].pmin, br=0;
        double capMax=std::max(up[i].pmin,std::min(up[i].pmax,capAt));
        double cand[3]={up[i].pmin,0.5*(up[i].pmin+capMax),capMax};
        for(double p:cand){
            double fuel=fuel_cost_unit(i,p);
            double ures=std::min(0.1*up[i].pmax, std::max(0.0,up[i].pmax-p));
            double dres=std::min(0.1*up[i].pmax, std::max(0.0,p-up[i].pmin));
            double rv=mu*(ures+0.3*dres);
            double pr=lam*p-fuel+rv;
            if(pr>best){best=pr;bp=p;br=rv;}
        }
        profitOut=best; pOut=bp; resProfitOut=br;
    }
    // Solve price-taker commitment DP with unit-specific minimum up/down times.
    // ON states 0..min_up-1: remaining forced-on periods.
    // OFF states min_up + d*33 + age-1: down_rem=d, age=1..33.
    void dp_commit_one(int i,const vector<double>& lam,const vector<double>& mu,const vector<double>& capI, vector<char>& outU) const {
        int T=mv.T;
        int MU=std::max(1,up[i].min_up), MD=std::max(1,up[i].min_down);
        int NS=MU + MD*33;
        const double BIG=1e90;
        vector<double> dp(NS,BIG), ndp(NS);
        struct Parent{short prev=-1; char chose=0;};
        vector<std::array<Parent,16>> dummy; (void)dummy;
        vector<vector<Parent>> trace(T, vector<Parent>(NS));
        auto off_state=[&](int d,int age){return MU + d*33 + (age-1);};
        if(up[i].init>0.5) dp[0]=0.0; else dp[off_state(0,33)]=0.0;
        auto fixed_u=[&](int t)->int{
            int uj=mv.uIdx[i][t]; if(uj<0) return -1;
            if(mv.m.lb[uj]>=mv.m.ub[uj]-1e-12) return mv.m.lb[uj]>0.5?1:0;
            return -1;
        };
        for(int t=0;t<T;++t){
            std::fill(ndp.begin(),ndp.end(),BIG);
            vector<Parent> par(NS);
            double prof,popt,rp;
            unit_best_dispatch(i,lam[t],mu[t],capI[t],prof,popt,rp);
            double oncost=-prof;
            int fu=fixed_u(t);
            if(fu<0 && up[i].init>0.5 && t<3) fu=1;
            for(int st=0;st<NS;++st){
                double v=dp[st]; if(v>=BIG/2) continue;
                if(st<MU){
                    int upr=st;
                    if(fu!=0){
                        int nst=std::max(0,upr-1);
                        double nv=v+oncost;
                        if(nv<ndp[nst]-1e-9){ndp[nst]=nv;par[nst]={(short)st,1};}
                    }
                    if(upr==0 && fu!=1){
                        int nst=off_state(MD-1,1);
                        double nv=v+up[i].shut;
                        if(nv<ndp[nst]-1e-9){ndp[nst]=nv;par[nst]={(short)st,0};}
                    }
                } else {
                    int x=st-MU; int dn=x/33, age=x%33+1;
                    if(fu!=1){
                        int nst=off_state(std::max(0,dn-1),std::min(33,age+1));
                        double nv=v;
                        if(nv<ndp[nst]-1e-9){ndp[nst]=nv;par[nst]={(short)st,0};}
                    }
                    if(dn==0 && fu!=0){
                        int nst=MU-1;
                        double startCost=(age<=31)?up[i].startup_hot:up[i].startup_cold;
                        double nv=v+startCost+oncost;
                        if(nv<ndp[nst]-1e-9){ndp[nst]=nv;par[nst]={(short)st,1};}
                    }
                }
            }
            trace[t]=std::move(par); dp=ndp;
        }
        int sb=0; for(int st=1;st<NS;++st) if(dp[st]<dp[sb]) sb=st;
        outU.assign(T,0);
        int st=sb;
        for(int t=T-1;t>=0;--t){
            Parent p=trace[t][st];
            if(p.prev<0){outU[t]=0;break;}
            outU[t]=p.chose; st=p.prev;
        }
    }

    // Enforce unit-specific minimum-up/minimum-down windows after heuristic repairs.
    void enforce_min_ud(vector<vector<char>>& U) const {
        int N=mv.nThermal,T=mv.T;
        auto fixed_val=[&](int i,int t)->int{
            int uj=mv.uIdx[i][t]; if(uj<0)return -1;
            if(mv.m.lb[uj]>=mv.m.ub[uj]-1e-12)return mv.m.lb[uj]>0.5?1:0;
            return -1;
        };
        for(int pass=0;pass<80;++pass){
            bool changed=false;
            for(int i=0;i<N;++i){
                int MU=std::max(1,up[i].min_up), MD=std::max(1,up[i].min_down);
                vector<int> u(T,0),vv(T,0),ww(T,0);
                for(int t=0;t<T;++t){int fv=fixed_val(i,t);u[t]=(fv>=0?fv:(U[i][t]?1:0));}
                int prev=up[i].init>0.5?1:0;
                for(int t=0;t<T;++t){if(u[t]&&!prev)vv[t]=1;if(prev&&!u[t])ww[t]=1;prev=u[t];}
                for(int s=0;s<T;++s) if(vv[s]){
                    int stop=-1;
                    for(int t=s;t<std::min(T,s+MU);++t){
                        if(u[t]==0){ if(fixed_val(i,t)==0){stop=t;break;} u[t]=1;changed=true; }
                    }
                    if(stop>=0) for(int t=s;t<stop;++t) if(fixed_val(i,t)!=1 && u[t]){u[t]=0;changed=true;}
                }
                prev=up[i].init>0.5?1:0;
                std::fill(vv.begin(),vv.end(),0);std::fill(ww.begin(),ww.end(),0);
                for(int t=0;t<T;++t){if(u[t]&&!prev)vv[t]=1;if(prev&&!u[t])ww[t]=1;prev=u[t];}
                for(int s=0;s<T;++s) if(ww[s]){
                    int stop=-1;
                    for(int t=s;t<std::min(T,s+MD);++t){
                        if(u[t]==1){ if(fixed_val(i,t)==1){stop=t;break;} u[t]=0;changed=true; }
                    }
                    if(stop>=0) for(int t=s;t<stop;++t) if(fixed_val(i,t)!=0 && !u[t]){u[t]=1;changed=true;}
                }
                for(int t=0;t<T;++t) U[i][t]=(char)u[t];
            }
            if(!changed) break;
        }
        for(int i=0;i<N;++i) for(int t=0;t<T;++t){
            int fv=fixed_val(i,t);
            if(fv>=0) U[i][t]=(char)fv;
            else U[i][t]=U[i][t]?1:0;
        }
    }

    vector<double> compute_zone_import_limits(const SolverOptions& opt) const {
        int Z=mv.nZone,d=nAng;
        vector<double> maxImp(Z,0.0);
        if(d<=0 || net_cons_t.empty()) return maxImp;
        // Estimate max positive R_z by projecting a large directional target onto the network polytope.
        auto project_dir=[&](const vector<double>& cvec,int tsel)->double{
            vector<double> c(d,0);
            if(tsel==0){
                for(int j=0;j<d;++j) c[j]=cvec[j];
            } else {
                // average use of first-time topology assumed identical
                for(int j=0;j<d;++j)c[j]=cvec[j];
            }
            const double K=1.0e4;
            vector<double> x(d);
            for(int j=0;j<d;++j)x[j]=K*c[j];
            const auto& cons=net_cons_t[0];
            vector<vector<double>> corr(cons.size(), vector<double>(d,0));
            for(int sweeps=0;sweeps<3000;++sweeps){
                for(size_t ci=0;ci<cons.size();++ci){
                    auto &a=cons[ci].a;
                    double val=0,den=0;
                    for(int j=0;j<d;++j){double v=x[j]+corr[ci][j];val+=a[j]*v;den+=a[j]*a[j];}
                    if(den>1e-24 && val>cons[ci].b){
                        double sh=(val-cons[ci].b)/den;
                        for(int j=0;j<d;++j){
                            double old=x[j]+corr[ci][j];double y=old-a[j]*sh;
                            corr[ci][j]=old-y;x[j]=y;
                        }
                    } else {
                        for(int j=0;j<d;++j)corr[ci][j]=0;
                    }
                }
            }
            double dot=0;for(int j=0;j<d;++j)dot+=c[j]*x[j];
            return dot;
        };
        for(int z=0;z<Z;++z){
            vector<double> c(d,0);
            if(z<d)c[z]=1.0; else for(int j=0;j<d;++j)c[j]=-1.0;
            double mx=project_dir(c,0);
            // Ensure correctness against a second period if constraints vary.
            if(mv.T>1){
                // Reuse first-time constraints; topology/caps are static in these models.
            }
            maxImp[z]=std::max(0.0,mx);
        }
        if(opt.debug){fprintf(stderr,"[uc] maxSecureImport:");for(double v:maxImp)fprintf(stderr," %.1f",v);fprintf(stderr,"\n");}
        return maxImp;
    }

    void battery_reserve_estimate(const vector<vector<char>>& U,const vector<vector<double>>& Dz,
                                  vector<double>& battUp,vector<double>& battDown) const {
        int T=mv.T,Z=mv.nZone,N=mv.nThermal;
        battUp.assign(T,0); battDown.assign(T,0);
        vector<vector<double>> pminZ(Z,vector<double>(T,0));
        for(int i=0;i<N;++i) if(U[i][0] || true){
            int z=i%Z;
            for(int t=0;t<T;++t) if(U[i][t]) pminZ[z][t]+=up[i].pmin;
        }
        int H=(T+3)/4;
        for(int z=0;z<Z;++z) for(int h=0;h<H;++h){
            bool charge=(h==0);
            for(int q=0;q<4 && 4*h+q<T;++q){
                int t=4*h+q;
                if(pminZ[z][t] > Dz[z][t]+1.0) charge=true;
            }
            if(!charge){
                for(int b=0;b<mv.nBatt;++b) if(mv.batteryZone[b]==z){
                    for(int q=0;q<4 && 4*h+q<T;++q) battUp[4*h+q]+=209.0;
                }
            }
        }
    }

    // Evaluate approximate UC cost and constraint violations using ramp-limited capacities.
    void eval_uc(const vector<vector<char>>& U,double& costOut,double& penaltyOut,const vector<double>& D,const vector<double>& reserveR,const vector<double>& downR,const vector<vector<double>>& Dz,const vector<double>& zAllow) const {
        int T=mv.T,N=mv.nThermal;
        costOut=0; penaltyOut=0;
        vector<vector<double>> ec(N);
        for(int i=0;i<N;++i) ec[i]=unit_eff_caps(i,U[i]);
        vector<double> battUp,battDown;
        battery_reserve_estimate(U,Dz,battUp,battDown);
        vector<UcSeg> segs;
        for(int t=0;t<T;++t){
            double L=0,Ucap=0;
            for(int i=0;i<N;++i) if(U[i][t]){L+=up[i].pmin;Ucap+=ec[i][t];}
            if(D[t]<L) penaltyOut += (L-D[t])*1e5;
            else if(D[t]>Ucap) penaltyOut += (D[t]-Ucap)*1e5;
            double rem=std::max(0.0,D[t]-L);
            if(rem>std::max(0.0,Ucap-L)) rem=std::max(0.0,Ucap-L);
            segs.clear();
            vector<double> pEst(N,0.0);
            for(int i=0;i<N;++i) if(U[i][t]){
                pEst[i]=up[i].pmin;
                costOut+=fuel_cost_unit(i,up[i].pmin);
                double pmin=up[i].pmin,mid=0.5*(pmin+up[i].pmax),hi=ec[i][t];
                double midc=std::min(mid,hi);
                if(midc>pmin+1e-12) segs.push_back({0.25*up[i].B0,i,0});
                if(hi>midc+1e-12) segs.push_back({0.25*up[i].B1,i,1});
            }
            std::sort(segs.begin(),segs.end(),[](const UcSeg&a,const UcSeg&b){return a.slope<b.slope;});
            for(auto &sg:segs){
                double pmin=up[sg.unit].pmin,mid=0.5*(pmin+up[sg.unit].pmax),hi=ec[sg.unit][t];
                double midc=std::min(mid,hi);
                double cap=(sg.phase==0)?std::max(0.0,midc-pmin):std::max(0.0,hi-midc);
                double take=std::min(rem,cap); costOut+=take*sg.slope; rem-=take; pEst[sg.unit]+=take;
                if(rem<=1e-9)break;
            }
            double rescap,downcap;
            reserve_capacity(ec,U,t,-1,D[t],rescap,downcap);
            if(rescap+battUp[t] < reserveR[t]) penaltyOut += (reserveR[t]-rescap-battUp[t])*2e4;
            if(downcap+battDown[t] < downR[t]) penaltyOut += (downR[t]-downcap-battDown[t])*2e4;
            for(int z=0;z<mv.nZone;++z){
                double capz=0; for(int i=z;i<N;i+=mv.nZone)if(U[i][t])capz+=ec[i][t];
                double needz=Dz[z][t]-zAllow[z];
                if(capz<needz) penaltyOut += (needz-capz)*5e4;
            }
        }
        for(int i=0;i<N;++i){
            int prev=up[i].init>0.5?1:0;
            for(int t=0;t<T;++t){
                int u=U[i][t]?1:0;
                if(u && !prev){
                    bool recent=false; for(int ss=std::max(0,t-32);ss<t;++ss) if(U[i][ss]){recent=true;break;}
                    costOut += recent?up[i].startup_hot:up[i].startup_cold;
                } else if(prev && !u) costOut += up[i].shut;
                prev=u;
            }
        }
    }

    void repair_zonal_commitment(double allowance=450.0) {
        int Z=mv.nZone,T=mv.T,N=mv.nThermal;
        vector<vector<double>> bpz(Z,vector<double>(T,0));
        for(int g=0;g<mv.nBatch;++g) if(chosenBatch[g]>=0){
            int z=mv.batchGroupZone[g]; if(z<0)continue;
            for(auto &c:mv.batchCands[g]) if(c.col==chosenBatch[g]){
                for(auto [t,p]:c.impact) bpz[z][t]+=p;
                break;
            }
        }
        auto unit_on=[&](int i,int t)->int{
            int uj=mv.uIdx[i][t];
            if(uj>=0 && mv.m.lb[uj]>=mv.m.ub[uj]-1e-12) return mv.m.lb[uj]>0.5;
            return plannedU[i][t]?1:0;
        };
        auto cap_at=[&](int i,int t)->double{
            if(!unit_on(i,t)) return 0.0;
            if(t==0){
                if(up[i].init>0.5){
                    int rr=mv.m.find_row(ModelView::nm2("ramp_up",i,0));
                    if(rr>=0 && mv.m.row_hi[rr]<1e90) return std::min(up[i].pmax,mv.m.row_hi[rr]);
                    return up[i].pmax;
                }
                return up[i].pmin;
            }
            int prev=unit_on(i,t-1), nxt=(t+1<T)?unit_on(i,t+1):1;
            if(!prev || !nxt) return up[i].pmin;
            return up[i].pmax;
        };
        for(int pass=0;pass<30;++pass){
            vector<vector<double>> capZ(Z,vector<double>(T,0));
            for(int i=0;i<N;++i) for(int t=0;t<T;++t) capZ[i%Z][t]+=cap_at(i,t);
            int wz=-1,wt=-1; double worst=0;
            for(int z=0;z<Z;++z) for(int t=1;t<T;++t){
                double load=0;int rb=mv.zoneBal[z][t];if(rb>=0)load=mv.m.rhs[rb]+bpz[z][t];
                double gap=load-allowance-capZ[z][t];
                if(gap>worst){worst=gap;wz=z;wt=t;}
            }
            if(worst<=1e-6)break;
            int pick=-1;double bs=INF;
            for(int i=wz;i<N;i+=Z){
                int uj=mv.uIdx[i][wt];
                if(uj>=0 && mv.m.lb[uj]>=mv.m.ub[uj]-1e-12 && mv.m.lb[uj]<0.5)continue;
                if(plannedU[i][wt])continue;
                double sc=(up[i].startup_cold+up[i].shut)/std::max(1.0,up[i].pmax);
                if(sc<bs){bs=sc;pick=i;}
            }
            if(pick<0)break;
            int a=wt,b=wt;
            while(a>1){
                int t=a-1;double load=0;int rb=mv.zoneBal[wz][t];if(rb>=0)load=mv.m.rhs[rb]+bpz[wz][t];
                if(load-allowance-capZ[wz][t]>0)a=t;else break;
            }
            while(b<T-2){
                int t=b+1;double load=0;int rb=mv.zoneBal[wz][t];if(rb>=0)load=mv.m.rhs[rb]+bpz[wz][t];
                if(load-allowance-capZ[wz][t]>0)b=t;else break;
            }
            a=std::max(0,a-2);b=std::min(T-1,b+2);
            for(int t=a;t<=b;++t){
                int uj=mv.uIdx[pick][t];
                if(uj>=0 && mv.m.lb[uj]>=mv.m.ub[uj]-1e-12 && mv.m.lb[uj]<0.5)continue;
                plannedU[pick][t]=1;
            }
            enforce_min_ud(plannedU);
        }
    }

    bool optimize_commitment(const SolverOptions& opt, int preset=1) {
        int T=mv.T,N=mv.nThermal;
        vector<double> bprof=batch_profile();
        vector<double> D(T,0), reserveR(T,0), downR(T,0);
        vector<vector<double>> Dz(mv.nZone, vector<double>(T,0));
        for(int t=0;t<T;++t){
            for(int z=0;z<mv.nZone;++z){int r=mv.zoneBal[z][t]; if(r>=0)D[t]+=mv.m.rhs[r];}
            D[t]+=bprof[t];
            int rr=mv.m.find_row(string("reserve_req[")+std::to_string(t)+"]");
            reserveR[t]=(rr>=0?mv.m.rhs[rr]:0.0)+0.08*bprof[t]+(preset==1?50.0:0.0);
            rr=mv.m.find_row(string("down_req[")+std::to_string(t)+"]");
            downR[t]=(rr>=0?mv.m.rhs[rr]:0.0)+0.03*bprof[t]+(preset==1?20.0:0.0);
        }
        for(int t=0;t<T;++t) for(int z=0;z<mv.nZone;++z){int r=mv.zoneBal[z][t];if(r>=0)Dz[z][t]=mv.m.rhs[r];}
        for(int g=0;g<mv.nBatch;++g) if(chosenBatch[g]>=0){
            int z=mv.batchGroupZone[g]; if(z<0)continue;
            for(auto &c:mv.batchCands[g]) if(c.col==chosenBatch[g]){
                for(auto [t,p]:c.impact) Dz[z][t]+=p;
                break;
            }
        }
        vector<double> maxImp=compute_zone_import_limits(opt);
        vector<double> zAllow(mv.nZone);
        for(int z=0;z<mv.nZone;++z) zAllow[z]=preset==0?std::min(maxImp[z]*0.60, 1400.0):std::min(maxImp[z]*0.50, 1200.0);
        ucD=D; ucReserveR=reserveR; ucDownR=downR; ucDz=Dz; ucZAllow=zAllow;
        // Global segment list sorted once by marginal slope.
        vector<UcSeg> allsegs;
        for(int i=0;i<N;++i){
            double mid=0.5*(up[i].pmin+up[i].pmax);
            if(mid>up[i].pmin) allsegs.push_back({0.25*up[i].B0,i,0});
            if(up[i].pmax>mid) allsegs.push_back({0.25*up[i].B1,i,1});
        }
        std::sort(allsegs.begin(),allsegs.end(),[](const UcSeg&a,const UcSeg&b){return a.slope<b.slope;});

        plannedU.assign(mv.nU, vector<char>(T,0));
        for(int i=0;i<mv.nU;++i){
            int base=0;
            if(i>=N) base=1;
            else base=up[i].init>0.5?1:0;
            for(int t=0;t<T;++t){
                int uj=mv.uIdx[i][t];
                if(uj>=0 && mv.m.lb[uj]>=mv.m.ub[uj]-1e-12) plannedU[i][t]=mv.m.lb[uj]>0.5;
                else plannedU[i][t]=base;
            }
        }
        // Ensure initially-on units respect ramp-derived minimum initial on time.
        for(int i=0;i<N;++i) if(up[i].init>0.5){
            for(int t=0;t<std::min(3,T);++t){
                int uj=mv.uIdx[i][t]; if(uj>=0 && mv.m.lb[uj]>=mv.m.ub[uj]-1e-12 && mv.m.lb[uj]<0.5) continue;
                plannedU[i][t]=1;
            }
        }
        double bestScore=INF; vector<vector<char>> bestU=plannedU, initU=plannedU;
        auto run_sweeps=[&](int sweeps,int restart,bool shuffled){
            vector<vector<double>> effCap(N);
            for(int i=0;i<N;++i) effCap[i]=unit_eff_caps(i,plannedU[i]);
            vector<int> order(N); for(int i=0;i<N;++i) order[i]=i;
            for(int sweep=0;sweep<sweeps;++sweep){
                if(shuffled){
                    std::mt19937 rng((unsigned)(9781u + restart*7919u + sweep*104729u));
                    std::shuffle(order.begin(),order.end(),rng);
                }
                int changed=0;
                vector<double> battUpS,battDownS;
                battery_reserve_estimate(plannedU,Dz,battUpS,battDownS);
                for(int oi=0;oi<N;++oi){
                    int i=order[oi];
                    vector<double> lam(T,0), mu(T,0);
                    for(int t=0;t<T;++t){
                        double L=0,Ucap=0;
                        for(int j=0;j<N;++j) if(j!=i && plannedU[j][t]){
                            L+=up[j].pmin; Ucap+=effCap[j][t];
                        }
                        if(D[t]<L) lam[t]=0.0;
                        else if(D[t]>Ucap+1e-9) lam[t]=1000.0;
                        else {
                            double rem=D[t]-L;
                            double last=0;
                            for(auto &sg:allsegs){
                                if(sg.unit==i || !plannedU[sg.unit][t]) continue;
                                double pmin=up[sg.unit].pmin,mid=0.5*(pmin+up[sg.unit].pmax),hi=effCap[sg.unit][t];
                                double midc=std::min(mid,hi);
                                double capAvail=(sg.phase==0)?std::max(0.0,midc-pmin):std::max(0.0,hi-midc);
                                if(capAvail<=1e-12) continue;
                                last=sg.slope;
                                if(rem<=capAvail){lam[t]=sg.slope;goto done_lam;}
                                rem-=capAvail;
                            }
                            lam[t]=last;
                        }
                        done_lam:;
                        int zz=i%mv.nZone;
                        double capzOther=0;
                        for(int j=zz;j<N;j+=mv.nZone) if(j!=i && plannedU[j][t]) capzOther+=effCap[j][t];
                        double needz=Dz[zz][t]-zAllow[zz];
                        if(capzOther < needz) lam[t]=std::max(lam[t],1000.0);
                        double upEx,dnEx;
                        reserve_capacity(effCap,plannedU,t,i,D[t],upEx,dnEx);
                        if(upEx+battUpS[t] < reserveR[t] || dnEx+battDownS[t] < downR[t]) mu[t]=std::max(mu[t],1000.0);
                    }
                    vector<char> newU;
                    dp_commit_one(i,lam,mu,effCap[i],newU);
                    for(int t=0;t<T;++t){
                        int uj=mv.uIdx[i][t];
                        if(uj>=0 && mv.m.lb[uj]>=mv.m.ub[uj]-1e-12) newU[t]=mv.m.lb[uj]>0.5;
                        if(up[i].init>0.5 && t<3){
                            if(!(uj>=0 && mv.m.lb[uj]>=mv.m.ub[uj]-1e-12 && mv.m.lb[uj]<0.5)) newU[t]=1;
                        }
                    }
                    if(newU!=plannedU[i]){plannedU[i]=newU;changed++;}
                    effCap[i]=unit_eff_caps(i,plannedU[i]);
                }
                double c,pen; eval_uc(plannedU,c,pen,D,reserveR,downR,Dz,zAllow);
                double sc=c+pen;
                if(sc<bestScore){bestScore=sc;bestU=plannedU;}
                if(opt.debug && restart==0) fprintf(stderr,"[uc] sweep=%d changed=%d approxCost=%.1f pen=%.1f\n",sweep,changed,c,pen);
                if(changed==0)break;
            }
        };
        run_sweeps(10,0,false);
        double baseScore=bestScore; vector<vector<char>> baseU=bestU;
        int restarts=600;
        if(const char* rr=std::getenv("SOLVER_UC_RESTARTS")) restarts=std::max(0,std::atoi(rr));
        double searchStart=mono_now();
        double searchBudget=(preset==0?45.0:32.0);
        if(const char* sb=std::getenv("SOLVER_UC_BUDGET")) searchBudget=std::atof(sb);
        if(opt.deadline<1e90) searchBudget=std::min(searchBudget,std::max(4.0,0.15*(opt.deadline-mono_now())));
        for(int r=1;r<=restarts;++r){
            if(mono_now()-searchStart>searchBudget) break;
            plannedU=(r<=4?initU:bestU);
            if(r>=5){
                std::mt19937 rng((unsigned)(12347u + r*65537u + preset*97u));
                int flips=2+(r%2);
                for(int k=0;k<flips;++k){
                    int i=(int)(rng()%N);
                    int MU=std::max(1,up[i].min_up);
                    int len=std::min(T,std::max(MU,4+(int)(rng()%16)));
                    int a=(T>len)?(int)(rng()%(T-len+1)):0;
                    bool on=(rng()&1u)!=0;
                    for(int t=a;t<a+len&&t<T;++t){
                        int uj=mv.uIdx[i][t];
                        if(uj>=0 && mv.m.lb[uj]>=mv.m.ub[uj]-1e-12) continue;
                        plannedU[i][t]=on?1:0;
                    }
                    enforce_min_ud(plannedU);
                }
            }
            run_sweeps(6,r,true);
            if(opt.debug){
                double c,pen; eval_uc(plannedU,c,pen,D,reserveR,downR,Dz,zAllow);
                fprintf(stderr,"[uc] restart=%d best=%.1f last=%.1f\n",r,bestScore,c+pen);
            }
        }
        double acceptGain=std::max(30000.0,0.002*baseScore);
        if(bestScore > baseScore-acceptGain){bestU=baseU;bestScore=baseScore;}
        lastUcScore=bestScore;
        if(opt.debug) fprintf(stderr,"[uc] selected approxCost=%.1f (base=%.1f gain=%.1f)\n",bestScore,baseScore,baseScore-bestScore);
        plannedU=bestU;
        enforce_min_ud(plannedU);
        // Repair floor rows.
        int repairs=0;
        for(int pass=0;pass<5;++pass){
            int changed=0;
            for(int r=0;r<mv.m.num_rows;++r){
                const string& rn=mv.m.row_names[r];
                if(rn.rfind("floor[",0)!=0 || mv.m.row_hi[r]>1e90) continue;
                double cnt=0; int tot=0;
                vector<pair<double,int>> cands;
                for(int p=mv.m.row_ptr[r];p<mv.m.row_ptr[r+1];++p){
                    int c=mv.m.row_col[p]; double a=mv.m.row_val[p];
                    const string&cn=mv.m.col_names[c];
                    if(cn.rfind("u[",0)!=0) continue;
                    int ids[2];parse_bracket_ints(cn,ids,2);
                    if(ids[0]>=N)continue;
                    cnt += a*plannedU[ids[0]][ids[1]];tot++;
                    if(plannedU[ids[0]][ids[1]]==0){
                        int uj=mv.uIdx[ids[0]][ids[1]];
                        if(uj>=0 && mv.m.lb[uj]>=mv.m.ub[uj]-1e-12 && mv.m.lb[uj]<0.5) continue;
                        double cost=up[ids[0]].startup_hot+fuel_cost_unit(ids[0],up[ids[0]].pmin);
                        cands.push_back({cost,ids[0]*T+ids[1]});
                    }
                }
                double need=mv.m.row_lo[r]-cnt;
                if(need>1e-6 && !cands.empty()){
                    std::sort(cands.begin(),cands.end());
                    for(auto &cd:cands){
                        if(need<=1e-6)break;
                        int i=cd.second/T,t=cd.second%T;
                        if(!plannedU[i][t]){plannedU[i][t]=1;need-=1.0;changed++;repairs++;}
                    }
                }
            }
            if(!changed)break;
        }
        // Check ramp-limited capacity/reserve and extend cheap off units where needed.
        for(int pass=0;pass<4;++pass){
            vector<vector<double>> ec(N);
            for(int i=0;i<N;++i) ec[i]=unit_eff_caps(i,plannedU[i]);
            int wz=-1,wt=-1; double worst=0; bool resNeed=false;
            for(int t=0;t<T;++t){
                double L=0,Ucap=0,rescap=0;
                for(int i=0;i<N;++i) if(plannedU[i][t]){
                    L+=up[i].pmin;Ucap+=ec[i][t];
                    rescap+=std::min(0.1*up[i].pmax,std::max(0.0,ec[i][t]-up[i].pmin));
                }
                if(D[t]-Ucap>worst){worst=D[t]-Ucap;wz=-1;wt=t;}
                double battEst=std::min(800.0,mv.nBatt*209.0);
                if(reserveR[t]-(rescap+battEst)>worst){worst=reserveR[t]-rescap-battEst;wz=-1;wt=t;resNeed=true;}
            }
            for(int z=0;z<mv.nZone;++z) for(int t=0;t<T;++t){
                double capz=0;
                for(int i=z;i<N;i+=mv.nZone)if(plannedU[i][t])capz+=ec[i][t];
                double gap=Dz[z][t]-zAllow[z]-capz;
                if(gap>worst){worst=gap;wz=z;wt=t;resNeed=false;}
            }
            if(worst<=1e-6)break;
            int best=-1;double bestscore=INF;
            for(int i=0;i<N;++i){
                if(wz>=0 && i%mv.nZone!=wz) continue;
                if(plannedU[i][wt])continue;
                int uj=mv.uIdx[i][wt];
                if(uj>=0 && mv.m.lb[uj]>=mv.m.ub[uj]-1e-12 && mv.m.lb[uj]<0.5)continue;
                double sc=(up[i].startup_cold+up[i].shut)/std::max(1.0,up[i].pmax);
                if(sc<bestscore){bestscore=sc;best=i;}
            }
            if(best<0){
                for(int i=0;i<N;++i){
                    if(plannedU[i][wt])continue;
                    int uj=mv.uIdx[i][wt];
                    if(uj>=0 && mv.m.lb[uj]>=mv.m.ub[uj]-1e-12 && mv.m.lb[uj]<0.5)continue;
                    double sc=(up[i].startup_cold+up[i].shut)/std::max(1.0,up[i].pmax);
                    if(sc<bestscore){bestscore=sc;best=i;}
                }
            }
            if(best<0)break;
            int a=std::max(0,wt-2),b=std::min(T-1,wt+2);
            for(int t=a;t<=b;++t) plannedU[best][t]=1;
            enforce_min_ud(plannedU);
            (void)resNeed;
        }
        enforce_min_ud(plannedU);
        if(opt.debug){
            double c,pen; eval_uc(plannedU,c,pen,D,reserveR,downR,Dz,zAllow);
            int online=0;for(int t=0;t<T;++t)for(int i=0;i<N;++i)online+=plannedU[i][t];
            vector<vector<double>> ec(N);for(int i=0;i<N;++i)ec[i]=unit_eff_caps(i,plannedU[i]);
            double gshort=0,zshort=0,rshort=0;int nz=0,ng=0,nr=0;double worstZ=0;int wzt=-1,wzz=-1;
            for(int t=0;t<T;++t){
                double Ucap=0,rescap=0;
                for(int i=0;i<N;++i)if(plannedU[i][t]){Ucap+=ec[i][t];rescap+=std::min(0.1*up[i].pmax,std::max(0.0,ec[i][t]-up[i].pmin));}
                if(D[t]>Ucap+1e-5){gshort+=D[t]-Ucap;ng++;}
                if(reserveR[t]-rescap-std::min(800.0,(double)mv.nBatt*209)>1e-5){rshort+=reserveR[t]-rescap-std::min(800.0,(double)mv.nBatt*209);nr++;}
                for(int z=0;z<mv.nZone;++z){double cz=0;for(int i=z;i<N;i+=mv.nZone)if(plannedU[i][t])cz+=ec[i][t];double gap=Dz[z][t]-zAllow[z]-cz;if(gap>1e-5){zshort+=gap;nz++;if(gap>worstZ){worstZ=gap;wzt=t;wzz=z;}}}
            }
            fprintf(stderr,"[uc] final approxCost=%.1f pen=%.1f onlineAvg=%.1f floorRepairs=%d\n",c,pen,(double)online/T,repairs);
            fprintf(stderr,"[uc] penalty detail gshort=%.1f(%d) zshort=%.1f(%d) worstZ=%.1f z=%d t=%d rshort=%.1f(%d)\n",gshort,ng,zshort,nz,worstZ,wzz,wzt,rshort,nr);
            int mudv=0;
            for(int i=0;i<N;++i){
                vector<int> u(T),vv(T,0),ww(T,0);int prev=up[i].init>0.5?1:0;
                for(int t=0;t<T;++t){int uj=mv.uIdx[i][t];u[t]=(uj>=0&&mv.m.lb[uj]>=mv.m.ub[uj]-1e-12)?(mv.m.lb[uj]>0.5):(plannedU[i][t]?1:0);}
                for(int t=0;t<T;++t){if(u[t]&&!prev)vv[t]=1;if(prev&&!u[t])ww[t]=1;prev=u[t];}
                for(int t=0;t<T;++t){int cv=0,cw=0;for(int s2=std::max(0,t-up[i].min_up+1);s2<=t;++s2)cv+=vv[s2];for(int s2=std::max(0,t-up[i].min_down+1);s2<=t;++s2)cw+=ww[s2];if((u[t]==0&&cv>0)||(u[t]==1&&cw>0)){if(mudv<8)fprintf(stderr,"[uc] MUDviol unit=%d t=%d u=%d cv=%d cw=%d\n",i,t,u[t],cv,cw);mudv++;}}
            }
            fprintf(stderr,"[uc] MUDviol total=%d\n",mudv);
            if(wzz>=0){double capz=0;int no=0;for(int i=wzz;i<N;i+=mv.nZone)if(plannedU[i][wzt]){capz+=ec[i][wzt];no++;}fprintf(stderr,"[uc] worst dz=%.1f allow=%.1f capz=%.1f non=%d\n",Dz[wzz][wzt],zAllow[wzz],capz,no);}
        }
        return true;
    }

    void fix_chosen_batches() {
        for(int g=0;g<mv.nBatch;++g)
            for(auto &c:mv.batchCands[g]) fix(c.col, c.col==chosenBatch[g]?1.0:0.0);
    }

    bool run(const SolverOptions& opt) {
        lo=mv.m.lb; hi=mv.m.ub; x.assign(mv.m.num_cols,0);
        for(int j=0;j<mv.m.num_cols;++j) x[j]=clampd(0.0,lo[j],hi[j]);
        batchPenalty.assign(mv.nZone, vector<double>(mv.T,0));
        if(!extract_unit_params()) return false;
        if(!build_network(opt)) return false;
        if(!build_network_constraints(opt)) return false;

        auto remaining=[&](){ return opt.deadline>=1e90?1e100:(opt.deadline-mono_now()); };

        auto execute_attempt=[&](const SolverOptions& aopt, int attempt, bool show_sched)->bool {
            lastFailT=-1; lastFailZ=-1; lastFailKind=0; lastFailAmt=0.0;
            lo=mv.m.lb; hi=mv.m.ub; x.assign(mv.m.num_cols,0);
            for(int j=0;j<mv.m.num_cols;++j) x[j]=clampd(0.0,lo[j],hi[j]);
            row_dead.assign(mv.m.num_rows,0);
            if(!init_thermal_schedule()) return false;
            if(aopt.debug && show_sched){
                for(int ii:{24,25,29,64}){
                    if(ii>=mv.nThermal) continue;
                    fprintf(stderr,"[sched] unit%d planned/x:",ii);
                    for(int tt=68;tt<=82 && tt<mv.T;++tt){
                        int uj=mv.uIdx[ii][tt],vj=mv.vIdx[ii][tt],wj=mv.wIdx[ii][tt];
                        fprintf(stderr," t%d:U%d/xU%d/v%d/w%d",tt,(int)plannedU[ii][tt],(int)x[uj],(int)x[vj],(int)x[wj]);
                    }
                    fprintf(stderr,"\n");
                }
            }
            fix_chosen_batches();
            if(!init_hydro_battery()) return false;
            fix_remaining_integers();
            int conflicts=propagate_bounds(aopt);
            if(aopt.debug) fprintf(stderr,"[try %d] conflicts=%d\n",attempt,conflicts);
            vector<vector<double>> Rfull,pumpUsed;
            bool ok=solve_direct_dispatch(Rfull,pumpUsed,aopt);
            if(ok){
                complete_direct(Rfull,pumpUsed);
                auto vr=verify_solution(mv.m,x,1e-6);
                if(aopt.debug) fprintf(stderr,"[try %d] verify obj=%.3f rowviol=%d maxrow=%.4g bound=%d int=%d\n",
                    attempt,vr.objective,vr.row_viol,vr.max_row_err,vr.bound_viol,vr.int_viol);
                if(vr.row_viol==0 && vr.bound_viol==0 && vr.int_viol==0){
                    if(!haveBest || vr.objective<bestObj){bestObj=vr.objective;bestX=x;haveBest=true;}
                    return true;
                }
            }
            return false;
        };

        auto repair_planned=[&](int t0,int kind,double amt,int wantZ)->bool {
            int T=mv.T,N=mv.nThermal,Z=mv.nZone;
            if(t0<0 || t0>=T || (int)ucD.size()!=T) return false;
            struct Need { int type; int time; int zone; double orig, rem, weight; }; // 0=up,1=down,2=zone
            vector<Need> needs;
            auto addNeed=[&](int type,int time,int zone,double req,double margin,double weight){
                if(req>0.05) needs.push_back({type,time,zone,req,req+margin,weight});
            };
            bool hasGlobal=false;
            for(int t=0;t<T;++t){
                if((int)failUpNeed.size()==T && failUpNeed[t]>0.5){addNeed(0,t,-1,failUpNeed[t],std::max(0.5,0.005*failUpNeed[t]),1.0);hasGlobal=true;}
                if((int)failDownNeed.size()==T && failDownNeed[t]>0.5){addNeed(1,t,-1,failDownNeed[t],std::max(0.5,0.005*failDownNeed[t]),1.0);hasGlobal=true;}
            }
            if((int)failUpZ.size()==Z){
                for(int t=0;t<T;++t) if((int)failUpNeed.size()==T && failUpNeed[t]>0.5){
                    int zm=-1; double vm=0; for(int z=0;z<Z;++z) if(failUpZ[z][t]>vm){vm=failUpZ[z][t];zm=z;}
                    if(zm>=0 && vm>std::max(0.25,0.20*failUpNeed[t])) addNeed(3,t,zm,vm,std::max(0.5,0.005*vm),1.0);
                }
            }
            if((int)failDownZ.size()==Z){
                for(int t=0;t<T;++t) if((int)failDownNeed.size()==T && failDownNeed[t]>0.5){
                    int zm=-1; double vm=0; for(int z=0;z<Z;++z) if(failDownZ[z][t]>vm){vm=failDownZ[z][t];zm=z;}
                    if(zm>=0 && vm>std::max(0.25,0.20*failDownNeed[t])) addNeed(4,t,zm,vm,std::max(0.5,0.005*vm),1.0);
                }
            }
            int z1=-1,z2=-1; double n1=0,n2=0;
            if((int)failZoneNeed.size()==Z){
                for(int z=0;z<Z;++z){
                    double val=failZoneNeed[z];
                    if(val>n1){n2=n1;z2=z1;n1=val;z1=z;} else if(val>n2){n2=val;z2=z;}
                }
            }
            if(hasGlobal){
                if(z1>=0 && n1>std::max(1.0,1.3*n2)){
                    int tt=failZoneTime[z1]; if(tt<0||tt>=T) tt=t0;
                    addNeed(2,tt,z1,n1,0.5,0.5);
                }
            } else {
                for(int z=0;z<Z;++z) if(failZoneNeed[z]>std::max(0.5,0.25*n1)){
                    int tt=failZoneTime[z]; if(tt<0||tt>=T) tt=t0;
                    addNeed(2,tt,z,failZoneNeed[z],0.5,1.0);
                }
                if(needs.empty()){
                    if(kind==3 && wantZ>=0 && wantZ<Z) addNeed(2,t0,wantZ,std::max(2.0,amt),0.5,1.0);
                    else {
                        int nOnline=0; for(int i=0;i<N;++i) if(plannedU[i][t0]) nOnline++;
                        double req=std::max(5.0,amt*std::max(1,nOnline));
                        addNeed(kind==2?1:0,t0,-1,req,0.5,1.0);
                    }
                }
            }
            if(needs.empty()) return false;
            if(opt.debug){
                fprintf(stderr,"[repair] needs:");
                for(auto &nd:needs) fprintf(stderr," (type=%d t=%d z=%d req=%.3f w=%.2f)",nd.type,nd.time,nd.zone,nd.orig,nd.weight);
                fprintf(stderr,"\n");
            }
            vector<vector<char>> working=plannedU;
            for(int step=0;step<6;++step){
                bool done=true; for(auto &nd:needs) if(nd.rem>0.25) done=false;
                if(done) break;
                double baseC,basePen; eval_uc(working,baseC,basePen,ucD,ucReserveR,ucDownR,ucDz,ucZAllow);
                vector<vector<double>> oldCaps(N);
                for(int i=0;i<N;++i) oldCaps[i]=unit_eff_caps(i,working[i]);
                int best=-1,ba=-1,bb=-1; double bestScore=INF; vector<vector<char>> bestPlan; vector<double> bestRem;
                for(int ni=0;ni<(int)needs.size();++ni){
                    if(needs[ni].rem<=0.25) continue;
                    int reqT=needs[ni].time;
                    for(int i=0;i<N;++i){
                        if(needs[ni].type>=2 && i%Z!=needs[ni].zone) continue;
                        if(working[i][reqT]) continue;
                        int uj0=mv.uIdx[i][reqT];
                        if(uj0>=0 && mv.m.lb[uj0]>=mv.m.ub[uj0]-1e-12 && mv.m.lb[uj0]<0.5) continue;
                        int MU=std::max(1,up[i].min_up);
                        int pre=std::min(6,MU-1);
                        int a=std::max(0,reqT-pre);
                        int b=std::min(T-1,std::max(a+MU-1,reqT+3));
                        if(b-a+1<MU)b=std::min(T-1,a+MU-1);
                        vector<vector<char>> cand=working;
                        for(int tt=a;tt<=b;++tt){
                            int uj=mv.uIdx[i][tt];
                            if(uj>=0 && mv.m.lb[uj]>=mv.m.ub[uj]-1e-12 && mv.m.lb[uj]<0.5) continue;
                            cand[i][tt]=1;
                        }
                        enforce_min_ud(cand);
                        vector<double> newE=unit_eff_caps(i,cand[i]);
                        vector<double> newRem(needs.size());
                        double fracRem=0.0; bool anyCovered=false;
                        for(size_t j=0;j<needs.size();++j){
                            newRem[j]=needs[j].rem;
                            if(needs[j].rem>0.25 && needs[j].time>=a && needs[j].time<=b &&
                               !working[i][needs[j].time] &&
                               (needs[j].type<2 || i%Z==needs[j].zone)){
                                double add=newE[needs[j].time]-oldCaps[i][needs[j].time];
                                if(add>0){
                                    double eff=(needs[j].type==2?0.85:0.65)*add;
                                    double nv=std::max(0.0,needs[j].rem-eff);
                                    if(nv<newRem[j]-1e-9) anyCovered=true;
                                    newRem[j]=nv;
                                }
                            }
                            fracRem+=needs[j].weight*(newRem[j]/std::max(1e-6,needs[j].orig));
                        }
                        if(!anyCovered) continue;
                        double c,pen; eval_uc(cand,c,pen,ucD,ucReserveR,ucDownR,ucDz,ucZAllow);
                        double deltaCost=(c+pen)-(baseC+basePen);
                        double score=(fracRem<=0.01?deltaCost:deltaCost+1.0e6*fracRem);
                        if(score<bestScore){bestScore=score;best=i;ba=a;bb=b;bestPlan=std::move(cand);bestRem=std::move(newRem);}
                    }
                }
                if(best<0) break;
                working=std::move(bestPlan);
                for(size_t j=0;j<needs.size();++j) needs[j].rem=bestRem[j];
                if(opt.debug){
                    double mx=0,fr=0; for(auto &nd:needs){mx=std::max(mx,nd.rem);fr+=nd.weight*nd.rem/std::max(1e-6,nd.orig);}
                    fprintf(stderr,"[retry] repair step=%d unit=%d block=[%d,%d] maxrem=%.3f frac=%.3f\n",step,best,ba,bb,mx,fr);
                }
            }
            plannedU=std::move(working);
            if(opt.debug) fprintf(stderr,"[retry] repair kind=%d t=%d amt=%.4g\n",kind,t0,amt);
            return true;
        };

        bool loadedU=false;
        if(const char* loadU=std::getenv("SOLVER_LOAD_U_FILE")){
            std::ifstream fin(loadU);
            if(fin){
                chosenBatch.assign(mv.nBatch,-1);
                for(int g=0;g<mv.nBatch;++g){
                    int st=-1; fin>>st;
                    for(auto &c:mv.batchCands[g]) if(c.start==st){chosenBatch[g]=c.col;break;}
                }
                plannedU.assign(mv.nU,vector<char>(mv.T,0));
                string bits;
                for(int i=0;i<mv.nU;++i){
                    fin>>bits;
                    for(int t=0;t<mv.T&&t<(int)bits.size();++t) plannedU[i][t]=(bits[t]=='0'?0:1);
                }
                use_planned_commit=true;
                loadedU=true;
            }
        }

        if(!loadedU && remaining()>10.0) optimize_batches(opt, true);

        auto dump_planned=[&](const char* tag){
            const char* path=std::getenv("SOLVER_DUMP_U_FILE");
            if(!path) return;
            std::string fn=std::string(path) + (tag?("."+std::string(tag)):"");
            std::ofstream fout(fn,std::ios::trunc);
            if(!fout) return;
            for(int g=0;g<mv.nBatch;++g){
                int st=-1; for(auto &c:mv.batchCands[g]) if(c.col==chosenBatch[g]){st=c.start;break;}
                fout<<st<<(g+1==mv.nBatch?'\n':' ');
            }
            for(int i=0;i<mv.nU;++i){
                for(int t=0;t<mv.T;++t) fout<<(plannedU[i][t]?'1':'0');
                fout<<'\n';
            }
        };

        if(loadedU && remaining()>8.0){
            use_planned_commit=true;
            SolverOptions aopt=opt;
            aopt.attempt_deadline=mono_now()+std::min(110.0,std::max(5.0,remaining()-6.0));
            aopt.attempt_hard_deadline=(opt.deadline<1e90?opt.deadline-4.0:1e100);
            execute_attempt(aopt,0,true);
        }

        double lenUcScore=INF;
        // Low-cost commitment attempts first, repairing any small feasibility gaps in place.
        if(!loadedU && remaining()>120.0){
            optimize_commitment(opt,0);
            lenUcScore=lastUcScore;
            if(std::getenv("SOLVER_UC_ONLY")) return false;
            dump_planned("lenient");
            use_planned_commit=true;
            for(int attempt=0;attempt<4;++attempt){
                if(remaining()<30.0) break;
                SolverOptions aopt=opt;
                double cap=attempt==0?78.0:72.0;
                double alloc=std::min(cap,std::max(5.0,remaining()-90.0));
                if(alloc<15.0) break;
                aopt.attempt_deadline=mono_now()+alloc;
                aopt.attempt_hard_deadline=(opt.deadline<1e90?opt.deadline-(haveBest?12.0:55.0):1e100);
                if(execute_attempt(aopt,attempt,attempt==0)) break;
                if(std::getenv("SOLVER_LENIENT_ONLY")) return false;
                if(attempt==3) break;
                if(!repair_planned(lastFailT,lastFailKind,lastFailAmt,lastFailZ)) break;
                dump_planned(attempt==0?"lenient_r1":"lenient_r2");
            }
        }

        // Conservative commitment path. If a lenient solution already exists, only try it when
        // its approximate cost is competitive, and keep whichever feasible solution is cheaper.
        if(!loadedU){
            bool tryCons = haveBest ? (remaining()>85.0) : (remaining()>52.0);
            if(tryCons){
                optimize_commitment(opt,1);
                double consScore=lastUcScore;
                bool competitive = !haveBest || (consScore <= lenUcScore + 50000.0);
                if(competitive){
                    dump_planned("cons");
                    use_planned_commit=true;
                    double keep=haveBest?10.0:42.0;
                    for(int attempt=0;attempt<2;++attempt){
                        if(remaining()<keep+10.0) break;
                        SolverOptions aopt=opt;
                        double alloc=std::min(75.0, std::max(5.0, remaining()-keep));
                        if(alloc<12.0) break;
                        aopt.attempt_deadline=mono_now()+alloc;
                        aopt.attempt_hard_deadline=(opt.deadline<1e90?opt.deadline-(haveBest?12.0:42.0):1e100);
                        if(execute_attempt(aopt,attempt+1,false)) break;
                        if(attempt==1) break;
                        if(!repair_planned(lastFailT,lastFailKind,lastFailAmt,lastFailZ)) break;
                    }
                }
            }
        }

        // Guaranteed baseline: initially-on units stay on; add initially-off units all day as needed.
        if(!haveBest && remaining()>10.0){
            use_planned_commit=false;
            if((int)chosenBatch.size()!=mv.nBatch || (mv.nBatch>0 && chosenBatch[0]<0)) init_batches_greedy();
            select_base_off_units(opt);
            for(int attempt=0;attempt<3;++attempt){
                if(remaining()<8.0) break;
                SolverOptions aopt=opt;
                double alloc=std::min(110.0, std::max(4.0, remaining()-6.0));
                aopt.attempt_deadline=mono_now()+alloc;
                aopt.attempt_hard_deadline=(opt.deadline<1e90?opt.deadline-4.0:1e100);
                if(execute_attempt(aopt,attempt+(loadedU?0:2),false)) break;
                if(attempt==2) break;
                if(lastFailT>=0 && attempt==0){
                    for(int z=0;z<mv.nZone;++z) batchPenalty[z][lastFailT]+=2.0e6;
                    optimize_batches(opt,false);
                    select_base_off_units(opt);
                } else {
                    int pick=-1; double best=-1;
                    for(int i=0;i<mv.nThermal;++i){
                        if(up[i].init>0.5 || forceOn[i]) continue;
                        int uj=mv.uIdx[i][std::min(mv.T-1,std::max(0,lastFailT))];
                        if(uj>=0 && mv.m.lb[uj]>=mv.m.ub[uj]-1e-12 && mv.m.lb[uj]<0.5) continue;
                        double sc=up[i].pmax;
                        if(lastFailZ>=0 && lastFailZ<mv.nZone && i%mv.nZone!=lastFailZ) sc*=0.1;
                        if(sc>best){best=sc;pick=i;}
                    }
                    if(pick>=0){
                        forceOn[pick]=1;
                        if(opt.debug) fprintf(stderr,"[retry] baseline force unit %d\n",pick);
                    }
                }
            }
        }
        if(haveBest){
            x=bestX;
            auto vr=verify_solution(mv.m,x,1e-6);
            if(opt.debug) fprintf(stderr,"[portfolio] final obj=%.3f rowviol=%d maxrow=%.4g bound=%d int=%d\n",
                vr.objective,vr.row_viol,vr.max_row_err,vr.bound_viol,vr.int_viol);
            if(vr.row_viol==0 && vr.bound_viol==0 && vr.int_viol==0) return true;
        }
        return false;
    }

};

static void write_json_output(const string& path, const MpsModel& m, const vector<double>& x) {
    string tmp = path + ".tmp." + std::to_string((long long)getpid());
    {
        std::ofstream out(tmp, std::ios::binary | std::ios::trunc);
        if(!out) throw std::runtime_error("cannot open temp output");
        char buf[128];
        out << "{";
        bool first=true;
        for(int j=0;j<m.num_cols;++j){
            double v=x[j];
            if(!std::isfinite(v)) v=0.0;
            if(std::fabs(v)<1e-13) continue;
            if(!first) out << ",";
            first=false;
            out << '"';
            // MPS names are generally safe; escape JSON specials defensively.
            for(char c:m.col_names[j]){
                if(c=='"'||c=='\\') out << '\\';
                out << c;
            }
            out << "\":";
            std::snprintf(buf,sizeof(buf),"%.15g",v);
            out << buf;
        }
        out << "}\n";
        out.flush();
        if(!out) throw std::runtime_error("write output failed");
    }
    if(std::rename(tmp.c_str(), path.c_str())!=0) {
        std::remove(tmp.c_str());
        throw std::runtime_error("rename output failed");
    }
}

int main(int argc, char** argv) {
    if(argc < 3) {
        std::fprintf(stderr, "usage: %s INPUT/model.mps OUTPUT [TOOL]\n", argv[0]);
        return 1;
    }
    auto tstart=std::chrono::steady_clock::now();
    SolverOptions opt;
    opt.debug = (std::getenv("SOLVER_DEBUG")!=nullptr);
    if(const char* dl=std::getenv("MEB_CASE_DEADLINE")) {
        opt.deadline = std::atof(dl);
    }
    MpsModel m;
    if(!parse_mps(argv[1], m)) { std::fprintf(stderr,"failed to parse MPS\n"); return 1; }
    Solver solver;
    if(!solver.mv.prepare(std::move(m))) { std::fprintf(stderr,"failed to prepare model\n"); return 1; }
    bool ok = solver.run(opt);
    auto tend=std::chrono::steady_clock::now();
    if(opt.debug) {
        auto vr=verify_solution(solver.mv.m,solver.x,1e-6);
        std::fprintf(stderr,"[done] ok=%d obj=%.6f rowviol=%d maxrow=%.6g boundviol=%d intviol=%d time=%.3f\n",
            (int)ok,vr.objective,vr.row_viol,vr.max_row_err,vr.bound_viol,vr.int_viol,
            std::chrono::duration<double>(tend-tstart).count());
        vector<pair<double,int>> rvb;
        for(int i=0;i<solver.mv.m.num_rows;++i){
            if(solver.mv.m.row_type[i]=='N')continue;
            double a=0;for(int p=solver.mv.m.row_ptr[i];p<solver.mv.m.row_ptr[i+1];++p)a+=solver.mv.m.row_val[p]*solver.x[solver.mv.m.row_col[p]];
            double e=0;
            if(solver.mv.m.row_lo[i]>-1e90)e=std::max(e,solver.mv.m.row_lo[i]-a);
            if(solver.mv.m.row_hi[i]< 1e90)e=std::max(e,a-solver.mv.m.row_hi[i]);
            if(e>1e-6)rvb.push_back({-e,i});
        }
        std::sort(rvb.begin(),rvb.end());
        for(size_t k=0;k<std::min<size_t>(25,rvb.size());++k){
            int rr=rvb[k].second;
            std::fprintf(stderr,"[viol] %.6g %s",-rvb[k].first,solver.mv.m.row_names[rr].c_str());
            if(solver.mv.m.row_names[rr].rfind("reserve_req[",0)==0){
                int ids[1]; parse_bracket_ints(solver.mv.m.row_names[rr],ids,1);
                int tt=ids[0];
                double sumu=0,sumrp=0,maxcl=0; int ncl=0;
                for(int ii=0;ii<solver.mv.nThermal;++ii){
                    double uv=0; if(ii<(int)solver.lpuRes.size() && tt<(int)solver.lpuRes[ii].size()) uv=solver.lpuRes[ii][tt];
                    int pc=solver.mv.pIdx[ii][tt], rc=solver.mv.rIdx[ii][tt];
                    double rp=(pc>=0&&rc>=0)?solver.x[rc]-solver.x[pc]:0.0;
                    sumu+=uv; sumrp+=rp; double d=fabs(rp-uv); if(d>maxcl){maxcl=d;} if(d>1e-9)ncl++;
                }
                std::fprintf(stderr," [lpuSum=%.9g rMinusP=%.9g clampDiff=%.3g n=%d]",sumu,sumrp,maxcl,ncl);
            }
            if(k<8){std::fprintf(stderr," terms:");for(int pp=solver.mv.m.row_ptr[rr];pp<solver.mv.m.row_ptr[rr+1];++pp){int cc=solver.mv.m.row_col[pp];if(fabs(solver.x[cc])>1e-9)std::fprintf(stderr," %s=%.3g",solver.mv.m.col_names[cc].c_str(),solver.x[cc]);}}
            std::fprintf(stderr,"\n");
        }
        vector<pair<double,int>> bvb;
        for(int j=0;j<solver.mv.m.num_cols;++j){
            double e=0;
            if(solver.x[j]<solver.mv.m.lb[j])e=solver.mv.m.lb[j]-solver.x[j];
            if(solver.x[j]>solver.mv.m.ub[j])e=solver.x[j]-solver.mv.m.ub[j];
            if(e>1e-5)bvb.push_back({-e,j});
        }
        std::sort(bvb.begin(),bvb.end());
        for(size_t k=0;k<std::min<size_t>(15,bvb.size());++k) std::fprintf(stderr,"[bound] %.6g %s x=%.6g [%.6g,%.6g]\n",-bvb[k].first,solver.mv.m.col_names[bvb[k].second].c_str(),solver.x[bvb[k].second],solver.mv.m.lb[bvb[k].second],solver.mv.m.ub[bvb[k].second]);
    }
    if(!ok) return 2;
    try { write_json_output(argv[2], solver.mv.m, solver.x); }
    catch(const std::exception& e) { std::fprintf(stderr,"%s\n",e.what()); return 1; }
    return 0;
}

// Additional direct dispatch implementation is inserted before Solver::run by the build script.
