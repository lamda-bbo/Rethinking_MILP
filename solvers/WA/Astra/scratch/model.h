#pragma once
#include <algorithm>
#include <atomic>
#include <thread>
#include <mutex>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <string>
#include <vector>
#include <utility>
#include <random>
#include <unordered_map>
#include <stdexcept>
using namespace std;
using Vec=vector<double>;
using Ints=vector<int>;

double now() {
    timespec ts;
    clock_gettime(CLOCK_MONOTONIC,&ts);
    return ts.tv_sec + ts.tv_nsec*1e-9;
}
double started=now(), deadline;
double elapsed() { return now()-started; }

struct Variable {
    string name;
    double upper=1e30, cost=0;
    bool binary=false;
};
struct Row {
    char kind;
    double rhs=0;
    vector<pair<int,double>> coef;
};
struct Link {
    int i,j,col;
};
struct Model {
    // The workload MPS family uses worker_used_j and reserved_capacity_i_j.
    // Drop fixed-zero links from the relaxation. Keep all columns and
    // original rows separately to validate the actual output.
    int m=0, n=0; // workloads, workers
    Vec cap, demand, cost;
    vector<Link> edges;
    Ints worker;
    vector<Ints> jobs, workers; // incident edges
    vector<Variable> var;
    vector<Row> rows;

    void read(const char *filename) {
        FILE *f=fopen(filename,"r");
        if(!f) throw runtime_error("cannot open model");
        unordered_map<string,int> cols, rmap;
        rmap.reserve(70000);
        cols.reserve(70000);
        string section;
        char line[4096];
        int col=-1;
        // The files are free-format MPS, with fixed-zero, upper and binary bounds.
        while(fgets(line,sizeof(line),f)){
            if(line[0]=='*') continue;
            char* w[8]; int len=0;
            for(char *p=line; *p && len<8; ){
                if(*p<=' '){p++;continue;}
                w[len++]=p;
                while(*p>' ') p++;
                if(*p)*p++=0;
            }
            if(!len) continue;
            if(w[0]==line){section=w[0];continue;}
            if(section=="ROWS"){
                rmap[w[1]]=rows.size();
                rows.push_back({w[0][0],0,{}});
            }else if(section=="COLUMNS" || section=="RHS"){
                if(len<3 || !strcmp(w[1],"'MARKER'")) continue;
                bool rhs=section=="RHS";
                if(!rhs && (col<0 || var[col].name!=w[0])){
                    auto p=cols.emplace(w[0],var.size());
                    if(p.second) var.push_back({w[0]});
                    col=p.first->second;
                }
                for(int k=1;k+1<len;k+=2){
                    Row &r=rows[rmap.at(w[k])];
                    double a=strtod(w[k+1],nullptr);
                    if(rhs) r.rhs=a;
                    else if(r.kind=='N') var[col].cost=a;
                    else r.coef.emplace_back(col,a);
                }
            }else if(section=="BOUNDS"){
                Variable &v=var[cols.at(w[2])];
                if(!strcmp(w[0],"BV")){
                    v.binary=true;
                    v.upper=1;
                }else if(len>=4) v.upper=strtod(w[3],nullptr);
            }
        }
        fclose(f);
        for(const auto &[name,id]:rmap){
            int i=-1,j=-1;
            if(sscanf(name.c_str(),"worker_capacity_ct_%d",&j)==1)
                n=max(n,j+1);
            if(sscanf(name.c_str(),"workload_ct_%d_failure_%d",&i,&j)==2)
                m=max(m,i+1);
        }
        jobs.resize(m); workers.resize(n);
        cap.resize(n); cost.resize(n); worker.resize(n);
        demand.resize(m);
        for(const auto &[name,id]:rmap){
            int i=-1,j=-1;
            if(sscanf(name.c_str(),"worker_capacity_ct_%d",&j)==1)
                cap[j]=rows[id].rhs;
            if(sscanf(name.c_str(),"workload_ct_%d_failure_%d",&i,&j)==2)
                demand[i]=max(demand[i],rows[id].rhs);
        }
        for(int k=0;k<(int)var.size();k++){
            int j;
            if(sscanf(var[k].name.c_str(),"worker_used_%d",&j)==1){
                worker[j]=k; cost[j]=var[k].cost;
            }
        }
        // Group edges by worker for the small dense systems below.
        for(int j=0;j<n;j++) for(int i=0;i<m;i++){
            auto it=cols.find("reserved_capacity_"+to_string(i)+"_"+to_string(j));
            if(it==cols.end() || var[it->second].upper==0 || cap[j]<=0) continue;
            jobs[i].push_back(edges.size());
            workers[j].push_back(edges.size());
            edges.push_back({i,j,it->second});
        }
    }

    double violation(const Vec &v) const {
        double worst=0;
        for(int k=0;k<(int)var.size();k++){
            if(!isfinite(v[k])) return 1e30;
            worst=max({worst,-v[k],v[k]-var[k].upper});
            if(var[k].binary) worst=max(worst,abs(v[k]-round(v[k])));
        }
        for(auto &r:rows){
            double s=-r.rhs;
            for(auto [k,a]:r.coef) s+=a*v[k];
            if(r.kind=='G' || r.kind=='E') worst=max(worst,-s);
            if(r.kind=='L' || r.kind=='E') worst=max(worst,s);
        }
        return worst;
    }
};
struct Answer {
    const Model &M;
    string path;
    atomic<double> best{1e30};
    atomic<bool> done{false};
    bool unit=true;
    mutex write_lock;
    Ints on;
    double worst=1e30;
    Answer(const Model &M,string path):M(M),path(move(path)) {
        for(double c:M.cost) if(c!=1)unit=false;
    }
    double target()const {return best.load()-(unit?1.:0.);}
    bool expired(double stop)const {return done.load(memory_order_relaxed)||now()>=stop;}

    bool offer(const Vec &flow,double drop=0,bool polish=false) {
        // Recover the binary selections from the allocation. Discard
        // small inactive flows only if the entire original model passes.
        Vec x=flow;
        Ints used(M.n,0);
        double obj=0;
        for(int j=0;j<M.n;j++){
            double sum=0;
            for(int e:M.workers[j]) sum+=x[e];
            if(sum>drop) {used[j]=1; obj+=M.cost[j];}
            else for(int e:M.workers[j]) x[e]=0;
        }
        if(obj>=best-1e-8 && !polish)return false;
        Vec v(M.var.size(),0);
        for(int j=0;j<M.n;j++) v[M.worker[j]]=used[j];
        for(int e=0;e<(int)x.size();e++) v[M.edges[e].col]=x[e];
        double err=M.violation(v);
        if(err>3e-7) return false;
        lock_guard<mutex> lock(write_lock);
        if(obj>=best-1e-8 && (!polish || obj>best || err>=worst)) return false;
        string tmp=path+".tmp";
        FILE *f=fopen(tmp.c_str(),"w");
        if(!f) throw runtime_error("cannot open answer");
        fprintf(f,"{");
        bool first=true;
        for(int k=0;k<(int)v.size();k++) if(v[k]!=0){
            fprintf(f,"%s\"%s\":%.17g",first?"":",",M.var[k].name.c_str(),v[k]);
            first=false;
        }
        fprintf(f,"}\n");
        if(fclose(f) || rename(tmp.c_str(),path.c_str())) throw runtime_error("cannot save answer");
        on=move(used); worst=err; best=obj;
        fprintf(stderr,"%.3f  solution %.8g  max error %.3g\n",elapsed(),obj,err);
        return true;
    }
};
