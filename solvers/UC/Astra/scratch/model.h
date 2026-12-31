#pragma once
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <functional>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <random>
#include <set>
#include <span>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

using namespace std;
using VD = vector<double>;
using VI = vector<int>;
constexpr double INF = 1e50;
constexpr int T = 36;
double now() { return chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count(); }
double startTime=now(), deadline=startTime+1198;
double elapsed(){return now()-startTime;}
double remaining(){return deadline-now();}
void require(bool ok,const char *s){
    if (!ok) {fprintf(stderr,"Unexpected model structure: %s\n",s); exit(1);}
}
struct Var {
    string name;
    double lo=0,hi=INF,c=0;
    int i=-1,t=-1,j=-1;
    bool binary=false;
    char type=0;
    Var(string s,bool b=false): name(s),binary(b),type(s[0]){
        const char *p=name.c_str()+1;
        auto idx=[&](){
            while(*p && (*p<'0'||*p>'9'))p++;
            int k=0;
            while(*p>='0'&&*p<='9')k=10*k+(*p++-'0');
            return k;
        };
        if(type=='d'||type=='f'||type=='o') t=idx(), i=idx();
        else {i=idx();t=idx(); if(type=='k'||type=='x') j=idx();}
    }
};
struct Term {
    double a;
    int v;
};
struct Row {
    double b=0;
    int offset=0,n=0;
    int i=-1,t=-1;
    char sense=0,type=0;
    Row()=default;
    Row(char sense,const char *name):sense(sense),type(*name) {
        char *p;
        i=strtol(name+1,&p,10);
        if (*p=='[') t=i,i=atoi(p+1);
    }
};
struct Model {
    vector<Row> rows;
    vector<Var> vars;
    vector<Term> entries;
    int ng=0,nb=0,nf=0;
    span<const Term> terms(const Row &r) const { return span<const Term>(entries.data()+r.offset,r.n); }
    void read(const char *file) {
        FILE *f=fopen(file,"r"); require(f,"Cannot read model");
        char buf[4096];
        string obj,prev;
        unordered_map<string,int> rmap,vmap;
        rmap.reserve(1000000);vmap.reserve(500000);
        vector<pair<int,int>> pos;
        VD val;
        pos.reserve(3600000); val.reserve(3600000);
        rows.reserve(1000000);vars.reserve(500000);
        bool integer=false;
        int section=0;
        while(fgets(buf,sizeof(buf),f)){
            if(*buf=='*'||*buf=='\n')continue;
            char *words[7],*p=buf;
            int n=0;
            while(*p&&n<7){
                if (*p<=' '){p++;continue;}
                words[n++]=p;
                while (*p>' ')p++;
                if(*p)*p++=0;
            }
            if(!n)continue;
            if(*buf>' '){
                if(!strcmp(words[0],"ROWS")) section=1;
                if(!strcmp(words[0],"COLUMNS")) section=2;
                if(!strcmp(words[0],"RHS")) section=3;
                if(!strcmp(words[0],"BOUNDS")) section=4;
                if(!strcmp(words[0],"ENDATA"))break;
                continue;
            }
            if(section==1){
                if(*words[0]=='N')obj=words[1];
                else {
                    rmap.emplace(words[1],rows.size());
                    rows.emplace_back(*words[0],words[1]);
                }
            }
            if(section==2){
                if(!strcmp(words[1],"'MARKER'")){integer=!strcmp(words[2],"'INTORG'");continue;}
                if(prev!=words[0]){
                    prev=words[0]; vmap.emplace(prev,vars.size());
                    Var &v=vars.emplace_back(prev,integer);
                    if(v.type=='u')ng=max(ng,v.i+1);
                    if(v.type=='d')nb=max(nb,v.i+1);
                    if(v.type=='f')nf=max(nf,v.i+1);
                }
                for(int k=1;k+1<n;k+=2){
                    double a=strtod(words[k+1],nullptr);
                    if(obj==words[k])vars.back().c=a;
                    else {
                        int r=rmap.at(words[k]);
                        rows[r].n++;
                        pos.emplace_back(r,vars.size()-1);
                        val.push_back(a);
                    }
                }
            }
            if(section==3){
                for(int k=1;k+1<n;k+=2)
                    if(obj!=words[k])rows[rmap.at(words[k])].b=strtod(words[k+1],nullptr);
            }
            if(section==4){
                Var &v=vars[vmap.at(words[2])];
                string_view b=words[0];
                double h=n>3?strtod(words[3],nullptr):0;
                if(b=="BV")v.binary=true,v.lo=max(v.lo,0.),v.hi=min(v.hi,1.);
                else if(b=="FX")v.lo=v.hi=h;
                else if(b=="LO"||b=="LI")v.lo=h;
                else if(b=="UP"||b=="UI")v.hi=h;
                else if(b=="FR")v.lo=-INF,v.hi=INF;
                else if(b=="MI")v.lo=-INF;
                else require(false,"Bounds");
            }
        }
        fclose(f);
        entries.resize(pos.size());
        int off=0;
        for(auto &r:rows){r.offset=off;off+=r.n;r.n=0;}
        for(int i=0;i<(int)pos.size();i++){
            auto [row,v]=pos[i]; Row &r=rows[row];
            entries[r.offset+r.n++]={val[i],v};
        }
        fprintf(stderr,"%.2fs  %d units, %d buses, %d lines, %zu rows, %zu columns\n",elapsed(),ng,nb,nf,rows.size(),vars.size());
    }
    double validate(const VD &sol, bool verbose=true)const{
        int nbad=0;
        double err=0,cost=0;
        for(int i=0;i<(int)vars.size();i++){
            const Var &v=vars[i]; double x=sol[i];
            if(!isfinite(x))return INF;
            cost+=x*v.c;
            double e=max(v.lo-x,x-v.hi);
            if(v.binary)e=max(e,abs(x-round(x)));
            err=max(err,e);
            if(e>8e-7 && nbad++<6 && verbose)fprintf(stderr,"Bad %s = %.12g\n",v.name.c_str(),x);
        }
        for(const Row &r:rows){
            double e=-r.b;
            for(auto [a,v]:terms(r)) e+=a*sol[v];
            if(r.sense=='E')e=abs(e);
            if(r.sense=='G')e=-e;
            err=max(err,e);
            if(e>8e-7 && nbad++<6 && verbose){
                fprintf(stderr,"Bad row %c(%d,%d) %.9g",r.type,r.i,r.t,e);
                if(r.n<20)for(auto [a,v]:terms(r))fprintf(stderr," %g*%s(%g)",a,vars[v].name.c_str(),sol[v]);
                fprintf(stderr," %c %g\n",r.sense,r.b);
            }
        }
        if(verbose)fprintf(stderr,"%.2fs obj %.6f, max error %.3g, %d bad\n",elapsed(),cost,err,nbad);
        return nbad==0?cost:INF;
    }
    bool write(const char *file,const VD &sol)const{
        string tmp=string(file)+".tmp";
        FILE *f=fopen(tmp.c_str(),"w");
        if(!f){perror("Cannot open output");return false;}
        fputc('{',f);
        bool first=true;
        for(int i=0;i<(int)vars.size();i++)if(sol[i]!=0){
            if(!first)fputc(',',f);
            fprintf(f,"\"%s\":%.17g",vars[i].name.c_str(),sol[i]);first=false;
        }
        fputs("}\n",f);
        long size=ftell(f);
        bool ok=!ferror(f)&&size>0&&size<32*1024*1024;
        if(fclose(f)==0&&ok&&rename(tmp.c_str(),file)==0)return true;
        remove(tmp.c_str());
        fprintf(stderr,"Could not publish solution file\n");
        return false;
    }
};
