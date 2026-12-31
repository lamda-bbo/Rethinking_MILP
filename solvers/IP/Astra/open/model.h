#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <cctype>
#include <functional>
#include <unistd.h>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;

inline double now() {
    timespec t;
    clock_gettime(CLOCK_MONOTONIC,&t);
    return t.tv_sec + t.tv_nsec*1.e-9;
}

struct V {
    double x=0, y=0, z=0;
    double &operator[](int k) { return k==0 ? x : (k==1 ? y : z); }
    double operator[](int k) const { return k==0 ? x : (k==1 ? y : z); }
    V operator+(V a) const { return {x+a.x,y+a.y,z+a.z}; }
    V operator-(V a) const { return {x-a.x,y-a.y,z-a.z}; }
    V operator*(double a) const { return {x*a,y*a,z*a}; }
    V operator/(double a) const { return *this*(1./a); }
    V& operator+=(V a) {return *this=*this+a;}
    V& operator-=(V a) {return *this=*this-a;}
    double sum() const { return x+y+z; }
    double dot(V a) const { return x*a.x+y*a.y+z*a.z; }
    double norm2() const { return dot(*this); }
    V hi(V a={0,0,0}) const {return {max(x,a.x),max(y,a.y),max(z,a.z)};}
    double largest() const {return max(x,max(y,z));}
};
ostream& operator<<(ostream& out, V a) {
    return out<<'('<<a.x<<','<<a.y<<','<<a.z<<')';
}

string name(const string& prefix, int i, int j) {
    return prefix+"_"+to_string(i)+"_"+to_string(j);
}
using Assignment = vector<int>;

struct Model {
    double start=now(), end=start+298;
    string output;
    int n=0, m=0;
    vector<V> weight, supply;
    V cap, target, cost, penalty;
    double best=1e30;
    Assignment solution;
    mt19937 rng{1251};

    // Read the free-format model. Test for identical bins and the expected row structure.
    void read(const string &file) {
        auto check=[](bool ok){ if (!ok) throw runtime_error("unsupported MPS"); };
        ifstream f(file);
        string section, key, line, var, row, obj;
        map<string,char> rows;
        map<string,map<string,double>> cols;
        map<string,double> rhs;
        map<string,string> bounds;
        int md=0;
        while (getline(f,line)) {
            istringstream in(line);
            if (!(in>>key) || key[0]=='*') continue;
            if (!isspace(static_cast<unsigned char>(line[0]))) {
                if (key=="ENDATA") break;
                check(key=="NAME" || key=="ROWS" || key=="COLUMNS" || key=="RHS" || key=="BOUNDS");
                section=key;
            } else if (section=="ROWS") {
                in>>row;
                if (key=="N") obj=row;
                else {
                    rows[row]=key[0];
                    if (row.starts_with("copies_ct_")) n++;
                    if (row.starts_with("supply_ct_")) md++;
                }
            } else if (section=="BOUNDS") {
                string setName;
                in>>setName>>var;
                check(!bounds.count(var));
                if (key=="UP") {
                    double value=0;
                    in>>value;
                    check(value>=1.);
                } else check(key=="BV");
                bounds[var]=key;
            } else if (section=="COLUMNS" || section=="RHS") {
                double val;
                while (in>>row>>val) {
                    if (section=="RHS") rhs[row]=val;
                    else cols[key][row]+=val;
                }
            }
        }
        m=md/3;
        check(n>0 && m>0 && (int)rows.size()==n+m*9 && (int)cols.size()==(n+3)*m+3);
        weight.resize(n);
        supply.resize(n);
        for (int i=0;i<n;i++) {
            string c="copies_ct_"+to_string(i);
            check(rows[c]=='E' && rhs[c]==1.);
            for (int b=0;b<m;b++) {
                string id=name("place",i,b);
                check(bounds[id]=="BV");
                auto &col=cols.at(id);
                check(col[c]==1.);
                for(int k=0;k<3;k++) {
                    double w=col[name("deficit_ct",b,k)], s=col[name("supply_ct",b,k)];
                    check(w>=0 && s>=0 && isfinite(w) && isfinite(s));
                    if (b==0) {weight[i][k]=w; supply[i][k]=s;}
                    else check(w==weight[i][k] && s==supply[i][k]);
                }
                check(col.size()==7);
            }
        }
        for(int k=0;k<3;k++) {
            string id="max_deficit_"+to_string(k);
            check(bounds[id]=="UP");
            auto &mx=cols.at(id);
            penalty[k]=mx[obj];
            check(penalty[k]>0);
            for(int b=0;b<m;b++) {
                string s=name("supply_ct",b,k), d=name("deficit_ct",b,k), g=name("max_deficit_ct",b,k);
                string dfName=name("deficit",b,k);
                check(bounds[dfName]=="UP");
                auto &df=cols.at(dfName);
                if (!b) {cap[k]=rhs[s]; target[k]=rhs[d]; cost[k]=df[obj];}
                check(rows[s]=='L' && cap[k]==rhs[s] && rows[d]=='G' && target[k]==rhs[d] &&
                      rows[g]=='G' && rhs[g]==0 && mx[g]==1. && df[g]==-1. && df[d]==1. &&
                      df.size()==3 && df[obj]==cost[k] && cost[k]>=0 && target[k]>0 && target[k]<=1.);
            }
            check((int)mx.size()==m+1);
        }
    }

    // Recompute from the original MPS coefficients, including the independent supply rows.
    double evaluate(const Assignment &bin, bool save=true) {
        vector<V> w(m), s(m), d(m);
        for(int i=0;i<n;i++) {
            int b=bin.at(i);
            if (b<0 || b>=m) return 1.e30;
            w[b]+=weight[i]; s[b]+=supply[i];
        }
        V mx, total;
        for(int b=0;b<m;b++) {
            if ((s[b]-cap).largest()>1.e-12) return 1.e30;
            d[b]=(target-w[b]).hi();
            total+=d[b]; mx=mx.hi(d[b]);
        }
        double val=penalty.dot(mx)+cost.dot(total);
        if (!isfinite(val)) return 1.e30;
        if (save && val<best-1.e-12) {
            string tmp=output+".tmp."+to_string(getpid());
            ofstream f(tmp);
            f<<setprecision(17)<<"{";
            for(int i=0;i<n;i++) f<<"\""<<name("place",i,bin[i])<<"\":1,";
            for(int b=0;b<m;b++) for(int k=0;k<3;k++)
                f<<"\""<<name("deficit",b,k)<<"\":"<<d[b][k]<<",";
            for(int k=0;k<3;k++) f<<"\"max_deficit_"<<k<<"\":"<<mx[k]<<(k==2?"}":",");
            f.close();
            if (!f || rename(tmp.c_str(),output.c_str())) throw runtime_error("cannot write output");
            best=val; solution=bin;
        }
        return val;
    }

    vector<int> order() const {
        vector<int> p(n); iota(p.begin(),p.end(),0);
        sort(p.begin(),p.end(),[&](int i,int j){return weight[i].sum()>weight[j].sum();});
        return p;
    }
    void greedy() {
        Assignment a(n);
        vector<V> w(m);
        for (int i:order()) {
            int b=0;
            for (int j=1;j<m;j++) if (weight[i].dot(w[j])<weight[i].dot(w[b])) b=j;
            a[i]=b; w[b]+=weight[i];
        }
        evaluate(a);
    }
};
