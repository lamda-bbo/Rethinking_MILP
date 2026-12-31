#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;

static double now() {
    timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + ts.tv_nsec * 1e-9;
}
static const double startTime = now();
static double deadline;
static bool done() { return now() >= deadline; }

struct V {
    double a[3] = {};
    double& operator[](int d) { return a[d]; }
    double operator[](int d) const { return a[d]; }
    V operator+(V b) const { return {a[0]+b[0],a[1]+b[1],a[2]+b[2]}; }
    V operator-(V b) const { return {a[0]-b[0],a[1]-b[1],a[2]-b[2]}; }
    V operator*(double t) const { return {a[0]*t,a[1]*t,a[2]*t}; }
    double dot(V b) const { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
    double sum() const { return a[0]+a[1]+a[2]; }

    V vmax(V b) const { return {max(a[0],b[0]),max(a[1],b[1]),max(a[2],b[2])}; }
    V pos() const { return vmax({}); }
};
ostream& operator<<(ostream& os, V b) { return os << "(" << b[0] << "," << b[1] << "," << b[2] << ")"; }

// Free-format MPS for the item placement model. Keep supply coefficients
// separate from the coefficients used to compute deficits: their scales
// and rounding in the original file differ.
struct Instance {
    int n=0, bins=0, dims=0;
    struct Item {
        string name;
        vector<double> load,supply;
    };
    struct Bin {
        vector<Item> item;
        vector<double> target,cap,price,upper;
        vector<string> name;
    };
    vector<Bin> bin;
    vector<double> mxprice,mxupper;
    vector<string> mxname;
    string output;

    void allocate() {
        if(!n || !bins || !dims) throw runtime_error("Missing placement rows");
        bin.resize(bins);
        for(auto& z:bin) {
            z.item.resize(n);
            for(auto& t:z.item) {
                t.load.resize(dims);
                t.supply.resize(dims);
            }
            z.target.resize(dims);
            z.cap.resize(dims);
            z.price.resize(dims);
            z.upper.assign(dims,1e100);
            z.name.resize(dims);
        }
        mxprice.resize(dims);
        mxupper.assign(dims,1e100);
        mxname.resize(dims);
    }
    void read(const string& file,const string& out) {
        output=out;
        ifstream input(file);
        string line, part, objective;
        while(getline(input,line)) {
            if(line.empty() || line[0]=='*') continue;
            istringstream iss(line);
            string name,row;
            if(!(iss>>name)) continue;
            if(line[0]!=' ' && line[0]!='\t') {
                part=name;
                if(part=="COLUMNS") allocate();
                continue;
            }
            double val;
            int i,b,d,r;
            if(part=="ROWS") {
                iss>>row;
                if(name=="N") objective=row;
                if(sscanf(row.c_str(),"copies_ct_%d",&i)==1) n=max(n,i+1);
                if(sscanf(row.c_str(),"supply_ct_%d_%d",&b,&d)==2) {
                    bins=max(bins,b+1);
                    dims=max(dims,d+1);
                }
            } else if(part=="COLUMNS") {
                if(sscanf(name.c_str(),"place_%d_%d",&i,&b)==2) {
                    Item& t=bin.at(b).item.at(i);
                    t.name=name;
                    while(iss>>row>>val) {
                        if(sscanf(row.c_str(),"deficit_ct_%d_%d",&r,&d)==2) t.load.at(d)=val;
                        if(sscanf(row.c_str(),"supply_ct_%d_%d",&r,&d)==2) t.supply.at(d)=val;
                    }
                } else if(sscanf(name.c_str(),"deficit_%d_%d",&b,&d)==2) {
                    bin.at(b).name.at(d)=name;
                    while(iss>>row>>val) if(row==objective) bin[b].price[d]=val;
                } else if(sscanf(name.c_str(),"max_deficit_%d",&d)==1) {
                    mxname.at(d)=name;
                    while(iss>>row>>val) if(row==objective) mxprice[d]=val;
                }
            } else if(part=="RHS") {
                while(iss>>row>>val) {
                    if(sscanf(row.c_str(),"deficit_ct_%d_%d",&b,&d)==2) bin.at(b).target.at(d)=val;
                    if(sscanf(row.c_str(),"supply_ct_%d_%d",&b,&d)==2) bin.at(b).cap.at(d)=val;
                }
            } else if(part=="BOUNDS" && name=="UP") {
                string var;
                if(iss>>row>>var>>val) {
                    if(sscanf(var.c_str(),"deficit_%d_%d",&b,&d)==2) bin.at(b).upper.at(d)=val;
                    if(sscanf(var.c_str(),"max_deficit_%d",&d)==1) mxupper.at(d)=val;
                }
            }
        }
        if(bin.empty()) throw runtime_error("Could not read model");
    }
};

using Solution=vector<vector<int>>;
static Instance input;
static double best=1e100;
static void offer(const Solution& sol) {
    const auto& a=input;
    vector<int> assignment(a.n,-1);
    vector<vector<double>> deficits(a.bins,vector<double>(a.dims));
    vector<double> md(a.dims);
    double obj=0;
    for(int b=0;b<a.bins;b++) {
        const auto& z=a.bin[b];
        vector<double> load(a.dims),used(a.dims);
        for(int i:sol[b]) {
            if(i<0 || i>=a.n || assignment[i]!=-1 || z.item[i].name.empty()) return;
            assignment[i]=b;
            for(int d=0;d<a.dims;d++) {
                load[d]+=z.item[i].load[d];
                used[d]+=z.item[i].supply[d];
            }
        }
        for(int d=0;d<a.dims;d++) {
            if(used[d]>z.cap[d]+1.e-11) return;
            double v=deficits[b][d]=max(0.,z.target[d]-load[d]);
            if(v>z.upper[d]+1.e-11 || v>a.mxupper[d]+1.e-11) return;
            md[d]=max(md[d],v);
            obj+=v*z.price[d];
        }
    }
    for(int d=0;d<a.dims;d++) obj+=md[d]*a.mxprice[d];
    if(!(obj<best-1.e-12)) return;
    if(find(assignment.begin(),assignment.end(),-1)!=assignment.end()) return;
    ostringstream oss;
    oss<<setprecision(17)<<"{";
    for(int i=0;i<a.n;i++) oss<<(i?",":"")<<"\""<<a.bin[assignment[i]].item[i].name<<"\":1";
    for(int b=0;b<a.bins;b++) for(int d=0;d<a.dims;d++) if(deficits[b][d]>0)
        oss<<",\""<<a.bin[b].name[d]<<"\":"<<deficits[b][d];
    for(int d=0;d<a.dims;d++) if(md[d]>0) oss<<",\""<<a.mxname[d]<<"\":"<<md[d];
    oss<<"}\n";
    string tmp=a.output+".tmp";
    ofstream file(tmp);
    file<<oss.str();
    file.close();
    if(!file || rename(tmp.c_str(),a.output.c_str())) throw runtime_error("Cannot save output");
    best=obj;
    cerr<<fixed<<setprecision(4)<<now()-startTime<<" best "<<setprecision(10)<<obj<<"\n";
}

// Compact data for the symmetric three-resource search.
struct Model {
    int n,bins,h,m;
    vector<V> x;
    V target,price,mxprice,total;
    vector<int> large, small;

    bool extract(const Instance& src) {
        n=src.n;
        bins=src.bins;
        if(n>128 || src.dims!=3) return false;
        const auto& proto=src.bin[0];
        for(auto& z:src.bin) {
            if(z.target!=proto.target || z.cap!=proto.cap || z.price!=proto.price) return false;
            for(int i=0;i<n;i++) if(z.item[i].load!=proto.item[i].load ||
                    z.item[i].supply!=proto.item[i].supply || z.item[i].name.empty()) return false;
        }
        for(int d=0;d<3;d++) {
            target[d]=proto.target[d];
            price[d]=proto.price[d];
            mxprice[d]=src.mxprice[d];
        }
        x.resize(n);
        for(int i=0;i<n;i++) {
            for(int d=0;d<3;d++) x[i][d]=proto.item[i].load[d];
            total=total+x[i];
            (x[i].sum()>0.5*target.sum()?large:small).push_back(i);
        }
        h=large.size();
        m=bins-h;
        return h<=9 && m>0 && m<=10;
    }
};
static Model a;
