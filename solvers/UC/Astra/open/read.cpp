#include <charconv>
#include <cmath>
#include <cstring>
#include <fstream>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

using namespace std;
using SV = string_view;

struct MPS {
    string names;
    vector<double> cost, lo, hi, lower, upper, value;
    vector<int> index, start, type;
    string rowtype;
    static double number(SV s) {
        if (s.size() && s[0]=='+') s.remove_prefix(1);
        double x;
        auto ret=from_chars(s.begin(),s.end(),x);
        if (ret.ec!=errc{} || ret.ptr!=s.end()) throw runtime_error("Invalid number "+string(s));
        return x;
    }
    void parse(const char *path){
        ifstream file(path,ios::binary|ios::ate);
        file.exceptions(ios::failbit|ios::badbit);
        string data(file.tellg(),' ');
        file.seekg(0); file.read(data.data(),data.size());
        unordered_map<SV,int> ri,ci;
        ri.reserve(data.size()/150); ci.reserve(data.size()/300);
        index.reserve(data.size()/40); value.reserve(data.size()/40);
        enum{NONE,ROW,COL,RHS,BOUNDS} section=NONE;
        bool integer=false;
        SV prev, obj;
        int col=-1;
        const char *p=data.data(),*end=p+data.size();
        while(p<end){
            SV t[6];
            int n=0;
            bool header=(*p>' ');
            if (*p=='*'){
                while(p<end && *p!='\n') ++p;
            }
            while (p<end && *p!='\n'){
                if (*p<=' ') {++p; continue;}
                auto s=p;
                while(p<end && *p>' ') ++p;
                if(n<6) t[n++]=SV(s,p-s);
            }
            if(p<end) ++p;
            if (!n) continue;
            if(header) {
                if(t[0]=="NAME") continue;
                if(t[0]=="ENDATA") break;
                if(t[0]=="ROWS") section=ROW;
                else if(t[0]=="COLUMNS") section=COL;
                else if(t[0]=="RHS") section=RHS;
                else if(t[0]=="BOUNDS") section=BOUNDS;
                else throw runtime_error("unexpected section "+string(t[0]));
                continue;
            }
            if(section==ROW){
                if(t[0]=="N"){obj=t[1];continue;}
                ri.emplace(t[1],lower.size());
                rowtype+=t[1][0];
                lower.push_back(t[0]=="L"?-INFINITY:0);
                upper.push_back(t[0]=="G"?INFINITY:0);
            } else if(section==COL){
                if(t[1]=="'MARKER'"){integer=(t[2]=="'INTORG'");continue;}
                if(t[0]!=prev){
                    prev=t[0]; ++col;
                    ci.emplace(prev,col);
                    names+=prev; names+='\n';
                    lo.push_back(0); hi.push_back(integer?1:INFINITY);
                    cost.push_back(0); type.push_back(integer);
                    start.push_back(index.size());
                }
                for(int j=1;j+1<n;j+=2){
                    auto x=number(t[j+1]);
                    if(t[j]==obj) cost.back()+=x;
                    else if(x!=0){
                        index.push_back(ri.at(t[j]));
                        value.push_back(x);
                    }
                }
            } else if(section==RHS){
                for(int j=1;j+1<n;j+=2){
                    if(t[j]==obj) continue;
                    int i=ri.at(t[j]);
                    auto x=number(t[j+1]);
                    if(isfinite(lower[i])) lower[i]=x;
                    if(isfinite(upper[i])) upper[i]=x;
                }
            } else if(section==BOUNDS){
                int j=ci.at(t[2]);
                auto b=t[0];
                if (b=="UP" || b=="UI") hi[j]=number(t[3]);
                else if(b=="LO" || b=="LI") lo[j]=number(t[3]);
                else if(b=="FX") lo[j]=hi[j]=number(t[3]);
                else if(b=="BV") {if(lo[j]<0)lo[j]=0;if(hi[j]>1)hi[j]=1;type[j]=1;}
                else if(b=="FR") {lo[j]=-INFINITY;hi[j]=INFINITY;}
                else if(b=="MI") lo[j]=-INFINITY;
                else if(b=="PL") hi[j]=INFINITY;
                else throw runtime_error("bound "+string(b));
                if(b=="UI" || b=="LI") type[j]=1;
            }
        }
        start.push_back(index.size());
        if(ci.size()!=cost.size() || ri.size()!=lower.size()) throw runtime_error("repeated name");
    }
};
extern "C" MPS* read_mps(const char* path, void** ptr, int* sizes){
    try {
        auto m=make_unique<MPS>();
        m->parse(path);
        void* src[]={m->cost.data(),m->lo.data(),m->hi.data(),m->type.data(),m->lower.data(),m->upper.data(),
            m->start.data(),m->index.data(),m->value.data(),m->names.data(),m->rowtype.data()};
        int count[]={int(m->cost.size()),int(m->lower.size()),int(m->value.size())};
        memcpy(ptr,src,sizeof(src)); memcpy(sizes,count,sizeof(count));
        return m.release();
    }catch(const exception& e){cerr<<e.what()<<endl;return nullptr;}
}
extern "C" void release_mps(MPS* m){delete m;}
