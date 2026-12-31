// Network projection and independent evaluation of the original linear model.
#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>
using namespace std;

static void require(bool ok, const char* what) {
    if (!ok) throw runtime_error(what);
}

using Terms = vector<pair<int,double>>;
struct Row {
    Terms terms;
    double rhs = 0;
    char sense;
    char kind;
    int hour;
};

struct Pivot {
    int r, c;
    double inverse;
    Terms low, high;
};

// Sparse factorization with a Markowitz pivot selection. A is the flow
// part of the nodal balance and cycle equations, omitting a reference bus.
struct Factor {
    vector<Pivot> piv;
    vector<Terms> matrix;
    explicit Factor(const vector<Terms>& a) : matrix(a) {
        int n = a.size();
        vector<map<int,double>> rows(n);
        vector<set<int>> cols(n);
        for (int i = 0; i < n; i++) for (auto [j,x] : a[i]) {
            rows[i][j] += x;
            cols[j].insert(i);
        }
        for (int step = 0; step < n; step++) {
            int score = 1e9, r = -1, c = -1;
            double best = 0;
            for (int i = 0; i < n && score; i++) if (rows[i].size()) {
                double hi = 0;
                for (auto [j,v] : rows[i]) hi = max(hi,abs(v));
                for (auto [j,v] : rows[i]) if (abs(v) >= .05*hi && v) {
                    int s = (rows[i].size()-1) * (cols[j].size()-1);
                    if (s < score || (s == score && abs(v) > best)) {
                        score = s; best = abs(v); r = i; c = j;
                    }
                }
            }
            require(r >= 0 && best > 1e-14, "singular flow matrix");
            Pivot p{r, c, 1.0/rows[r][c], {}, {}};
            for (auto [j,v] : rows[r]) if (j != c) {
                p.high.emplace_back(j,v);
                cols[j].erase(r);
            }
            for (int i : cols[c]) if (i != r) {
                double q = rows[i][c] * p.inverse;
                p.low.emplace_back(i,q);
                rows[i].erase(c);
                for (auto [j,v] : p.high) {
                    auto [it, fresh] = rows[i].try_emplace(j,0);
                    if (fresh) cols[j].insert(i);
                    if ((it->second -= q*v) == 0) {
                        rows[i].erase(it);
                        cols[j].erase(i);
                    }
                }
            }
            cols[c].clear();
            rows[r].clear();
            piv.push_back(move(p));
        }
    }

    vector<double> solve(vector<double> b) const {
        vector<double> x(b.size());
        for (auto& p : piv) for (auto [i,v] : p.low) b[i] -= v*b[p.r];
        for (int k = int(piv.size())-1; k >= 0; k--) {
            auto& p = piv[k];
            double s = b[p.r];
            for (auto [j,v] : p.high) s -= v*x[j];
            x[p.c] = s*p.inverse;
        }
        return x;
    }

    vector<double> transpose(vector<double> b) const {
        vector<double> w(b.size());
        for (auto& p : piv) {
            w[p.r] = b[p.c]*p.inverse;
            for (auto [j,v] : p.high) b[j] -= v*w[p.r];
        }
        for (int k = int(piv.size())-1; k >= 0; k--) {
            auto& p = piv[k];
            for (auto [i,v] : p.low) w[p.r] -= v*w[i];
        }
        return w;
    }
};

struct Injection { int row, var; double coeff; };
struct Limit {
    int row, over;
    double coeff, rhs;
    Terms flow;
};
struct Period {
    vector<int> flows, overs, buses, cycles, limits;
    vector<double> rhs;
    vector<Injection> inj;
    vector<Limit> lines;
    shared_ptr<Factor> fac;
};

static vector<Row> rows;
static vector<Period> hours;
static vector<int> local_index, line_index;
static vector<double> lb, ub, cost;
static string types, kind;

static int hour_id(const string& s) {
    int h = -1;
    from_chars(s.data()+1,s.data()+s.size(),h);
    require(h>=0 && h<1000,"time index missing");
    return h;
}

static double number(const char* s) {
    double v;
    auto res = from_chars(s,s+strlen(s),v);
    if (res.ec != errc() || *res.ptr) return strtod(s,nullptr);
    return v;
}

// Read the MPS linear coefficients independently of the optimization model.
// Variable indices and all variable metadata come from the Python API.
static void read_file(const char* path, int n, const char** names) {
    ifstream file(path);
    require(bool(file),"no MPS file");
    unordered_map<string,int> row_id;
    string line, last;
    int phase = 0, j = -1;
    while (getline(file,line)) {
        if (line.empty() || line[0]=='*') continue;
        if (line[0]>' ') {
            require(!line.starts_with("RANGES"),"ranged rows");
            if (line.starts_with("ROWS")) phase=1;
            if (line.starts_with("COLUMNS")) phase=2;
            if (line.starts_with("RHS")) phase=3;
            if (line.starts_with("BOUNDS") || line.starts_with("ENDATA")) break;
            continue;
        }
        char* s = line.data();
        auto next = [&]() {
            while (*s && *s<=' ') s++;
            char* start = s;
            while (*s>' ') s++;
            if (*s) *s++=0;
            return start;
        };
        char* first = next();
        if (!*first || !phase) continue;
        char* nm = next();
        if (phase==1) {
            string name(nm);
            if (*first=='N') { row_id[name] = -1; continue; }
            int h=-1, i=rows.size();
            if (*nm=='b' || *nm=='l' || *nm=='v') {
                h=hour_id(name);
                if (h >= (int)hours.size()) hours.resize(h+1);
                auto& p=hours[h];
                (*nm=='b' ? p.buses : *nm=='v' ? p.cycles : p.limits).push_back(i);
            }
            rows.push_back(Row{{},0,*first,*nm,h});
            row_id[name]=i;
            continue;
        }
        if (phase==2) {
            if (!strcmp(nm,"'MARKER'")) continue;
            if (last != first) {
                ++j;
                require(j<n && !strcmp(names[j],first),"column order");
                last=first;
                char k=*first;
                kind.push_back(k);
                if (k=='f' || k=='o') {
                    auto& p=hours.at(hour_id(last));
                    auto& vars=k=='f' ? p.flows : p.overs;
                    local_index[j]=vars.size();
                    vars.push_back(j);
                }
            }
        }
        while (*nm) {
            int i=row_id.at(nm);
            double v=number(next());
            if (i>=0) {
                if (phase==2) rows[i].terms.emplace_back(j,v);
                else rows[i].rhs=v;
            }
            nm=next();
        }
    }
    require(j+1==n,"column count");
    line_index.resize(rows.size());
}

static void setup(Period& p, vector<shared_ptr<Factor>>& factors) {
    int n=p.flows.size();
    require(!p.buses.empty() && n && p.flows.size()+1==p.buses.size()+p.cycles.size(),
            "network size");
    vector<Terms> matrix(n);
    vector<double> incidence(n);
    vector<int> eq=p.buses;
    eq.insert(eq.end(),p.cycles.begin(),p.cycles.end());
    for (int i=0;i<=n;i++) {
        auto& row=rows[eq[i]];
        require(row.sense=='E',"network equation");
        p.rhs.push_back(row.rhs);
        for (auto [j,v] : row.terms) {
            if (kind[j]=='f') {
                int col=local_index[j];
                require(p.flows.at(col)==j,"coupled flow");
                if (i) matrix[i-1].emplace_back(col,v);
                if (row.kind=='b') incidence[col]+=v;
            } else {
                require(kind[j]=='p' || kind[j]=='d',"injection");
                p.inj.push_back({i,j,v});
            }
        }
    }
    require(p.inj.size()<=kind.size(),"injection count");
    for (auto x : incidence) require(x==0,"unbalanced flow column");
    for (auto& f : factors) if (f->matrix==matrix) {p.fac=f; break;}
    if (!p.fac) {
        p.fac=make_shared<Factor>(matrix);
        factors.push_back(p.fac);
    }
    for (int i : p.limits) {
        auto& row=rows[i];
        require(row.sense=='L',"limit sign");
        Limit line{i,-1,0,row.rhs,{}};
        for (auto [j,v] : row.terms) {
            if (kind[j]=='o') {
                require(v<0 && line.over<0 && p.overs.at(local_index[j])==j,"overload");
                line.over=j; line.coeff=v;
            } else {
                require(kind[j]=='f' && p.flows.at(local_index[j])==j,"limit variables");
                line.flow.emplace_back(local_index[j],v);
            }
        }
        require(line.over>=0,"missing overload");
        line_index[i]=p.lines.size();
        p.lines.push_back(move(line));
    }
}

// Public entry points use only flat buffers, owned by Python.
extern "C" int initialize(const char* path, int n, int nrows, const char** names, const char* vt,
                          const double* lo, const double* hi, const double* obj) {
    try {
        local_index.resize(n);
        lb.assign(lo,lo+n); ub.assign(hi,hi+n); cost.assign(obj,obj+n);
        types.assign(vt,n);
        read_file(path,n,names);
        require(rows.size()==size_t(nrows),"row count");
        for (int j=0; j<n; j++) {
            if (kind[j]=='f')
                require(types[j]=='C' && !isfinite(lo[j]) && !isfinite(hi[j]) && !obj[j],
                        "flow domain");
            if (kind[j]=='o' || kind[j]=='d')
                require(types[j]=='C' && lo[j]==0 && obj[j]>=0, "slack domain");
        }
        vector<shared_ptr<Factor>> factors;
        for (auto& p : hours) setup(p,factors);
        return hours.size();
    } catch (const exception& e) {
        cerr<<"network error: "<<e.what()<<endl;
        return 0;
    }
}

// A negative id denotes the aggregate balance for hour -1-id.
// For a line, solve A^T w = line, then substitute the implied flow.
extern "C" int project(int id, int* idx, double* val, double* rhs, int* over) {
    auto& p=hours[id<0 ? -id-1 : rows[id].hour];
    int n=p.flows.size();
    vector<double> w(n+1);
    double scale=1.0;
    if (id<0) {
        fill_n(w.begin(),p.buses.size(),-1);
        *rhs=0;
        *over=-1;
    } else {
        auto& l=p.lines[line_index[id]];
        vector<double> b(n);
        for (auto [j,v] : l.flow) b[j]+=v;
        auto u=p.fac->transpose(move(b));
        copy(u.begin(),u.end(),w.begin()+1);
        *rhs=l.rhs;
        *over=l.over;
        scale=-1/l.coeff;
    }
    long double s=*rhs;
    for (int i=0;i<=n;i++) s-=(long double)w[i]*p.rhs[i];
    *rhs=double(s)*scale;
    int k=0;
    for (auto [i,j,v] : p.inj) {
        double a=-w[i]*v*scale;
        if (a!=0) {idx[k]=j; val[k]=a; k++;}
    }
    return k;
}

// Calculate all original flow variables, scan every security constraint,
// and choose the least overload satisfying all rows sharing its slack.
extern "C" int evaluate(double* x, double threshold, int* ids, double* viol) {
    int k=0;
    for (auto& p : hours) {
        vector<double> b(p.rhs.begin()+1,p.rhs.end());
        for (auto [i,j,v] : p.inj) if (i) b[i-1]-=v*x[j];
        auto f=p.fac->solve(b);
        // One refinement step removes round-off left by the sparse solves.
        for (int i=0;i<(int)b.size();i++) {
            long double res=b[i];
            for (auto [j,a] : p.fac->matrix[i]) res-=(long double)a*f[j];
            b[i]=double(res);
        }
        auto correction=p.fac->solve(move(b));
        for (int j=0;j<(int)f.size();j++) f[j]+=correction[j];
        for (int j : p.flows) x[j]=f[local_index[j]];
        vector<double> new_o(p.overs.size());
        for (auto& l : p.lines) {
            double a=-l.rhs;
            for (auto [j,v] : l.flow) a+=v*f[j];
            a/=-l.coeff;
            if (a-x[l.over]>threshold) {
                ids[k]=l.row;
                viol[k]=a-x[l.over];
                ++k;
            }
            auto& o=new_o[local_index[l.over]];
            o=max(o,a);
        }
        for (int j : p.overs) x[j]=max(lb[j],new_o[local_index[j]]);
    }
    return k;
}

extern "C" double verify(const double* x, double* objective, int* worst) {
    long double s=0;
    double error=0;
    auto record=[&](double v, int id) {
        if (v>error) {error=v; *worst=id;}
    };
    for (int j=0;j<(int)kind.size();j++) {
        if (!isfinite(x[j])) return 1e30;
        record(max(lb[j]-x[j],x[j]-ub[j]),-1-j);
        if (types[j]!='C') record(abs(x[j]-round(x[j])),-1-j);
        s+=(long double)x[j]*cost[j];
    }
    *objective=s;
    for (int i=0;i<(int)rows.size();i++) {
        auto& r=rows[i];
        double a=-r.rhs;
        for (auto [j,v] : r.terms) a+=v*x[j];
        record(r.sense=='L' ? a : r.sense=='G' ? -a : abs(a),i);
    }
    return error;
}
