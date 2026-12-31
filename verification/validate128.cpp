// Audit the archive's free-format linear MPS subset. No optimizer, no rounding of the input vector.
// Build on Linux with g++ -std=gnu++17 -O3 -fno-fast-math -ffp-contract=off validate128.cpp -lquadmath -o validate128
#include <quadmath.h>
#include <algorithm>
#include <cerrno>
#include <cctype>
#include <cfenv>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
#ifdef __FAST_MATH__
#error Fast math is not supported.
#endif
using namespace std;
using Real = __float128;
static_assert(sizeof(Real)==16 && __FLT128_MANT_DIG__==113 && __FLT128_MAX_EXP__==16384);

static void require(bool ok, const char* why) {
    if (!ok) throw runtime_error(why);
}

static bool digit(char c) { return c >= '0' && c <= '9'; }

// The caller checks the delimiter. strtoflt128 alone would accept hex and non-JSON numbers.
static Real number(const char*& p, bool json) {
    const char* start = p;
    if (*p=='-' || (!json && *p=='+')) ++p;
    const char* whole = p;
    while (digit(*p)) ++p;
    if (json) require(p!=whole && (*whole!='0' || p-whole==1), "bad integer part");
    bool has_digit = p!=whole;
    if (*p=='.') {
        const char* frac = ++p;
        while (digit(*p)) ++p;
        if (json) require(p!=frac, "missing fractional part");
        has_digit |= p!=frac;
    }
    require(has_digit, "bad number");
    if (*p=='E' || *p=='e') {
        ++p;
        if (*p=='-' || *p=='+') ++p;
        require(digit(*p), "missing exponent");
        while (digit(*p)) ++p;
    }
    char* end;
    errno = 0;
    Real x = strtoflt128(start, &end);
    require(end==p && errno!=ERANGE && finiteq(x), "invalid or out-of-range number");
    return x;
}

static Real coefficient(const char* p) {
    Real x = number(p, false);
    require(!*p, "unexpected characters after number");
    return x;
}

static string repr(Real x) {
    char buf[96];
    int n = quadmath_snprintf(buf, sizeof(buf), "%.36Qg", x);
    require(finiteq(x) && n>0 && n<int(sizeof(buf)), "cannot format number");
    return buf;
}

struct Row {
    char sense;
    Real rhs = 0;
    bool assigned = false;
    int last_col = -1;
};
struct Var {
    Real lo = 0, hi = HUGE_VALQ;
    bool integer = false;
    string last;
    void bound(const string& kind, int n, const char* text) {
        if (kind=="BV") {
            require(n==3 && (last.empty() || (last=="FX" && (lo==0 || lo==1))), "ambiguous BV");
            integer = true;
            if (last.empty()) hi=1;
        } else if (kind=="FR") {
            require(n==3 && last.empty(), "ambiguous FR");
            lo = -HUGE_VALQ;
        } else {
            require(n==4 && (last.empty() || (last=="LO" && kind=="UP")), "ambiguous bound");
            Real x = coefficient(text);
            if (kind=="LO") lo=x;
            else if (kind=="UP") hi=x;
            else if (kind=="FX") lo=hi=x;
            else throw runtime_error("unsupported bound");
        }
        last = kind;
    }
};
struct Term { int row, col; Real a; };

struct Model {
    vector<Row> rows;
    vector<Var> vars;
    vector<Term> terms;
    unordered_map<string,int> col_index;
    int obj = -1;

    explicit Model(const char* path) {
        ifstream input(path);
        require(bool(input), "cannot open model");
        unordered_map<string,int> row_index;
        string section, prev, line, rhs_set, bound_set;
        bool integral = false;
        int j = -1;
        size_t lineno = 0;
        try {
            while (getline(input,line)) {
                ++lineno;
                require(line.find(char(0))==string::npos, "embedded NUL");
                if (line.empty() || line.front()=='*') continue;
                bool header = !isspace(static_cast<unsigned char>(line.front()));
                const char* w[5] = {};
                int n=0;
                for (auto p=strtok(line.data()," \t\r\n"); p; p=strtok(nullptr," \t\r\n")) {
                    require(n<5, "extra fields");
                    w[n++]=p;
                }
                if (!n) continue;
                if (header) {
                    string h=w[0];
                    require((section.empty() && h=="NAME" && n<=2) ||
                        (n==1 && ((section=="NAME" && h=="ROWS") ||
                        (section=="ROWS" && h=="COLUMNS") ||
                        (section=="COLUMNS" && h=="RHS" && !integral) ||
                        (section=="RHS" && h=="BOUNDS") ||
                        (section=="BOUNDS" && h=="ENDATA"))), "unsupported section or order");
                    section=h;
                } else if (section=="ROWS") {
                    require(n==2 && strlen(w[0])==1 && strchr("NGLE",*w[0]), "bad row");
                    require(row_index.emplace(w[1],rows.size()).second, "duplicate row");
                    if (*w[0]=='N') {
                        require(obj<0, "multiple objective rows");
                        obj=int(rows.size());
                    }
                    rows.push_back({*w[0]});
                } else if (section=="COLUMNS" || section=="RHS") {
                    require(n==3 || n==5, "bad coefficient record");
                    if (!strcmp(w[1],"'MARKER'")) {
                        require(section=="COLUMNS" && n==3 &&
                            !strcmp(w[2],integral ? "'INTEND'" : "'INTORG'"), "bad integer marker");
                        integral=!integral;
                        prev.clear();
                        continue;
                    }
                    if (section=="COLUMNS" && prev!=w[0]) {
                        prev=w[0];
                        j=int(vars.size());
                        require(col_index.emplace(prev,j).second, "repeated column block");
                        vars.emplace_back();
                        vars.back().integer=integral;
                    }
                    for (int k=1;k<n;k+=2) {
                        int i=row_index.at(w[k]);
                        Real a=coefficient(w[k+1]);
                        if (section=="RHS") {
                            if (rhs_set.empty()) rhs_set=w[0];
                            require(rhs_set==w[0] && !rows[i].assigned, "ambiguous RHS");
                            rows[i].rhs=a;
                            rows[i].assigned=true;
                        } else {
                            require(rows[i].last_col!=j, "duplicate coefficient");
                            rows[i].last_col=j;
                            terms.push_back({i,j,a});
                        }
                    }
                } else if (section=="BOUNDS") {
                    require(n==3 || n==4, "bad bounds record");
                    if (bound_set.empty()) bound_set=w[1];
                    require(bound_set==w[1], "multiple bound sets");
                    vars.at(col_index.at(w[2])).bound(w[0],n,w[3]);
                } else throw runtime_error("unexpected data record");
            }
            require(input.eof() && section=="ENDATA" && obj>=0 && !vars.empty(), "incomplete MPS");
            for (const auto& v:vars) {
                require(v.lo<=v.hi, "contradictory bounds");
                require(!v.integer || (v.lo>=0 && v.hi<=1), "expected explicitly bounded binary variables");
            }
        } catch (const exception& e) {
            throw runtime_error("MPS line "+to_string(lineno)+": "+e.what());
        }
    }

    vector<Real> solution(const string& path) const {
        ifstream in(path,ios::binary|ios::ate);
        auto size=in.tellg();
        require(in && size>0 && size<=32*1024*1024, "cannot read solution or unsupported size");
        string text(size_t(size),0);
        in.seekg(0);
        require(in.read(text.data(),size) && text.find(char(0))==string::npos, "invalid solution text");
        const char* p=text.c_str();
        auto ws=[&](){while (*p==' ' || *p=='\t' || *p=='\r' || *p=='\n') ++p;};
        auto eat=[&](char c){ws(); require(*p==c, "unexpected JSON delimiter"); ++p;};
        const Real max_value=coefficient("1e15");
        vector<Real> x(vars.size());
        vector<bool> seen(vars.size());
        eat('{'); ws();
        if (*p!='}') {
            for (;;) {
                eat('"');
                auto start=p;
                while (*p && *p!='"') {
                    require(static_cast<unsigned char>(*p)>=32 && static_cast<unsigned char>(*p)<=126 && *p!='\\', "expected unescaped ASCII name");
                    ++p;
                }
                require(*p=='"', "unterminated variable name");
                int id=col_index.at(string(start,p));
                require(!seen[id], "duplicate variable");
                seen[id]=true;
                ++p;
                eat(':'); ws();
                x[id]=number(p,true);
                require(fabsq(x[id])<=max_value, "variable outside submission range");
                ws();
                if (*p=='}') break;
                eat(',');
            }
        }
        eat('}'); ws();
        require(!*p, "trailing JSON data");
        return x;
    }

    void check(const vector<Real>& x) const {
        feclearexcept(FE_ALL_EXCEPT);
        vector<Real> act(rows.size());
        for (const auto& t:terms) act[t.row]+=t.a*x[t.col];
        Real violation=0;
        for (size_t i=0;i<vars.size();++i) {
            const auto& v=vars[i];
            violation=max({violation,v.lo-x[i],x[i]-v.hi});
            if (v.integer) violation=max(violation,fabsq(x[i]-roundq(x[i])));
        }
        for (size_t i=0;i<rows.size();++i) {
            Real d=act[i]-rows[i].rhs;
            require(finiteq(d), "non-finite residual");
            if (rows[i].sense=='E'||rows[i].sense=='L') violation=max(violation,d);
            if (rows[i].sense=='E'||rows[i].sense=='G') violation=max(violation,-d);
        }
        require(!fetestexcept(FE_INVALID|FE_OVERFLOW|FE_UNDERFLOW), "floating-point range error");
        cout<<repr(violation)<<" "<<repr(act[obj]-rows[obj].rhs)<<" "
            <<(violation<=coefficient("1e-6"))<<'\n';
    }
};

int main(int argc,char** argv) try {
    require(argc==2, "usage: validate128 model.mps < solution_paths.txt");
    Model m(argv[1]);
    cout<<m.rows.size()-1<<" "<<m.vars.size()<<" "
        <<count_if(m.vars.begin(),m.vars.end(),[](const auto& v){return v.integer;})<<'\n';
    string file;
    while (getline(cin,file)) m.check(m.solution(file));
    require(cin.eof(), "failed reading solution list");
} catch (const exception& e) {
    cerr<<"Verification error: "<<e.what()<<'\n';
    return 1;
}
