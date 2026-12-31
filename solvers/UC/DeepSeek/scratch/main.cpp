#include <bits/stdc++.h>
using namespace std;

static constexpr double INF = numeric_limits<double>::infinity();
static constexpr double BIG = 1e30;
static double g_shed_cost = 1000.0;

struct Model {
    string name;
    vector<string> rn;
    vector<char> rt; // N,E,L,G
    vector<double> rhs, rng;
    unordered_map<string,int> ridx;

    vector<string> vn;
    vector<double> obj, lb, ub;
    vector<uint8_t> isint, inIntBlock;
    unordered_map<string,int> vidx;

    // CSC
    vector<int> cstart;
    vector<int> crow;
    vector<double> cval;

    // CSR
    vector<int> rstart;
    vector<int> rcol;
    vector<double> rval;

    int objrow = -1;

    int varId(const string& s) const {
        auto it = vidx.find(s); return it==vidx.end() ? -1 : it->second;
    }
    int rowId(const string& s) const {
        auto it = ridx.find(s); return it==ridx.end() ? -1 : it->second;
    }
};

static inline bool isNumeric(const char* s, size_t n) {
    if (n==0) return false;
    char* e; string tmp(s,n); strtod(tmp.c_str(), &e); return e==tmp.c_str()+tmp.size();
}
static vector<string> tokenize(const string& line) {
    vector<string> t; size_t i=0,n=line.size();
    while(i<n){ while(i<n && isspace((unsigned char)line[i])) i++; if(i>=n) break; size_t j=i; while(j<n && !isspace((unsigned char)line[j])) j++; t.emplace_back(line.data()+i, j-i); i=j; }
    return t;
}

static Model parseMPS(const string& path) {
    Model m;
    ifstream in(path);
    if(!in){ cerr << "cannot open " << path << "\n"; exit(2); }
    string line; int sec=0;
    bool intBlock=false;
    int rhsset=-1, rngset=-1, bndset=-1;
    int curRhs=-1, curRng=-1, curBnd=-1;
    string lastVar;
    m.cstart.reserve(500000);
    m.crow.reserve(3500000);
    m.cval.reserve(3500000);
    m.obj.reserve(500000);
    m.lb.reserve(500000);
    m.ub.reserve(500000);
    m.vn.reserve(500000);
    m.vidx.reserve(600000);
    m.rn.reserve(900000);
    m.ridx.reserve(1000000);
    m.rt.reserve(900000);
    m.rhs.reserve(900000);
    m.rng.reserve(900000);
    while(getline(in,line)) {
        if(line.empty()) continue;
        if(line[0]=='*') continue;
        auto t = tokenize(line);
        if(t.empty()) continue;
        const string& a=t[0];
        if(a=="NAME"){ if(t.size()>1) m.name=t[1]; continue; }
        if(a=="ROWS"){ sec=1; continue; }
        if(a=="COLUMNS"){ sec=2; continue; }
        if(a=="RHS"){ sec=3; continue; }
        if(a=="RANGES"){ sec=4; continue; }
        if(a=="BOUNDS"){ sec=5; continue; }
        if(a=="ENDATA"){ break; }
        if(sec==1) {
            if(t.size()<2) continue;
            int r=(int)m.rn.size();
            m.rn.push_back(t[1]); m.rt.push_back(t[0][0]);
            m.rhs.push_back(0.0); m.rng.push_back(0.0);
            m.ridx.emplace(t[1], r);
            if(t[0][0]=='N' && m.objrow<0) m.objrow=r;
        } else if(sec==2) {
            if(t.size()>=2 && t[1]=="'MARKER'") {
                if(t.size()>=3) {
                    if(t[2].find("INTORG")!=string::npos) intBlock=true;
                    else if(t[2].find("INTEND")!=string::npos) intBlock=false;
                }
                continue;
            }
            string v; size_t p=0;
            bool tok1num = (t.size()>=2 && isNumeric(t[1].data(),t[1].size()));
            if(t.size()>=3 && !tok1num && isNumeric(t[2].data(),t[2].size())) { v=t[0]; p=1; }
            else if(tok1num) { v=lastVar; p=0; }
            else { v=t[0]; p=1; }
            if(v.empty()) continue;
            lastVar=v;
            int c; auto it=m.vidx.find(v);
            if(it==m.vidx.end()) {
                c=(int)m.vn.size();
                m.vidx.emplace(v,c); m.vn.push_back(v);
                m.obj.push_back(0.0); m.lb.push_back(0.0); m.ub.push_back(INF);
                m.isint.push_back(0); m.inIntBlock.push_back(0); m.cstart.push_back((int)m.crow.size());
            } else c=it->second;
            if(intBlock) m.inIntBlock[c]=1;
            while(p+1<t.size()) {
                const string& rname=t[p];
                double val=strtod(t[p+1].c_str(),nullptr);
                p+=2;
                if(rname=="OBJ" || (m.ridx.count(rname) && m.rt[m.ridx[rname]]=='N')) {
                    m.obj[c]+=val;
                } else {
                    auto rit=m.ridx.find(rname);
                    if(rit!=m.ridx.end()) { m.crow.push_back(rit->second); m.cval.push_back(val); }
                }
            }
        } else if(sec==3 || sec==4) {
            size_t p;
            bool tok1num = (t.size()>=2 && isNumeric(t[1].data(),t[1].size()));
            if(tok1num) p=0; else p=1;
            if(t.size()<=p) continue;
            if(sec==3) { if(curRhs<0) curRhs=(int)m.ridx.size()+1; }
            while(p+1<t.size()) {
                auto rit=m.ridx.find(t[p]);
                double val=strtod(t[p+1].c_str(),nullptr);
                p+=2;
                if(rit!=m.ridx.end()) {
                    if(sec==3) m.rhs[rit->second]=val;
                    else m.rng[rit->second]=val;
                }
            }
        } else if(sec==5) {
            if(t.size()<3) continue;
            const string& typ=t[0];
            string v; double val=0;
            if(typ=="BV" || typ=="FR" || typ=="MI" || typ=="PL") {
                if(t.size()>=3) v=t[2];
            } else if(t.size()>=4) { v=t[2]; val=strtod(t[3].c_str(),nullptr); }
            else if(t.size()>=3) { v=t[2]; }
            if(v.empty()) continue;
            auto it=m.vidx.find(v);
            if(it==m.vidx.end()) {
                int c=(int)m.vn.size(); m.vidx.emplace(v,c); m.vn.push_back(v);
                m.obj.push_back(0.0); m.lb.push_back(0.0); m.ub.push_back(INF);
                m.isint.push_back(0); m.inIntBlock.push_back(0); m.cstart.push_back((int)m.crow.size());
                it=m.vidx.find(v);
            }
            int c=it->second;
            if(typ=="BV") { m.lb[c]=0; m.ub[c]=1; m.isint[c]=1; }
            else if(typ=="FR") { m.lb[c]=-INF; m.ub[c]=INF; }
            else if(typ=="MI") { m.lb[c]=-INF; }
            else if(typ=="PL") { m.ub[c]=INF; }
            else if(typ=="UP") { m.ub[c]=val; }
            else if(typ=="LO") { m.lb[c]=val; }
            else if(typ=="FX") { m.lb[c]=m.ub[c]=val; }
            else if(typ=="LI") { m.isint[c]=1; m.lb[c]=0; m.ub[c]=val; }
            else if(typ=="UI") { m.isint[c]=1; m.ub[c]=val; }
        }
    }
    m.cstart.push_back((int)m.crow.size());
    // mark int block
    for(size_t i=0;i<m.vn.size();++i) if(m.inIntBlock[i]) m.isint[i]=1;

    // Build CSR
    int nr=(int)m.rn.size(), nc=(int)m.vn.size();
    vector<int> deg(nr,0);
    for(int r: m.crow) deg[r]++;
    m.rstart.assign(nr+1,0);
    for(int r=0;r<nr;++r) m.rstart[r+1]=m.rstart[r]+deg[r];
    m.rcol.resize(m.crow.size()); m.rval.resize(m.cval.size());
    vector<int> pos=m.rstart;
    for(int c=0;c<nc;++c) {
        for(int k=m.cstart[c]; k<m.cstart[c+1]; ++k) {
            int r=m.crow[k]; int q=pos[r]++;
            m.rcol[q]=c; m.rval[q]=m.cval[k];
        }
    }
    return m;
}

struct SparseFactor {
    int n=0;
    vector<int> perm, iperm;
    vector<vector<pair<int,double>>> Lrow, Lcol;
    vector<double> diag;
};

static SparseFactor factorReducedLaplacian(int n,int B,int L,const vector<int>& bu,const vector<int>& bv,const vector<double>& bx){
    vector<unordered_map<int,double>> A(n);
    for(int i=0;i<n;++i) A[i][i]=0.0;
    for(int l=0;l<L;++l){
        int u=bu[l], v=bv[l]; double x=bx[l]; if(!(x>1e-15)) x=1.0; double w=1.0/x;
        if(u>=0 && u<n){ A[u][u]+=w; if(v>=0 && v<n){ A[u][v]-=w; A[v][u]-=w; } }
        if(v>=0 && v<n) A[v][v]+=w;
    }
    vector<unordered_set<int>> adj(n);
    for(int i=0;i<n;++i) for(auto &kv:A[i]) if(kv.first!=i && fabs(kv.second)>1e-18){ adj[i].insert(kv.first); }
    vector<int> deg(n); priority_queue<pair<int,int>,vector<pair<int,int>>,greater<pair<int,int>>> pq;
    for(int i=0;i<n;++i){ deg[i]=adj[i].size(); pq.push({deg[i],i}); }
    vector<uint8_t> elim(n,0); vector<int> order; order.reserve(n);
    while(!pq.empty()){
        auto [d,u]=pq.top(); pq.pop();
        if(elim[u] || d!=deg[u]) continue;
        elim[u]=1; order.push_back(u);
        vector<int> nb(adj[u].begin(),adj[u].end());
        for(int i=0;i<(int)nb.size();++i){
            int a=nb[i]; if(elim[a]) continue;
            for(int j=i+1;j<(int)nb.size();++j){
                int b=nb[j]; if(elim[b]) continue;
                if(adj[a].insert(b).second){
                    adj[b].insert(a); deg[a]++; deg[b]++; pq.push({deg[a],a}); pq.push({deg[b],b});
                }
            }
        }
        for(int v:nb){ adj[v].erase(u); deg[v]--; pq.push({deg[v],v}); }
        adj[u].clear(); deg[u]=0;
    }
    SparseFactor sf; sf.n=n; sf.perm=order; sf.iperm.assign(n,-1);
    for(int i=0;i<n;++i) sf.iperm[order[i]]=i;
    vector<unordered_map<int,double>> mat(n);
    for(int i=0;i<n;++i){
        int pi=sf.iperm[i];
        for(auto &kv:A[i]) mat[pi][sf.iperm[kv.first]]=kv.second;
    }
    sf.Lrow.assign(n,{}); sf.Lcol.assign(n,{}); sf.diag.assign(n,0.0);
    for(int k=0;k<n;++k){
        double dk=mat[k][k];
        if(!(dk>1e-10)){ cerr<<"sparse LDL pivot too small at "<<k<<" d="<<dk<<"\n"; exit(9); }
        sf.diag[k]=dk;
        vector<pair<int,double>> nb;
        nb.reserve(mat[k].size());
        for(auto &kv:mat[k]) if(kv.first>k && fabs(kv.second)>1e-18) nb.push_back(kv);
        for(auto [i,a]:nb){ double lik=a/dk; sf.Lrow[i].push_back({k,lik}); sf.Lcol[k].push_back({i,lik}); }
        for(size_t ii=0;ii<nb.size();++ii){
            int i=nb[ii].first; double ai=nb[ii].second;
            mat[i][i]-=ai*ai/dk;
            for(size_t jj=ii+1;jj<nb.size();++jj){
                int j=nb[jj].first; double aj=nb[jj].second;
                double nv=mat[i][j]-ai*aj/dk;
                mat[i][j]=nv; mat[j][i]=nv;
            }
        }
        for(auto [i,a]:nb) mat[i].erase(k);
        mat[k].clear();
    }
    return sf;
}

static void sparseSolve(const SparseFactor& sf,int B,const vector<double>& q,vector<double>& th){
    int n=sf.n;
    vector<double> y(n),z(n),x(n);
    for(int i=0;i<n;++i){
        double s=(sf.perm[i]<B?q[sf.perm[i]]:0.0);
        for(auto [k,v]:sf.Lrow[i]) s-=v*y[k];
        y[i]=s;
    }
    for(int i=0;i<n;++i) z[i]=y[i]/sf.diag[i];
    for(int k=n-1;k>=0;--k){
        double s=z[k];
        for(auto [j,v]:sf.Lcol[k]) s-=v*x[j];
        x[k]=s;
    }
    th.assign(B,0.0);
    for(int i=0;i<n;++i) th[sf.perm[i]]=x[i];
}

// ---------------- Structured instance ----------------
struct Seg { int vid; double cap, cost; };
struct KVar { int vid; double cost; };
struct KCons { double kcoef; vector<pair<int,double>> zterms; double rhs; };
struct Unit {
    int g=-1;
    int bus=-1;
    int initOn=0;
    int minup=1, mindown=1;
    double pbase=0, pmax=0, delta=0;
    double pstop=-1e100; // max output in hour before a stop (R41); < pbase means stopping is impossible
    double ru=0, rd=0;
    double ru0=BIG; // t=0 ramp-up (p+r) limit if present
    double initPminOn=-1e100, initPmaxOn=1e100;
    bool initMustOn=false;
    double pQ=1.0;
    int nx=0, nk=0;
    vector<double> un; // per t
    vector<double> ycost; // direct startup objective on y per t
    vector<double> pmin, pmx;
    vector<vector<Seg>> segs; // [t]
    vector<vector<KVar>> kvars; // [t]
    vector<vector<vector<KCons>>> kcons; // [t][k index]
    vector<double> kEqY, kEqRhs;
    vector<vector<double>> kEqCoef;
    vector<int> yvid, zvid, uvid, pvid, rvid;
    // k cost lookup [t][d], d=1..KCAP; index KCAP means long/initial
    vector<vector<double>> kcost;
    vector<vector<char>> kcostinf;
};

struct LTerm { int branch; double coef; };
struct LRow { double rhs; int obranch; double ocoef; int f1=-1, f2=-1; double c1=0, c2=0; };

struct Instance {
    Model* M=nullptr;
    int T=0,G=0,B=0,L=0;
    vector<Unit> units;
    vector<vector<double>> load; // [t][b]
    vector<vector<double>> baseInj; // [t][b], Bf = baseInj + pQ*p + dQ*d
    vector<vector<double>> dload; // d bound upper
    vector<vector<double>> dQ; // coefficient of d in Bf = base + pQ*p + dQ*d
    vector<int> rrow; // reserve row for hour t
    vector<double> rreq;
    // network
    vector<int> bu, bv; // branch endpoints, bu has +1 incidence
    vector<double> bx;
    vector<vector<LRow>> lrows; // [t]
    vector<vector<int>> olist; // o vars per t? we create oid[t][l]
    vector<vector<int>> fvid, ovid, dvid;
    // PTDF for generator buses: pg[l*NG + j]
    vector<int> genBusList;
    vector<int> genBusIndex; // map bus->index in genBusList
    vector<double> ptdf; // L x NG
    // dense Cholesky factor of reduced Laplacian
    int nref=0;
    SparseFactor sf;
    vector<double> Lfac; // nref x nref lower
    vector<vector<double>> fLoad; // [t][l] flows from load only
    vector<double> reserveCapacityAtBus; // unused
    // l row evaluation constant: f_base = fLoad + p contributions
    // cached columns for demand buses
    unordered_map<int, vector<double>> ptdfCache;
    unordered_map<int, vector<double>> branchRowCache;
    vector<double> ptdfCacheList;

    double computePMin(int g,int t,const vector<vector<uint8_t>>& u, const vector<vector<uint8_t>>& y, const vector<vector<uint8_t>>& z) const {
        const Unit& U=units[g];
        if(!u[g][t]) return 0.0;
        return U.pbase;
    }
    double computePMax(int g,int t,const vector<vector<uint8_t>>& u, const vector<vector<uint8_t>>& y, const vector<vector<uint8_t>>& z) const {
        const Unit& U=units[g];
        if(!u[g][t]) return 0.0;
        double cap=U.pmax;
        if(y[g][t]) cap=min(cap, U.pbase);
        if(t+1<T && z[g][t+1]) cap=min(cap, min(U.pmax,U.pstop));
        return cap;
    }
};

static bool parseNameUVar(const string& s, char fam, int& g, int& t) {
    if(s.size()<5 || s[0]!=fam || s[1]!='[') return false;
    int a=0,b=0; size_t i=2;
    while(i<s.size() && isdigit((unsigned char)s[i])) { a=a*10+(s[i]-'0'); i++; }
    if(i>=s.size() || s[i]!=',') return false; i++;
    while(i<s.size() && isdigit((unsigned char)s[i])) { b=b*10+(s[i]-'0'); i++; }
    if(i>=s.size() || s[i]!=']') return false;
    g=a; t=b; return true;
}
static bool parseXK(const string& s, char fam, int& g, int& t, int& k) {
    if(s.size()<5 || s[0]!=fam) return false;
    size_t i=1; if(!isdigit((unsigned char)s[i])) return false;
    int a=0; while(i<s.size() && isdigit((unsigned char)s[i])) { a=a*10+(s[i]-'0'); i++; }
    if(i>=s.size() || s[i]!='_') return false; i++;
    int b=0; if(i>=s.size() || !isdigit((unsigned char)s[i])) return false;
    while(i<s.size() && isdigit((unsigned char)s[i])) { b=b*10+(s[i]-'0'); i++; }
    if(i>=s.size() || s[i]!='_') return false; i++;
    int c=0; if(i>=s.size() || !isdigit((unsigned char)s[i])) return false;
    while(i<s.size() && isdigit((unsigned char)s[i])) { c=c*10+(s[i]-'0'); i++; }
    if(i!=s.size()) return false;
    g=a; t=b; k=c; return true;
}
static bool parseTLB(const string& s, char fam, int& t, int& idx) {
    if(s.size()<4 || s[0]!=fam) return false;
    size_t i=1; if(!isdigit((unsigned char)s[i])) return false;
    int a=0; while(i<s.size() && isdigit((unsigned char)s[i])) { a=a*10+(s[i]-'0'); i++; }
    if(i>=s.size() || s[i]!='[') return false; i++;
    int b=0; if(i>=s.size() || !isdigit((unsigned char)s[i])) return false;
    while(i<s.size() && isdigit((unsigned char)s[i])) { b=b*10+(s[i]-'0'); i++; }
    if(i>=s.size() || s[i]!=']') return false; i++;
    if(i!=s.size()) return false;
    t=a; idx=b; return true;
}


// variable family metadata
struct VarMeta { uint8_t type=0; int a=-1,b=-1,c=-1; }; // types: 1u 2p 3r 4y 5z 6x 7k 8f 9o 10d
static VarMeta classify(const string& s) {
    VarMeta vm;
    int a,b,c;
    if(parseNameUVar(s,'u',a,b)){ vm.type=1; vm.a=a; vm.b=b; return vm; }
    if(parseNameUVar(s,'p',a,b)){ vm.type=2; vm.a=a; vm.b=b; return vm; }
    if(parseNameUVar(s,'r',a,b)){ vm.type=3; vm.a=a; vm.b=b; return vm; }
    if(parseNameUVar(s,'y',a,b)){ vm.type=4; vm.a=a; vm.b=b; return vm; }
    if(parseNameUVar(s,'z',a,b)){ vm.type=5; vm.a=a; vm.b=b; return vm; }
    if(parseXK(s,'x',a,b,c)){ vm.type=6; vm.a=a; vm.b=b; vm.c=c; return vm; }
    if(parseXK(s,'k',a,b,c)){ vm.type=7; vm.a=a; vm.b=b; vm.c=c; return vm; }
    if(parseTLB(s,'f',a,b)){ vm.type=8; vm.a=a; vm.b=b; return vm; }
    if(parseTLB(s,'o',a,b)){ vm.type=9; vm.a=a; vm.b=b; return vm; }
    if(parseTLB(s,'d',a,b)){ vm.type=10; vm.a=a; vm.b=b; return vm; }
    return vm;
}

static Instance extractInstance(Model& m) {
    Instance I; I.M=&m;
    int nc=(int)m.vn.size();
    vector<VarMeta> meta(nc);
    int T=0,G=0,B=0,L=0;
    vector<vector<pair<int,int>>> xvars; // temporary not sized yet
    for(int c=0;c<nc;++c){
        meta[c]=classify(m.vn[c]);
        auto &v=meta[c];
        if(v.type==1) G=max(G,v.a+1), T=max(T,v.b+1);
        else if(v.type==2 || v.type==3 || v.type==4 || v.type==5) T=max(T,v.b+1);
        else if(v.type==6 || v.type==7) T=max(T,v.b+1);
        else if(v.type==8 || v.type==9) T=max(T,v.a+1), L=max(L,v.b+1);
        else if(v.type==10) T=max(T,v.a+1), B=max(B,v.b+1);
    }
    I.T=T; I.G=G; I.B=B; I.L=L;
    I.units.resize(G);
    I.fvid.assign(T, vector<int>(L,-1));
    I.ovid.assign(T, vector<int>(L,-1));
    I.dvid.assign(T, vector<int>(B,-1));
    vector<int> uvid(G*T,-1), pvid(G*T,-1), rvid(G*T,-1), yvid(G*T,-1), zvid(G*T,-1);
    vector<vector<vector<pair<int,int>>>> xraw(G, vector<vector<pair<int,int>>>(T));
    vector<vector<vector<pair<int,int>>>> kraw(G, vector<vector<pair<int,int>>>(T));
    for(int c=0;c<nc;++c){
        auto &v=meta[c];
        if(v.type==1) uvid[v.a*T+v.b]=c;
        else if(v.type==2) pvid[v.a*T+v.b]=c;
        else if(v.type==3) rvid[v.a*T+v.b]=c;
        else if(v.type==4) yvid[v.a*T+v.b]=c;
        else if(v.type==5) zvid[v.a*T+v.b]=c;
        else if(v.type==6) xraw[v.a][v.b].push_back({v.c,c});
        else if(v.type==7) kraw[v.a][v.b].push_back({v.c,c});
        else if(v.type==8) I.fvid[v.a][v.b]=c;
        else if(v.type==9) I.ovid[v.a][v.b]=c;
        else if(v.type==10) I.dvid[v.a][v.b]=c;
    }
    I.load.assign(T, vector<double>(B,0));
    I.dload.assign(T, vector<double>(B,0));
    I.dQ.assign(T, vector<double>(B,1));
    I.rrow.assign(T,-1); I.rreq.assign(T,0);
    I.bu.assign(L,-1); I.bv.assign(L,-1); I.bx.assign(L,0);
    I.lrows.assign(T,{});
    vector<double> pToQ(G,1.0), dToQ(T*B,1.0);
    vector<vector<double>> baseInj(T, vector<double>(B,0));
    // Map p var to unit for b row parsing
    unordered_map<int,int> pvarUnit; pvarUnit.reserve(G*T*2);
    for(int g=0;g<G;++g) for(int t=0;t<T;++t) if(pvid[g*T+t]>=0) pvarUnit[pvid[g*T+t]]=g;

    // Initialize unit arrays
    for(int g=0;g<G;++g){
        Unit &U=I.units[g]; U.g=g;
        U.uvid.assign(T,-1); U.pvid.assign(T,-1); U.rvid.assign(T,-1); U.yvid.assign(T,-1); U.zvid.assign(T,-1);
        U.un.assign(T,0); U.ycost.assign(T,0); U.pmin.assign(T,0); U.pmx.assign(T,0);
        U.segs.assign(T,{});
        U.kvars.assign(T,{});
        for(int t=0;t<T;++t){
            U.uvid[t]=uvid[g*T+t]; U.pvid[t]=pvid[g*T+t]; U.rvid[t]=rvid[g*T+t]; U.yvid[t]=yvid[g*T+t]; U.zvid[t]=zvid[g*T+t];
            U.un[t]=U.uvid[t]>=0 ? m.obj[U.uvid[t]] : 0;
            U.ycost[t]=U.yvid[t]>=0 ? m.obj[U.yvid[t]] : 0;
            auto &xv=xraw[g][t]; sort(xv.begin(),xv.end());
            for(auto [seg,c]:xv){
                double cap=m.ub[c]; if(!isfinite(cap)) cap=BIG;
                if(m.lb[c]>0) cap-=m.lb[c];
                U.segs[t].push_back({c,cap,m.obj[c]});
            }
            U.nx=max(U.nx,(int)U.segs[t].size());
            auto &kv=kraw[g][t]; sort(kv.begin(),kv.end());
            for(auto [tier,c]:kv){
                double cap=m.ub[c]; if(!isfinite(cap)) cap=1.0;
                U.kvars[t].push_back({c,m.obj[c]});
            }
            U.nk=max(U.nk,(int)U.kvars[t].size());
        }
    }

    // Parse b rows for loads, bus assignments, branch endpoints, injection coefficients
    int refBus = B-1;
    for(int t=0;t<T;++t){
        for(int b=0;b<B;++b){
            string rn="b"+to_string(t)+"["+to_string(b)+"]";
            int r=m.rowId(rn);
            if(r<0){ cerr<<"missing row "<<rn<<"\n"; exit(3); }
            baseInj[t][b]=m.rhs[r];
            for(int k=m.rstart[r];k<m.rstart[r+1];++k){
                int c=m.rcol[k]; double a=m.rval[k]; auto &vm=meta[c];
                if(vm.type==2){ // p
                    int g=pvarUnit[c];
                    if(t==0){ I.units[g].bus=b; pToQ[g]=-a; }
                } else if(vm.type==10){ // d
                    dToQ[t*B+b]=-a;
                } else if(vm.type==8){ // f
                    if(t==0){
                        int l=vm.b;
                        if(a>0){ I.bu[l]=b; } else { I.bv[l]=b; }
                    }
                } else {
                    cerr<<"unexpected term in bus row "<<rn<<" var="<<m.vn[c]<<" coef="<<a<<"\n";
                }
            }
        }
    }
    for(int g=0;g<G;++g){
        if(I.units[g].bus<0){
            // find p coeff across b rows maybe no p in b? generators with zero output still absent? locate
            for(int t=0;t<T && I.units[g].bus<0;++t){
                int c=I.units[g].pvid[t]; if(c<0) continue;
                for(int k=m.rstart[0];k<m.rstart[0];++k) {}
            }
        }
    }
    // Loads: aggregate q equation. q_b = baseInj + sum pToQ*p + dToQ*d = 0
    // For standard rows baseInj=-load, pToQ=dToQ=1.
    I.baseInj.assign(T, vector<double>(B,0.0));
    for(int t=0;t<T;++t) for(int b=0;b<B;++b) {
        I.baseInj[t][b]=baseInj[t][b];
        I.load[t][b]=-baseInj[t][b];
        I.dload[t][b]=max(0.0, m.ub[I.dvid[t][b]]);
        I.dQ[t][b]=dToQ[t*B+b];
    }
    for(int g=0;g<G;++g) I.units[g].pQ=pToQ[g];
    for(int g=0;g<G;++g) {
        if(fabs(I.units[g].pQ-1.0)>1e-8) cerr << "WARN pQ " << g << " " << I.units[g].pQ << "\n";
    }
    for(int t=0;t<T;++t) for(int b=0;b<B;++b)
        if(fabs(I.dQ[t][b]-1.0)>1e-8) cerr << "WARN dQ " << t << " " << b << " " << I.dQ[t][b] << "\n";
    {
        bool have=false; double val=1000.0;
        for(int t=0;t<T;++t) for(int b=0;b<B;++b){
            int dv=I.dvid[t][b];
            if(dv<0) continue;
            double o=m.obj[dv];
            if(!have){ val=o; have=true; }
            else if(fabs(o-val)>1e-8) cerr<<"WARN varying d objective t="<<t<<" b="<<b<<" "<<o<<" vs "<<val<<"\n";
        }
        if(have) g_shed_cost=val;
        cerr<<"[costs] shedPenalty="<<g_shed_cost<<"\n";
    }

    // Branch reactances from v rows at t=0
    for(int cidx=0;cidx<100000;++cidx){
        string rn="v0["+to_string(cidx)+"]";
        int r=m.rowId(rn); if(r<0) break;
        for(int k=m.rstart[r];k<m.rstart[r+1];++k){
            int c=m.rcol[k]; double a=m.rval[k]; auto &vm=meta[c];
            if(vm.type==8){
                int l=vm.b; double ax=fabs(a);
                if(I.bx[l]==0) I.bx[l]=ax;
                else if(fabs(I.bx[l]-ax)>1e-7*max(1.0,ax)) {
                    // tolerate row scaling? report
                    cerr<<"inconsistent reactance branch "<<l<<" "<<I.bx[l]<<" "<<ax<<"\n";
                }
            } else {
                cerr<<"unexpected term in v row "<<rn<<" var="<<m.vn[c]<<"\n";
            }
        }
    }
    int missingX=0;
    for(int l=0;l<L;++l){
        if(I.bx[l]==0){ I.bx[l]=1.0; missingX++; }
        if(I.bu[l]<0 || I.bv[l]<0){ cerr<<"bad branch endpoints "<<l<<"\n"; exit(4); }
    }

    // Reserve G rows
    for(int r=0;r<(int)m.rn.size();++r){
        if(m.rt[r]!='G') continue;
        int t=-1; int cnt=0;
        for(int k=m.rstart[r];k<m.rstart[r+1];++k){
            int c=m.rcol[k]; auto &vm=meta[c];
            if(vm.type==3){ if(t<0)t=vm.b; if(vm.b!=t) t=-2; cnt++; }
        }
        if(t>=0 && cnt>0){ I.rrow[t]=r; I.rreq[t]=m.rhs[r]; }
    }

    // l rows
    for(int t=0;t<T;++t){
        int maxl=0; vector<pair<int,int>> idxs;
        // Scan rows starting l{t}[ via loop until missing (rows grouped)
        for(int cidx=0;;++cidx){
            string rn="l"+to_string(t)+"["+to_string(cidx)+"]";
            int r=m.rowId(rn); if(r<0) break; idxs.push_back({cidx,r});
        }
        I.lrows[t].reserve(idxs.size());
        for(auto [idx,r]:idxs){
            LRow lr; lr.rhs=m.rhs[r]; lr.obranch=-1; lr.ocoef=0;
            int nf=0;
            for(int k=m.rstart[r];k<m.rstart[r+1];++k){
                int c=m.rcol[k]; double a=m.rval[k]; auto &vm=meta[c];
                if(vm.type==9){ lr.obranch=vm.b; lr.ocoef=a; }
                else if(vm.type==8){
                    if(nf==0){ lr.f1=vm.b; lr.c1=a; }
                    else { lr.f2=vm.b; lr.c2=a; }
                    nf++;
                } else {
                    cerr<<"unexpected l row term "<<m.vn[c]<<"\n";
                }
            }
            I.lrows[t].push_back(lr);
        }
    }

    // Unit params
    for(int g=0;g<G;++g){
        Unit &U=I.units[g];
        // initial logic row
        int u0=U.uvid[0], y0=U.yvid[0], z0=U.zvid[0];
        int u1=(T>1?U.uvid[1]:-1);
        U.initOn=0;
        if(u0>=0){
            for(int kk=m.cstart[u0]; kk<m.cstart[u0+1]; ++kk){
                int r=m.crow[kk]; if(m.rt[r]!='E') continue;
                bool hy=false,hz=false,hu1=false; double au=0;
                for(int z=m.rstart[r];z<m.rstart[r+1];++z){
                    int c=m.rcol[z];
                    if(c==y0) hy=true; if(c==z0) hz=true; if(c==u1) hu1=true; if(c==u0) au=m.rval[z];
                }
                if(hy && hz && !hu1 && fabs(au)>1e-9){ U.initOn=(int)llround(m.rhs[r]/au); break; }
            }
        }
        // p equation & cap rows
        for(int t=0;t<T;++t){
            int pv=U.pvid[t];
            if(pv<0) continue;
            for(int kk=m.cstart[pv]; kk<m.cstart[pv+1]; ++kk){
                int r=m.crow[kk]; if(m.rt[r]=='E'){
                    // p equation containing unit u or x
                    int uv=U.uvid[t]; bool hasU=false,hasX=false; double cp=0,cu=0,rh=0;
                    for(int z=m.rstart[r];z<m.rstart[r+1];++z){
                        int c=m.rcol[z]; double a=m.rval[z];
                        if(c==pv) cp=a;
                        else if(c==uv){ hasU=true; cu=a; }
                        else if(meta[c].type==6 && meta[c].a==g && meta[c].b==t) hasX=true;
                    }
                    if(fabs(cp-1)<1e-7 && (hasU||hasX)){
                        U.pbase=hasU ? -cu/cp : 0.0;
                        U.pmin[t]=U.pbase; break;
                    }
                }
            }
        }
        // also pmin if x exists but u absent? zero unit
        // capacity and shutdown rows, ramps
        double initLower=-1e100, initUpper=1e100;
        for(int t=0;t<T;++t){
            int pv=U.pvid[t]; if(pv<0) continue;
            double Pmax=0;
            for(int kk=m.cstart[pv]; kk<m.cstart[pv+1]; ++kk){
                int r=m.crow[kk]; if(m.rt[r]!='L') continue;
                bool hp=false,hr=false,hy=false,hz=false,hp2=false;
                double pp=0,pr=0,pu=0,py=0,pz=0;
                for(int z=m.rstart[r];z<m.rstart[r+1];++z){
                    int c=m.rcol[z]; double a=m.rval[z];
                    if(c==pv){hp=true;pp=a;}
                    else if(c==U.rvid[t]){hr=true;pr=a;}
                    else if(c==U.yvid[t]){hy=true;py=a;}
                    else if(t+1<T && c==U.zvid[t+1]){hz=true;pz=a;}
                    else if(t>0 && c==U.pvid[t-1]){hp2=true;}
                }
                if(hp&&hr&&!hp2){
                    double cu=0; for(int z=m.rstart[r];z<m.rstart[r+1];++z) if(m.rcol[z]==U.uvid[t]) cu=m.rval[z];
                    if(!hy && !hz && t==0){
                        if(fabs(pp-1)<1e-7 && fabs(pr-1)<1e-7){
                            if(fabs(m.rhs[r])<1e-9) Pmax=max(Pmax,-cu); // R40 for fixed-output unit
                            double lim=m.rhs[r]-cu; // p+r <= rhs-cu when u=1
                            initUpper=min(initUpper,lim);
                            if(m.rhs[r] < -1e-9) U.initMustOn=true;
                            if(cu==0 && m.rhs[r]>0) U.ru0=min(U.ru0,m.rhs[r]);
                        }
                    } else if(hy && !hz && fabs(m.rhs[r])<1e-9){
                        // normal capacity row p+r -Pmax u + delta y <=0
                        if(fabs(pp-1)<1e-7 && fabs(pr-1)<1e-7) Pmax=max(Pmax,-cu);
                    }
                }
                if(hp && !hr && !hy && !hz && !hp2 && t==0){
                    double cu=0; for(int z=m.rstart[r];z<m.rstart[r+1];++z) if(m.rcol[z]==U.uvid[t]) cu=m.rval[z];
                    if(fabs(pp+1)<1e-7){ // -p + cu u <= rhs
                        if(m.rhs[r] < -1e-9) U.initMustOn=true;
                        initLower=max(initLower, cu - m.rhs[r]);
                    } else if(fabs(pp-1)<1e-7){
                        initUpper=min(initUpper, m.rhs[r]-cu);
                    }
                }
                if(hp&&hz&&!hr&&!hy&&t+1<T){
                    // p - Pmax u + delta z <= 0
                    double cu=0,cz=pz;
                    for(int z=m.rstart[r];z<m.rstart[r+1];++z) if(m.rcol[z]==U.uvid[t]) cu=m.rval[z];
                    if(fabs(pp-1)<1e-7 && fabs(m.rhs[r])<1e-9){
                        Pmax=max(Pmax,-cu);
                        double lim=-cu-cz;
                        if(U.pstop < -1e90) U.pstop=lim;
                        else U.pstop=min(U.pstop,lim);
                    }
                }
            }
            U.pmx[t]=Pmax;
        }
        // pmin/pmax aggregated
        double pb=U.pbase;
        double pmx=0;
        for(int t=0;t<T;++t) pmx=max(pmx,U.pmx[t]);
        if(pmx<=0){ pmx=pb; for(int t=0;t<T;++t) for(auto &s:U.segs[t]) pmx=max(pmx,pb+s.cap); }
        U.pmin.assign(T,pb); U.pmx.assign(T,pmx);
        U.pmax=pmx; U.delta=max(0.0,pmx-pb);
        if(U.pstop < -1e90) U.pstop=U.pmax;
        U.initPminOn=max(U.pbase,initLower);
        U.initPmaxOn=min(U.pmax,initUpper);
        // ramps at t=1
        if(T>1 && U.pvid[0]>=0 && U.pvid[1]>=0){
            int p0=U.pvid[0],p1=U.pvid[1],r0=U.rvid[0],r1=U.rvid[1];
            for(int kk=m.cstart[p0]; kk<m.cstart[p0+1]; ++kk){
                int r=m.crow[kk]; if(m.rt[r]!='L') continue;
                bool hp0=false,hp1=false,hr0=false,hr1=false;
                for(int z=m.rstart[r];z<m.rstart[r+1];++z){
                    int c=m.rcol[z]; if(c==p0)hp0=true; if(c==p1)hp1=true; if(c==r0)hr0=true; if(c==r1)hr1=true;
                }
                if(hp0&&hp1&&hr1&&m.rhs[r]>0) U.ru=m.rhs[r];
                if(hp0&&hp1&&hr0&&m.rhs[r]>0) U.rd=m.rhs[r];
            }
        }
        // min up/down durations from L rows containing u[g,t] and only u/y or u/z
        U.minup=1; U.mindown=1;
        for(int t=0;t<T;++t){
            int uv=U.uvid[t]; if(uv<0) continue;
            for(int kk=m.cstart[uv]; kk<m.cstart[uv+1]; ++kk){
                int r=m.crow[kk]; if(m.rt[r]!='L') continue;
                bool onlyUY=true,onlyUZ=true; int ny=0,nz=0;
                for(int z=m.rstart[r];z<m.rstart[r+1];++z){
                    int c=m.rcol[z]; auto &vm=meta[c];
                    if(vm.type==4 && vm.a==g){ ny++; onlyUZ=false; }
                    else if(vm.type==5 && vm.a==g){ nz++; onlyUY=false; }
                    else if(vm.type==1 && vm.a==g){ }
                    else { onlyUY=false; onlyUZ=false; }
                }
                if(onlyUY && ny>0) U.minup=max(U.minup,ny);
                if(onlyUZ && nz>0 && m.rhs[r]>=0.5) U.mindown=max(U.mindown,nz);
            }
        }
    }

    // k startup cost table
    int KCAP=T+1;
    for(int g=0;g<G;++g){
        Unit &U=I.units[g];
        U.kcost.assign(T, vector<double>(KCAP+1,0.0));
        U.kcostinf.assign(T, vector<char>(KCAP+1,0));
        U.kcons.assign(T, {});
        U.kEqY.assign(T, 0.0); U.kEqRhs.assign(T, 0.0); U.kEqCoef.assign(T, {});
        for(int t=0;t<T;++t){
            if(U.kvars[t].empty()) continue;
            int nk=U.kvars[t].size();
            // equality row
            int eqrow=-1; double ycoef=0, rhs_eq=0; vector<double> kcoef(nk,0);
            int yv=U.yvid[t];
            for(int kk=m.cstart[yv]; kk<m.cstart[yv+1]; ++kk){
                int r=m.crow[kk]; if(m.rt[r]!='E') continue;
                bool hasAny=false; double yc=0; vector<double> kc(nk,0);
                for(int z=m.rstart[r];z<m.rstart[r+1];++z){
                    int c=m.rcol[z]; double a=m.rval[z];
                    if(c==yv) yc=a;
                    for(int j=0;j<nk;++j) if(c==U.kvars[t][j].vid){kc[j]=a;hasAny=true;}
                }
                if(hasAny){ eqrow=r; ycoef=yc; rhs_eq=m.rhs[r]; kcoef=kc; break; }
            }
            U.kEqY[t]=ycoef; U.kEqRhs[t]=rhs_eq; U.kEqCoef[t]=kcoef;
            // constraints for each k var
            U.kcons[t].assign(nk, {});
            for(int j=0;j<nk;++j){
                int kv=U.kvars[t][j].vid;
                for(int kk=m.cstart[kv]; kk<m.cstart[kv+1]; ++kk){
                    int r=m.crow[kk]; if(m.rt[r]!='L') continue;
                    double ak=0; vector<pair<int,double>> zt; int otherK=0;
                    for(int z=m.rstart[r];z<m.rstart[r+1];++z){
                        int c=m.rcol[z]; double a=m.rval[z]; auto &vm=meta[c];
                        if(c==kv) ak=a;
                        else if(vm.type==5 && vm.a==g) zt.push_back({vm.b,a});
                        else if(vm.type==7 && vm.a==g && vm.b==t) otherK++;
                    }
                    if(fabs(ak)>1e-12 && otherK==0) U.kcons[t][j].push_back({ak,zt,m.rhs[r]});
                    else if(otherK>0) cerr<<"WARN coupled k constraint "<<m.rn[r]<<"\n";
                }
            }
            for(int d=1;d<=KCAP;++d){
                // d==KCAP => no z in horizon; else z at t-d if >=0
                int ztime = (d<KCAP && d<=t) ? (t-d) : -1;
                vector<double> ubk(nk,0.0), lbk(nk,0.0), costk(nk);
                bool bad=false;
                for(int j=0;j<nk;++j){
                    int kv=U.kvars[t][j].vid; costk[j]=U.kvars[t][j].cost;
                    ubk[j]=min(1.0, m.ub[kv]); lbk[j]=max(0.0,m.lb[kv]);
                    for(const auto &con:U.kcons[t][j]){
                        double zs=0;
                        for(auto [zt,az]:con.zterms) if(zt==ztime) zs+=az;
                        if(con.kcoef>0) ubk[j]=min(ubk[j],(con.rhs-zs)/con.kcoef);
                        else if(con.kcoef<0) lbk[j]=max(lbk[j],(con.rhs-zs)/con.kcoef);
                    }
                }
                for(int j=0;j<nk;++j){ if(ubk[j]<lbk[j]-1e-9) bad=true; ubk[j]=max(ubk[j],lbk[j]); }
                double target=rhs_eq - ycoef; // y=1
                double cost=0;
                for(int j=0;j<nk;++j) if(kcoef[j] < -1e-12) bad=true;
                if(!bad){
                    double rem=target;
                    for(int j=0;j<nk;++j) rem -= kcoef[j]*lbk[j];
                    vector<int> ord(nk); iota(ord.begin(),ord.end(),0);
                    sort(ord.begin(),ord.end(),[&](int i,int j){ return costk[i]/kcoef[i] < costk[j]/kcoef[j]; });
                    for(int j=0;j<nk;++j) cost += costk[j]*lbk[j];
                    for(int j:ord){
                        double a=kcoef[j]; if(a<=1e-12){ if(fabs(a)>1e-12) bad=true; continue; }
                        double take=min(ubk[j]-lbk[j], max(0.0, rem/a));
                        cost += costk[j]*take; rem -= a*take;
                    }
                    if(fabs(rem)>1e-7) bad=true;
                }
                if(bad){ U.kcostinf[t][d]=1; U.kcost[t][d]=BIG; }
                else U.kcost[t][d]=cost;
            }
        }
    }

    // Network Laplacian sparse LDL^T factor
    I.nref=B-1;
    int n=B-1;
    I.sf=factorReducedLaplacian(n,B,L,I.bu,I.bv,I.bx);
    auto solveTheta = [&](const vector<double>& q, vector<double>& theta){
        sparseSolve(I.sf,B,q,theta);
    };
    auto flowsFromTheta = [&](const vector<double>& th, vector<double>& f){
        vector<double> fl(L);
        for(int l=0;l<L;++l){
            double x=I.bx[l]; if(!(x>1e-15)) x=1.0;
            fl[l]=(th[I.bu[l]]-th[I.bv[l]])/x;
        }
        // residual correction using b rows? refinement later
        f.swap(fl);
    };
    I.fLoad.assign(T, vector<double>(L,0));
    for(int t=0;t<T;++t){
        vector<double> th,f;
        solveTheta(baseInj[t],th); flowsFromTheta(th,f);
        for(int it=0;it<2;++it){
            vector<double> res(n,0.0);
            for(int b=0;b<n;++b) res[b]=baseInj[t][b];
            for(int l=0;l<L;++l){ if(I.bu[l]<n) res[I.bu[l]]-=f[l]; if(I.bv[l]<n) res[I.bv[l]]+=f[l]; }
            double mx=0; for(double v:res) mx=max(mx,fabs(v)); if(mx<1e-11) break;
            vector<double> dth,df; solveTheta(res,dth); flowsFromTheta(dth,df);
            for(int l=0;l<L;++l) f[l]+=df[l];
        }
        I.fLoad[t]=f;
    }
    // PTDF for unique generator buses
    I.genBusIndex.assign(B,-1);
    for(int g=0;g<G;++g){
        int b=I.units[g].bus;
        if(b>=0 && I.genBusIndex[b]<0){ I.genBusIndex[b]=(int)I.genBusList.size(); I.genBusList.push_back(b); }
    }
    int NG=I.genBusList.size();
    I.ptdf.assign((size_t)L*NG,0.0);
    for(int j=0;j<NG;++j){
        int b=I.genBusList[j];
        vector<double> q(B,0.0); if(b>=0) q[b]=1.0;
        vector<double> th,f; solveTheta(q,th); flowsFromTheta(th,f);
        for(int it=0;it<2;++it){
            vector<double> res(n,0.0);
            for(int bb=0;bb<n;++bb) res[bb]=q[bb];
            for(int l=0;l<L;++l){ if(I.bu[l]<n) res[I.bu[l]]-=f[l]; if(I.bv[l]<n) res[I.bv[l]]+=f[l]; }
            double mx=0; for(double v:res) mx=max(mx,fabs(v)); if(mx<1e-12) break;
            vector<double> dth,df; solveTheta(res,dth); flowsFromTheta(dth,df);
            for(int l=0;l<L;++l) f[l]+=df[l];
        }
        for(int l=0;l<L;++l) I.ptdf[(size_t)l*NG+j]=f[l];
    }
    cerr<<"Extracted G="<<G<<" T="<<T<<" B="<<B<<" L="<<L<<" missingX="<<missingX<<" NG="<<NG<<"\n";
    {
        int cnt=0;
        for(int g=0;g<G;++g){
            const Unit& U=I.units[g];
            if(U.initMustOn || U.initPminOn>U.pbase+1e-6 || U.initPmaxOn<U.pmax-1e-6){
                cnt++;
                if(cnt<=6) cerr<<"[init-special] g="<<g<<" mustOn="<<U.initMustOn<<" pbase="<<U.pbase<<" initMin="<<U.initPminOn<<" initMax="<<U.initPmaxOn<<" pmax="<<U.pmax<<"\n";
            }
        }
        cerr<<"[init-special] count="<<cnt<<"\n";
    }
    return I;
}

// ---------------- Commitment DP ----------------
struct DPResult {
    vector<vector<uint8_t>> u,y,z;
    vector<double> selectedP, selectedR;
    double dualValue=0;
};

static inline double segMinCost(const Unit& U,int t,double lam,double mu,double xcap){
    double rem=xcap, val=0;
    vector<pair<double,double>> red;
    red.reserve(U.segs[t].size());
    for(const auto &s:U.segs[t]) red.push_back({s.cost-lam+mu, s.cap});
    sort(red.begin(),red.end());
    for(auto [rc,cap]:red){
        if(rc>=0 || rem<=1e-12) break;
        double take=min(cap,rem); val+=rc*take; rem-=take;
    }
    return val;
}
static inline double onNormalVal(const Instance& I,int g,int t,const vector<double>& lam,const vector<double>& mu,const vector<double>* bias=nullptr){
    const Unit& U=I.units[g];
    double B=U.pmax-U.pbase;
    double v=U.un[t] - lam[t]*U.pbase - mu[t]*B;
    if(bias) v+=(*bias)[g];
    v += segMinCost(U,t,lam[t],mu[t],B);
    return v;
}
static inline double onStartVal(const Instance& I,int g,int t,double kcost,const vector<double>& lam,const vector<double>* bias=nullptr){
    const Unit& U=I.units[g];
    return U.un[t] - lam[t]*U.pbase + kcost + U.ycost[t] + (bias?(*bias)[g]:0.0);
}
static inline double shutdownDiff(const Instance& I,int g,int t,const vector<double>& lam,const vector<double>& mu){
    const Unit& U=I.units[g];
    double B=U.pmax-U.pbase;
    double xstop=max(0.0,min(B, U.pstop-U.pbase));
    double normal=segMinCost(U,t,lam[t],mu[t],B);
    double shut=segMinCost(U,t,lam[t],mu[t],xstop);
    return shut-normal;
}

static DPResult runDP(const Instance& I, const vector<double>& lam, const vector<double>& mu, bool needPaths=true, const vector<double>* bias=nullptr){
    int T=I.T,G=I.G;
    DPResult R;
    if(needPaths){ R.u.assign(G,vector<uint8_t>(T,0)); R.y.assign(G,vector<uint8_t>(T,0)); R.z.assign(G,vector<uint8_t>(T,0)); }
    R.selectedP.assign(T,0); R.selectedR.assign(T,0);
    int KCAP=T+1;
    double dual=0;
    for(int g=0;g<G;++g){
        const Unit& U=I.units[g];
        int MU=max(1,U.minup), MD=max(1,U.mindown);
        // states:
        // on_start: 0
        // on_age a=1..MU (y=0): 1..MU
        // off_len d=1..KCAP: 1+MU .. MU+KCAP
        int S=1+MU+KCAP;
        auto onAgeIdx=[&](int a){return a;};
        auto offIdx=[&](int d){return 1+MU+(d-1);};
        vector<double> cur(S,BIG), nxt(S,BIG);
        vector<vector<int>> prev(T, vector<int>(S,-1));
        vector<vector<uint8_t>> dec(T, vector<uint8_t>(S,0)); // 1 if on at t
        auto relax=[&](int t,int ns,double val,int ps,uint8_t d){
            if(val<nxt[ns]-1e-12){ nxt[ns]=val; prev[t][ns]=ps; dec[t][ns]=d; }
        };
        if(U.initOn){
            // continue on, y=0, age>=MU
            if(U.initPminOn<=U.initPmaxOn+1e-7)
                cur[onAgeIdx(MU)] = onNormalVal(I,g,0,lam,mu,bias);
            // stop at 0
            if(!U.initMustOn) cur[offIdx(1)] = 0.0;
        } else {
            // remain off, no stop in horizon
            if(!U.initMustOn) cur[offIdx(KCAP)] = 0.0;
            // start at 0
            if(U.initPminOn<=U.pbase+1e-7 && U.pbase<=U.initPmaxOn+1e-7)
                cur[0] = onStartVal(I,g,0,U.kcost[0][KCAP],lam,bias);
        }
        for(int t=0;t<T-1;++t){
            fill(nxt.begin(),nxt.end(),BIG);
            for(int s=0;s<S;++s){
                double cv=cur[s]; if(cv>=BIG/2) continue;
                if(s==0 || (s>=1 && s<=MU)){
                    int age=(s==0?1:s);
                    // remain on at t+1 (y=0)
                    int ns=onAgeIdx(min(MU,age+1));
                    relax(t+1,ns,cv+onNormalVal(I,g,t+1,lam,mu,bias),s,1);
                    // stop at t+1
                    if(age>=MU && U.pstop >= U.pbase - 1e-7){
                        double adj = (s==0 ? 0.0 : shutdownDiff(I,g,t,lam,mu));
                        relax(t+1,offIdx(1),cv+adj,s,0);
                    }
                } else {
                    int d=s-(1+MU)+1;
                    // remain off
                    int nd=min(KCAP,d+1);
                    relax(t+1,offIdx(nd),cv,s,0);
                    // start at t+1
                    if(d>=MD){
                        double kc=U.kcost[t+1][min(d,KCAP)];
                        if(kc<BIG/2) relax(t+1,0,cv+onStartVal(I,g,t+1,kc,lam,bias),s,1);
                    }
                }
            }
            cur.swap(nxt);
        }
        int best=-1; double bv=BIG;
        for(int s=0;s<S;++s) if(cur[s]<bv){ bv=cur[s]; best=s; }
        dual += bv;
        if(needPaths && best>=0){
            vector<uint8_t> up(T,0);
            int s=best;
            for(int t=T-1;t>=1;--t){
                up[t]=dec[t][s];
                s=prev[t][s];
            }
            up[0] = (s>=0 && s<=MU) ? 1 : 0;
            for(int t=0;t<T;++t){
                R.u[g][t]=up[t];
                if(t==0){
                    if(U.initOn){ R.y[g][0]=0; R.z[g][0]=up[0]?0:1; }
                    else { R.y[g][0]=up[0]?1:0; R.z[g][0]=0; }
                } else {
                    R.y[g][t]=(up[t] && !up[t-1])?1:0;
                    R.z[g][t]=(!up[t] && up[t-1])?1:0;
                }
            }
        }
        // reconstruct selected p/r for dual subgradient
        if(needPaths){
            for(int t=0;t<T;++t){
                if(!R.u[g][t]) continue;
                double pmin=U.pbase, p=0, r=0;
                if(R.y[g][t]){
                    p=pmin; r=0;
                } else {
                    double B=U.pmax-pmin;
                    double sumx=0;
                    bool shutdownNext=(t+1<T && R.z[g][t+1]);
                    if(!shutdownNext){
                        for(auto &seg:U.segs[t]){
                            if(seg.cost < lam[t]-mu[t]) { sumx+=seg.cap; }
                        }
                        // respect max capacity B
                        if(sumx>B) sumx=B;
                    }
                    p=pmin+sumx;
                    r=min(B, max(0.0, B-sumx));
                    if(mu[t]<=0) r=0;
                }
                R.selectedP[t]+=p;
                R.selectedR[t]+=r;
            }
        }
    }
    for(int t=0;t<T;++t) {
        // constants D and R for Lagrangian
        double D=-accumulate(I.load[t].begin(), I.load[t].end(), 0.0);
        double baseSum=0; for(int b=0;b<I.B;++b){ /* baseInj unavailable here; standard load */ }
        dual += lam[t]*D + mu[t]*I.rreq[t];
    }
    R.dualValue=dual;
    return R;
}

// ---------------- Dispatch for fixed commitment ----------------
static void solveReduced(const Instance& I, const vector<double>& q, vector<double>& th) {
    sparseSolve(I.sf,I.B,q,th);
}
static void flowsFromTheta(const Instance& I,const vector<double>& th,vector<double>& f){
    f.resize(I.L);
    for(int l=0;l<I.L;++l){
        double x=I.bx[l]; if(!(x>1e-15)) x=1.0;
        f[l]=(th[I.bu[l]]-th[I.bv[l]])/x;
    }
}
static void refineFlows(const Instance& I,const vector<double>& q,vector<double>& f){
    int B=I.B,n=I.nref,L=I.L;
    for(int it=0;it<3;++it){
        vector<double> res(n,0.0);
        for(int b=0;b<n;++b) res[b]=q[b];
        for(int l=0;l<L;++l){
            double fl=f[l];
            if(I.bu[l]<n) res[I.bu[l]]-=fl;
            if(I.bv[l]<n) res[I.bv[l]]+=fl;
        }
        double mx=0; for(double v:res) mx=max(mx,fabs(v));
        if(mx<1e-12) break;
        vector<double> dth,df; solveReduced(I,res,dth); flowsFromTheta(I,dth,df);
        for(int l=0;l<L;++l) f[l]+=df[l];
    }
}
static const vector<double>& getPtdfCol(Instance& I,int b){
    auto it=I.ptdfCache.find(b);
    if(it!=I.ptdfCache.end()) return it->second;
    vector<double> q(I.B,0.0); q[b]=1.0;
    vector<double> th,f; solveReduced(I,q,th); flowsFromTheta(I,th,f);
    refineFlows(I,q,f);
    auto [jt,_]=I.ptdfCache.emplace(b,std::move(f));
    return jt->second;
}
static const vector<double>& getBranchPtdfRow(Instance& I,int l){
    auto it=I.branchRowCache.find(l);
    if(it!=I.branchRowCache.end()) return it->second;
    vector<double> q(I.B,0.0);
    int u=I.bu[l], v=I.bv[l];
    if(u>=0 && u<I.nref) q[u]+=1.0;
    if(v>=0 && v<I.nref) q[v]-=1.0;
    vector<double> th; solveReduced(I,q,th);
    double x=I.bx[l]; if(!(x>1e-15)) x=1.0;
    vector<double> row(I.B,0.0);
    for(int b=0;b<I.nref;++b) row[b]=th[b]/x;
    auto [jt,_]=I.branchRowCache.emplace(l,std::move(row));
    return jt->second;
}
static void exactHourFlows(Instance& I,int t,const vector<double>& pcol,const vector<double>& dcol,vector<double>& f){
    int B=I.B;
    vector<double> q(B,0.0);
    for(int b=0;b<B;++b) q[b]=I.baseInj[t][b]+I.dQ[t][b]*dcol[b];
    for(int g=0;g<I.G;++g){
        double pg=I.units[g].pQ*pcol[g];
        if(fabs(pg)>0 && I.units[g].bus>=0) q[I.units[g].bus]+=pg;
    }
    vector<double> th; solveReduced(I,q,th); flowsFromTheta(I,th,f); refineFlows(I,q,f);
}
static void computeFlows(Instance& I, int t, const vector<vector<double>>& p,
                         const vector<vector<double>>& d, vector<double>& f) {
    vector<double> pc(I.G); for(int g=0;g<I.G;++g) pc[g]=p[g][t];
    exactHourFlows(I,t,pc,d[t],f);
}
static double evaluateOverloads(const Instance& I,int t,const vector<double>& f,vector<double>& o){
    o.assign(I.L,0.0);
    double cost=0.0;
    for(const LRow& lr:I.lrows[t]){
        double g=lr.c1*f[lr.f1];
        if(lr.f2>=0) g+=lr.c2*f[lr.f2];
        if(lr.ocoef<0){
            double req=(g-lr.rhs)/(-lr.ocoef);
            if(req>o[lr.obranch]) o[lr.obranch]=req;
        } else if(lr.ocoef>0){
            // upper-bound form; not expected
            double ub=(lr.rhs-g)/lr.ocoef;
            if(ub<o[lr.obranch]) o[lr.obranch]=ub;
        }
    }
    for(int l=0;l<I.L;++l){
        if(o[l]<0) o[l]=0;
        int vid=I.ovid[t][l];
        double c=vid>=0?I.M->obj[vid]:0.0;
        cost+=c*o[l];
    }
    return cost;
}

static double solveKAt(const Instance& I,int g,int t,const vector<vector<uint8_t>>& z,int yval, vector<double>* out=nullptr){
    const Unit& U=I.units[g];
    int nk=U.kvars[t].size();
    if(out) out->assign(nk,0.0);
    double yc=(yval!=0 ? U.ycost[t]*yval : 0.0);
    if(nk==0) return yc;
    vector<double> ub(nk),lb(nk),cost(nk),val(nk,0.0);
    for(int j=0;j<nk;++j){
        int vid=U.kvars[t][j].vid;
        ub[j]=min(1.0,I.M->ub[vid]); lb[j]=max(0.0,I.M->lb[vid]); cost[j]=U.kvars[t][j].cost;
        for(const auto &con:U.kcons[t][j]){
            double zs=0;
            for(auto [zt,az]:con.zterms) if(zt>=0 && zt<I.T) zs+=az*z[g][zt];
            if(con.kcoef>0) ub[j]=min(ub[j],(con.rhs-zs)/con.kcoef);
            else if(con.kcoef<0) lb[j]=max(lb[j],(con.rhs-zs)/con.kcoef);
        }
    }
    for(int j=0;j<nk;++j){ ub[j]=max(ub[j],lb[j]); val[j]=lb[j]; }
    double target=U.kEqRhs[t]-U.kEqY[t]*yval;
    vector<double> a(nk); for(int j=0;j<nk;++j) a[j]=U.kEqCoef[t][j];
    double rem=target; for(int j=0;j<nk;++j) rem-=a[j]*lb[j];
    vector<int> ord(nk); iota(ord.begin(),ord.end(),0);
    sort(ord.begin(),ord.end(),[&](int i,int j){ return cost[i]/a[i] < cost[j]/a[j]; });
    for(int j:ord){
        if(a[j]<=1e-12) continue;
        double take=min(ub[j]-lb[j], max(0.0, rem/a[j]));
        val[j]+=take; rem-=a[j]*take;
    }
    if(fabs(rem)>1e-6){
        // fallback proportional / push to last
        if(fabs(target)<1e-9) fill(val.begin(),val.end(),0.0);
    }
    double c=0; for(int j=0;j<nk;++j){ c+=cost[j]*val[j]; if(out) (*out)[j]=val[j]; }
    return c+yc;
}

struct Commitment {
    vector<vector<uint8_t>> u,y,z;
};

static inline double unitHeadroom(const Unit& U,int t,int T){
    double h=U.pmax-U.pbase;
    if(t>0) h=min(h,U.ru);
    if(t+1<T) h=min(h,U.rd);
    if(t==0 && U.ru0<BIG/2) h=min(h,U.ru0);
    if(t==0) h=min(h,max(0.0,U.initPmaxOn-U.pbase));
    return max(0.0,h);
}
static inline double initXMin(const Unit& U,int t){
    return t==0 ? max(0.0,U.initPminOn-U.pbase) : 0.0;
}

static void commitmentOpStats(const Instance& I,const Commitment& C,
                              vector<double>& minGen,vector<double>& maxGen,
                              vector<double>& maxRes){
    int T=I.T,G=I.G;
    minGen.assign(T,0); maxGen.assign(T,0); maxRes.assign(T,0);
    for(int g=0;g<G;++g){
        const Unit& U=I.units[g];
        for(int t=0;t<T;++t){
            if(!C.u[g][t]) continue;
            double xm=initXMin(U,t);
            minGen[t]+=U.pbase+xm;
            double h=unitHeadroom(U,t,T);
            if(C.y[g][t]) { maxGen[t]+=U.pbase; }
            else if(t+1<T && C.z[g][t+1]) { maxGen[t]+=min({U.pmax,U.pstop,U.pbase+h}); maxRes[t]+=max(0.0,h-xm); }
            else { maxGen[t]+=U.pbase+h; maxRes[t]+=max(0.0,h-xm); }
        }
    }
}

static double commitmentProxyCost(const Instance& I,const Commitment& C,bool& feasible){
    int T=I.T,G=I.G;
    double cost=0; feasible=true;
    // no-load + startup
    for(int g=0;g<G;++g){
        const Unit& U=I.units[g];
        for(int t=0;t<T;++t){
            if(C.u[g][t]) cost+=U.un[t];
            if(C.y[g][t]) cost+=solveKAt(I,g,t,C.z,1);
        }
    }
    for(int t=0;t<T;++t){
        double D=-accumulate(I.baseInj[t].begin(),I.baseInj[t].end(),0.0);
        double pmin=0, maxResBase=0, sumXCap=0, mandX=0, mandCost=0;
        bool infeas=false;
        struct Choice{double cost,cap; int g,s;};
        vector<Choice> choices;
        for(int g=0;g<G;++g){
            const Unit& U=I.units[g];
            double xmin=initXMin(U,t);
            if(t==0 && !C.u[g][t] && U.initMustOn) infeas=true;
            if(!C.u[g][t]) continue;
            pmin+=U.pbase;
            bool isStart=C.y[g][t];
            bool isShut=(t+1<T && C.z[g][t+1]);
            double h=unitHeadroom(U,t,T);
            if(t==0){
                if(U.initPminOn>U.initPmaxOn+1e-7) infeas=true;
                if(isStart && (xmin>1e-7 || U.initPminOn>U.pbase+1e-7 || U.initPmaxOn<U.pbase-1e-7)) infeas=true;
            }
            double allow = isStart ? 0.0 : (isShut ? max(0.0, min({U.pmax,U.pstop,U.pbase+h})-U.pbase) : h);
            if(xmin>allow+1e-7) infeas=true;
            double m=min(xmin,allow);
            if(!isStart) maxResBase += h;
            vector<int> sids(U.segs[t].size()); iota(sids.begin(),sids.end(),0);
            sort(sids.begin(),sids.end(),[&](int a,int b){return U.segs[t][a].cost<U.segs[t][b].cost;});
            double xleft=m, xadd=0, addAllow=max(0.0,allow-m);
            for(int s:sids){
                double sc=U.segs[t][s].cap;
                double tm=min(sc,xleft);
                if(tm>0){ mandX+=tm; mandCost+=tm*U.segs[t][s].cost; xleft-=tm; sc-=tm; }
                double cap=min(sc,max(0.0,addAllow-xadd));
                if(cap>1e-12){ choices.push_back({U.segs[t][s].cost,cap,g,s}); sumXCap+=cap; xadd+=cap; }
            }
        }
        if(infeas){ feasible=false; cost+=1e9; }
        double need=D-pmin-mandX;
        if(need < -1e-7){ feasible=false; cost+=1e9*(-need); need=0; }
        double resAfter=maxResBase-mandX;
        if(resAfter<I.rreq[t]-1e-7){ feasible=false; cost+=1e9*(I.rreq[t]-resAfter); }
        double maxXReserve=max(0.0,resAfter-I.rreq[t]);
        double targetX=min({need,sumXCap,maxXReserve});
        double shed=max(0.0,need-targetX);
        cost+=mandCost+g_shed_cost*shed;
        sort(choices.begin(),choices.end(),[](const Choice&a,const Choice&b){return a.cost<b.cost;});
        double rem=targetX;
        for(auto &ch:choices){
            if(rem<=1e-12) break;
            double take=min(ch.cap,rem); cost+=take*ch.cost; rem-=take;
        }
    }
    return cost;
}

struct DispatchResult {
    vector<vector<double>> p,r, d, f, o;
    vector<vector<vector<double>>> xseg;
    vector<vector<vector<double>>> kval;
    double genCost=0, shedCost=0, overloadCost=0;
    double unCost=0, suCost=0, xCost=0;
    bool feasibleBalance=true, feasibleReserve=true, feasibleRamp=true;
    double minBalanceMargin=INF;
};

static DispatchResult buildDispatch(Instance& I,const Commitment& C){
    int T=I.T,G=I.G,B=I.B,L=I.L;
    DispatchResult R;
    R.p.assign(G,vector<double>(T,0.0));
    R.r.assign(G,vector<double>(T,0.0));
    R.d.assign(T,vector<double>(B,0.0));
    R.f.assign(T,vector<double>(L,0.0));
    R.o.assign(T,vector<double>(L,0.0));
    R.xseg.assign(G,{});
    R.kval.assign(G,{});
    for(int g=0;g<G;++g){
        R.xseg[g].assign(T,{});
        R.kval[g].assign(T,{});
        for(int t=0;t<T;++t){
            R.xseg[g][t].assign(I.units[g].segs[t].size(),0.0);
            R.kval[g][t].assign(I.units[g].kvars[t].size(),0.0);
        }
    }
    vector<double> dTotal(T,0.0);
    // Pass 1: generation dispatch by hour
    for(int t=0;t<T;++t){
        // aggregate target: -sum baseInj (assuming pQ=dQ=1)
        double D=0; for(int b=0;b<B;++b) D-=I.baseInj[t][b];
        double pminSum=0, maxResBase=0, sumXCap=0, mandX=0;
        struct Choice{double cost,cap; int g,s;};
        vector<Choice> choices;
        for(int g=0;g<G;++g){
            const Unit& U=I.units[g];
            double xmin=initXMin(U,t);
            if(t==0 && !C.u[g][t] && U.initMustOn) R.feasibleBalance=false;
            if(!C.u[g][t]) continue;
            pminSum+=U.pbase;
            bool isStart=C.y[g][t];
            bool isShut=(t+1<T && C.z[g][t+1]);
            double h=unitHeadroom(U,t,T);
            if(t==0){
                if(U.initPminOn>U.initPmaxOn+1e-7) R.feasibleBalance=false;
                if(isStart && (xmin>1e-7 || U.initPminOn>U.pbase+1e-7 || U.initPmaxOn<U.pbase-1e-7)) R.feasibleBalance=false;
            }
            if(!isStart) maxResBase += h;
            double allow = isStart ? 0.0 : (isShut ? max(0.0, min({U.pmax,U.pstop,U.pbase+h})-U.pbase) : h);
            if(xmin>allow+1e-7) R.feasibleBalance=false;
            double m=min(xmin,allow);
            mandX+=m;
            vector<int> sids(U.segs[t].size()); iota(sids.begin(),sids.end(),0);
            sort(sids.begin(),sids.end(),[&](int a,int b){return U.segs[t][a].cost<U.segs[t][b].cost;});
            double xleft=m, xadd=0, addAllow=max(0.0,allow-m);
            for(int s:sids){
                double sc=U.segs[t][s].cap;
                double tm=min(sc,xleft);
                if(tm>0){ R.xseg[g][t][s]+=tm; xleft-=tm; sc-=tm; }
                double cap=min(sc,max(0.0,addAllow-xadd));
                if(cap>1e-12){ choices.push_back({U.segs[t][s].cost,cap,g,s}); sumXCap+=cap; xadd+=cap; }
            }
        }
        double needX=D-pminSum-mandX;
        if(needX < -1e-6){ R.feasibleBalance=false; R.minBalanceMargin=min(R.minBalanceMargin,needX); needX=0; }
        else R.minBalanceMargin=min(R.minBalanceMargin,needX);
        double resAfter=maxResBase-mandX;
        double maxXReserve=max(0.0, resAfter-I.rreq[t]);
        double targetX=min({needX,sumXCap,maxXReserve});
        if(resAfter < I.rreq[t]-1e-6) R.feasibleReserve=false;
        if(targetX < needX-1e-7) dTotal[t]=needX-targetX;
        sort(choices.begin(),choices.end(),[](const Choice&a,const Choice&b){return a.cost<b.cost;});
        double rem=max(0.0,targetX);
        for(auto &ch:choices){
            if(rem<=1e-12) break;
            double take=min(ch.cap,rem);
            R.xseg[ch.g][t][ch.s]+=take; rem-=take;
        }
        if(rem>1e-7) { dTotal[t]+=rem; R.feasibleBalance=false; }
        for(int g=0;g<G;++g){
            const Unit& U=I.units[g]; if(!C.u[g][t]) continue;
            double xsum=0; for(double v:R.xseg[g][t]) xsum+=v;
            R.p[g][t]=U.pbase+xsum;
        }
        // allocate d proportional to load
        if(dTotal[t]>1e-12){
            double capsum=0; for(int b=0;b<B;++b) capsum+=I.dload[t][b];
            if(dTotal[t] > capsum+1e-6){ R.feasibleBalance=false; }
            double dd=min(dTotal[t],capsum);
            if(capsum>0) {
                double loadSum=0; for(int b=0;b<B;++b) loadSum+=max(0.0,I.load[t][b]);
                for(int b=0;b<B;++b){
                    double share=(loadSum>0 ? max(0.0,I.load[t][b])/loadSum : 0.0);
                    R.d[t][b]=min(I.dload[t][b], dd*share);
                }
                // fix residual
                double got=accumulate(R.d[t].begin(),R.d[t].end(),0.0);
                double resid=dd-got;
                for(int b=0;b<B && resid>1e-12;++b){
                    double add=min(I.dload[t][b]-R.d[t][b],resid);
                    if(add>0){ R.d[t][b]+=add; resid-=add; }
                }
            }
        }
    }
    // Pass 2: reserve allocation
    for(int t=0;t<T;++t){
        double need=I.rreq[t];
        struct RC{double cap; int g;};
        vector<RC> caps;
        double total=0;
        for(int g=0;g<G;++g){
            const Unit& U=I.units[g]; if(!C.u[g][t]) continue;
            double xt=R.p[g][t]-U.pbase;
            double xprev=(t>0 && C.u[g][t-1]) ? (R.p[g][t-1]-U.pbase) : 0.0;
            double xnext=(t+1<T && C.u[g][t+1]) ? (R.p[g][t+1]-U.pbase) : 0.0;
            double cap=U.delta - U.delta*C.y[g][t] - xt;
            if(t==0) cap=min(cap, (U.initPmaxOn-U.pbase) - xt);
            if(t==0 && U.ru0<BIG/2) cap=min(cap, U.ru0 - xt);
            if(t>0){
                cap=min(cap, U.ru - xt + xprev);
            }
            if(t+1<T){
                cap=min(cap, U.rd - xt + xnext);
            }
            cap=max(0.0,cap);
            if(cap>1e-10){ caps.push_back({cap,g}); total+=cap; }
        }
        if(total < need-1e-6) R.feasibleReserve=false;
        sort(caps.begin(),caps.end(),[](const RC&a,const RC&b){return a.cap>b.cap;});
        double rem=need;
        for(auto &rc:caps){
            if(rem<=1e-12) break;
            double take=min(rc.cap,rem); R.r[rc.g][t]=take; rem-=take;
        }
    }
    // Pass 3: flows, overloads, k, cost
    for(int t=0;t<T;++t){
        computeFlows(I,t,R.p,R.d,R.f[t]);
        R.overloadCost += evaluateOverloads(I,t,R.f[t],R.o[t]);
    }
    for(int g=0;g<G;++g){
        const Unit& U=I.units[g];
        for(int t=0;t<T;++t){
            if(C.u[g][t]) { R.genCost += U.un[t]; R.unCost += U.un[t]; }
            if(C.y[g][t]) { double kc=solveKAt(I,g,t,C.z,1,&R.kval[g][t]); R.genCost += kc; R.suCost += kc; }
            else fill(R.kval[g][t].begin(),R.kval[g][t].end(),0.0);
            for(int s=0;s<(int)U.segs[t].size();++s) { double v=U.segs[t][s].cost*R.xseg[g][t][s]; R.genCost+=v; R.xCost+=v; }
        }
    }
    for(int t=0;t<T;++t) for(int b=0;b<B;++b) R.shedCost += I.M->obj[I.dvid[t][b]]*R.d[t][b];
    // exact ramp checks
    for(int g=0;g<G;++g){
        const Unit& U=I.units[g];
        for(int t=1;t<T;++t){
            double lhs1=R.p[g][t]-R.p[g][t-1]+R.r[g][t]+U.pbase*(C.u[g][t-1]-C.u[g][t]);
            double lhs2=R.p[g][t-1]-R.p[g][t]+R.r[g][t-1]+U.pbase*(C.u[g][t]-C.u[g][t-1]);
            if(lhs1 > U.ru+1e-6 || lhs2 > U.rd+1e-6) R.feasibleRamp=false;
        }
    }
    return R;
}

static void deriveYZ(const Unit& U,const vector<uint8_t>& u,vector<uint8_t>& y,vector<uint8_t>& z){
    int T=u.size(); y.assign(T,0); z.assign(T,0);
    if(T==0) return;
    if(U.initOn){ y[0]=0; z[0]=u[0]?0:1; }
    else { y[0]=u[0]?1:0; z[0]=0; }
    for(int t=1;t<T;++t){
        y[t]=(u[t]&&!u[t-1])?1:0;
        z[t]=(!u[t]&&u[t-1])?1:0;
    }
}

static Commitment tuneCommitment(Instance& I,double timeLimit, vector<double>& bestLam, vector<double>& bestMu,const vector<double>* bias=nullptr,int nsweeps=5){
    int T=I.T,G=I.G;
    vector<double> lam(T,40.0), mu(T,0.0);
    Commitment best; bool haveBest=false; double bestCost=BIG;
    Commitment closest; double closestViol=BIG;
    auto globalEval=[&](vector<double>& mn,vector<double>& mx,vector<double>& mr,double& pc,bool& feas){
        DPResult dp=runDP(I,lam,mu,true,bias);
        Commitment C{dp.u,dp.y,dp.z};
        commitmentOpStats(I,C,mn,mx,mr);
        pc=commitmentProxyCost(I,C,feas);
        double viol=0;
        for(int t=0;t<T;++t){
            double D=-accumulate(I.baseInj[t].begin(),I.baseInj[t].end(),0.0);
            viol += max(0.0,mn[t]-D)/max(1.0,D);
            viol += max(0.0,D+I.rreq[t]-mx[t])/max(1.0,D);
            viol += max(0.0,I.rreq[t]-mr[t])/max(1.0,I.rreq[t]);
        }
        if(feas && pc<bestCost){ bestCost=pc; best=C; haveBest=true; bestLam=lam; bestMu=mu; }
        if(viol<closestViol){ closestViol=viol; closest=C; }
        return dp;
    };
    vector<double> mn,mx,mr; double pc; bool feas;
    // initial global evaluation
    globalEval(mn,mx,mr,pc,feas);
    cerr<<"[tune init] feas="<<feas<<" pc="<<pc<<" viol="<<closestViol<<"\n";
    nsweeps=max(2,nsweeps);
    for(int sw=0;sw<nsweeps;++sw){
        for(int t=0;t<T;++t){
            double D=-accumulate(I.baseInj[t].begin(),I.baseInj[t].end(),0.0);
            // helper eval at candidate price for hour t; only need hour stats for bracket, but also save global feasible candidates opportunistically
            auto evalAt=[&](double lv,double& mn_t,double& mx_t,double& mr_t){
                double old=lam[t]; lam[t]=lv;
                DPResult dp=runDP(I,lam,mu,true,bias);
                // quick hour stats
                double mni=0,mxi=0,mri=0;
                for(int g=0;g<G;++g){
                    const Unit& U=I.units[g]; if(!dp.u[g][t]) continue;
                    double xm=initXMin(U,t);
                    mni+=U.pbase+xm;
                    double h=unitHeadroom(U,t,T);
                    if(dp.y[g][t]) mxi+=U.pbase;
                    else if(t+1<T && dp.z[g][t+1]) { mxi+=min({U.pmax,U.pstop,U.pbase+h}); mri+=max(0.0,h-xm); }
                    else { mxi+=U.pbase+h; mri+=max(0.0,h-xm); }
                }
                mn_t=mni; mx_t=mxi; mr_t=mri;
                Commitment C{dp.u,dp.y,dp.z};
                bool f2; double cost2=commitmentProxyCost(I,C,f2);
                if(f2 && cost2<bestCost){ bestCost=cost2; best=C; haveBest=true; bestLam=lam; bestMu=mu; }
                if(!f2){
                    double viol=0;
                    for(int tt=0;tt<T;++tt){
                        double Dt=-accumulate(I.baseInj[tt].begin(),I.baseInj[tt].end(),0.0);
                        double pmin=0,pmax=0,res=0;
                        for(int g=0;g<G;++g){
                            const Unit& U=I.units[g]; if(!dp.u[g][tt]) continue;
                            double xm=initXMin(U,tt);
                            pmin+=U.pbase+xm;
                            double h=unitHeadroom(U,tt,T);
                            if(dp.y[g][tt]) pmax+=U.pbase;
                            else if(tt+1<T && dp.z[g][tt+1]) { pmax+=min({U.pmax,U.pstop,U.pbase+h}); res+=max(0.0,h-xm); }
                            else { pmax+=U.pbase+h; res+=max(0.0,h-xm); }
                        }
                        viol += max(0.0,pmin-Dt)/max(1.0,Dt) + max(0.0,Dt+I.rreq[tt]-pmax)/max(1.0,Dt) + max(0.0,I.rreq[tt]-res)/max(1.0,I.rreq[tt]);
                    }
                    if(viol<closestViol){ closestViol=viol; closest=C; }
                }
                lam[t]=old;
                return dp;
            };
            // find high price that covers demand and reserve at t
            double lo=0.0, hi=max(1.0, lam[t]);
            double mni,mxi,mri;
            evalAt(hi,mni,mxi,mri);
            int grow=0;
            while((mxi < D+I.rreq[t]-1e-6 || mri < I.rreq[t]-1e-6) && grow<12){
                lo=hi; hi=min(600.0, hi*1.4+2.0);
                evalAt(hi,mni,mxi,mri);
                grow++;
            }
            // ensure lower bound is known non-covering
            double mni0,mxi0,mri0;
            evalAt(0.0,mni0,mxi0,mri0);
            lo=0.0;
            // binary search smallest price that covers pmax/reserve
            double bestHi=hi, bestHiMn=mni, bestHiMx=mxi;
            for(int it=0;it<13;++it){
                double mid=0.5*(lo+hi);
                evalAt(mid,mni,mxi,mri);
                if(mxi>=D+I.rreq[t]-1e-6 && mri>=I.rreq[t]-1e-6){ hi=mid; bestHi=mid; bestHiMn=mni; bestHiMx=mxi; }
                else lo=mid;
            }
            // evaluate hi and lo to choose best local feasible point (min<=D<=max) by proxy of this hour
            double mniL,mxiL,mriL,mniH,mxiH,mriH;
            evalAt(lo,mniL,mxiL,mriL);
            evalAt(hi,mniH,mxiH,mriH);
            double chosen;
            if(mniH<=D+1e-7 && mxiH>=D+I.rreq[t]-1e-7 && mriH>=I.rreq[t]-1e-7) chosen=hi;
            else if(mniL<=D+1e-7 && mxiL>=D+I.rreq[t]-1e-7 && mriL>=I.rreq[t]-1e-7) chosen=lo;
            else {
                // choose closer: prefer avoiding excessive minimum generation
                double vh=max(0.0,mniH-D)+max(0.0,D+I.rreq[t]-mxiH)+max(0.0,I.rreq[t]-mriH);
                double vl=max(0.0,mniL-D)+max(0.0,D+I.rreq[t]-mxiL)+max(0.0,I.rreq[t]-mriL);
                chosen=(vh<=vl ? hi : lo);
            }
            lam[t]=chosen;
        }
        globalEval(mn,mx,mr,pc,feas);
        cerr<<"[tune sweep "<<sw+1<<"] feas="<<feas<<" pc="<<pc<<" best="<<bestCost<<" viol="<<closestViol<<" lam0="<<lam[0]<<" lam12="<<lam[12]<<"\n";
    }
    if(!haveBest){
        cerr<<"[tune] no globally feasible candidate, using closest then repairing\n";
        {
            vector<double> cmn,cmx,cmr; commitmentOpStats(I,closest,cmn,cmx,cmr);
            for(int t=0;t<T;++t){
                double D=-accumulate(I.baseInj[t].begin(),I.baseInj[t].end(),0.0);
                if(cmn[t]>D+1e-6 || cmx[t]<D-1e-6 || cmr[t]<I.rreq[t]-1e-6)
                    cerr<<"[gap t="<<t<<"] D="<<D<<" min="<<cmn[t]<<" max="<<cmx[t]<<" res="<<cmr[t]<<" req="<<I.rreq[t]<<"\n";
            }
        }
        best=closest;
        bestLam=lam; bestMu=mu;
    }
    return best;
}

// ---------------- Full solution assembly and validation ----------------
static vector<double> buildSolutionVector(const Instance& I,const DispatchResult& D,const Commitment& C){
    const Model& m=*I.M;
    vector<double> x(m.vn.size(),0.0);
    for(int g=0;g<I.G;++g){
        const Unit& U=I.units[g];
        for(int t=0;t<I.T;++t){
            if(U.uvid[t]>=0) x[U.uvid[t]]=C.u[g][t];
            if(U.yvid[t]>=0) x[U.yvid[t]]=C.y[g][t];
            if(U.zvid[t]>=0) x[U.zvid[t]]=C.z[g][t];
            if(U.pvid[t]>=0) x[U.pvid[t]]=D.p[g][t];
            if(U.rvid[t]>=0) x[U.rvid[t]]=D.r[g][t];
            for(int s=0;s<(int)U.segs[t].size();++s) x[U.segs[t][s].vid]=D.xseg[g][t][s];
            for(int j=0;j<(int)U.kvars[t].size();++j) x[U.kvars[t][j].vid]=D.kval[g][t][j];
        }
    }
    for(int t=0;t<I.T;++t){
        for(int l=0;l<I.L;++l){
            if(I.fvid[t][l]>=0) x[I.fvid[t][l]]=D.f[t][l];
            if(I.ovid[t][l]>=0) x[I.ovid[t][l]]=D.o[t][l];
        }
        for(int b=0;b<I.B;++b) if(I.dvid[t][b]>=0) x[I.dvid[t][b]]=D.d[t][b];
    }
    return x;
}

struct ValidationReport {
    double maxViol=0, maxIntViol=0, maxBound=0, obj=0;
    long long badRows=0, badInt=0, badBnd=0;
    string worst;
};

static ValidationReport validateSolution(const Model& m,const vector<double>& x){
    ValidationReport V;
    int nj=m.vn.size(), nr=m.rn.size();
    for(int c=0;c<nj;++c){
        double v=x[c]; if(!isfinite(v)){ V.maxBound=INF; V.badBnd++; continue; }
        double bv=max(m.lb[c]-v, v-m.ub[c]);
        if(bv>V.maxBound){ V.maxBound=bv; V.worst=m.vn[c]; }
        if(bv>1e-7) V.badBnd++;
        if(m.isint[c]){
            double iv=fabs(v-round(v)); if(iv>V.maxIntViol) V.maxIntViol=iv; if(iv>1e-7) V.badInt++;
        }
        V.obj += m.obj[c]*v;
    }
    vector<double> lhs(nr,0.0);
    for(int c=0;c<nj;++c){
        if(x[c]==0) continue;
        for(int k=m.cstart[c]; k<m.cstart[c+1]; ++k) lhs[m.crow[k]] += m.cval[k]*x[c];
    }
    for(int r=0;r<nr;++r){
        char typ=m.rt[r];
        if(typ=='N') continue;
        double a=lhs[r], rhs=m.rhs[r], rng=m.rng[r];
        double viol=0;
        if(fabs(rng)<1e-15){
            if(typ=='E') viol=fabs(a-rhs);
            else if(typ=='L') viol=max(0.0,a-rhs);
            else if(typ=='G') viol=max(0.0,rhs-a);
        } else {
            double lo,hi;
            if(typ=='G'){ lo=rhs; hi=rhs+fabs(rng); }
            else if(typ=='L'){ lo=rhs-fabs(rng); hi=rhs; }
            else { if(rng>=0){lo=rhs;hi=rhs+rng;} else {lo=rhs+rng;hi=rhs;} }
            viol=max({0.0,lo-a,a-hi});
        }
        if(viol>V.maxViol){ V.maxViol=viol; V.worst=m.rn[r]; }
        if(viol>1e-6) V.badRows++;
    }
    return V;
}

static void writeJSONAtomic(const Model& m,const vector<double>& x,const string& outPath){
    string tmp=outPath+".tmp."+to_string((long long)getpid());
    FILE* f=fopen(tmp.c_str(),"wb");
    if(!f){ cerr<<"cannot open tmp output "<<tmp<<"\n"; exit(6); }
    fputs("{",f);
    bool first=true;
    char buf[128];
    for(size_t c=0;c<x.size();++c){
        double v=x[c];
        if(!isfinite(v)) v=0.0;
        if(fabs(v)<1e-14) continue;
        if(!first) fputc(',',f); first=false;
        fputc('"',f);
        for(char ch:m.vn[c]){
            if(ch=='"' || ch=='\\') fputc('\\',f);
            fputc(ch,f);
        }
        fputs("\":",f);
        snprintf(buf,sizeof(buf),"%.17g",v);
        fputs(buf,f);
    }
    fputs("}\n",f);
    if(fflush(f)!=0 || fclose(f)!=0){ cerr<<"output write failed\n"; exit(7); }
    if(rename(tmp.c_str(),outPath.c_str())!=0){ cerr<<"rename failed\n"; exit(8); }
    (void)m;
}

static void writeScoreAtomic(const string& path,double val){
    string tmp=path+".tmp."+to_string((long long)getpid())+"."+to_string((long long)(uintptr_t)&path);
    {
        ofstream out(tmp);
        out<<setprecision(17)<<val<<"\n";
    }
    rename(tmp.c_str(),path.c_str());
}


static void printViolations(const Model& m,const vector<double>& x,int maxShow=30){
    int nr=m.rn.size(), nj=m.vn.size();
    vector<double> lhs(nr,0.0);
    for(int c=0;c<nj;++c){ if(x[c]==0) continue; for(int k=m.cstart[c];k<m.cstart[c+1];++k) lhs[m.crow[k]]+=m.cval[k]*x[c]; }
    vector<pair<double,int>> vv;
    for(int r=0;r<nr;++r){
        char typ=m.rt[r]; if(typ=='N') continue;
        double a=lhs[r], rhs=m.rhs[r], rng=m.rng[r], viol=0;
        if(fabs(rng)<1e-15){ if(typ=='E') viol=fabs(a-rhs); else if(typ=='L') viol=max(0.0,a-rhs); else if(typ=='G') viol=max(0.0,rhs-a); }
        else { double lo,hi; if(typ=='G'){lo=rhs;hi=rhs+fabs(rng);} else if(typ=='L'){lo=rhs-fabs(rng);hi=rhs;} else {if(rng>=0){lo=rhs;hi=rhs+rng;}else{lo=rhs+rng;hi=rhs;}} viol=max({0.0,lo-a,a-hi}); }
        if(viol>1e-5) vv.push_back({viol,r});
    }
    sort(vv.rbegin(),vv.rend());
    cerr<<"[violations] count="<<vv.size()<<"\n";
    for(int i=0;i<(int)vv.size() && i<maxShow;++i){
        int r=vv[i].second;
        cerr<<"  "<<m.rn[r]<<" type="<<m.rt[r]<<" lhs="<<setprecision(10)<<lhs[r]<<" rhs="<<m.rhs[r]<<" viol="<<vv[i].first<<"\n";
    }
}

// ---------------- Commitment coordinate optimizer ----------------
struct FastModel {
    int T=0,G=0,BIGT=0;
    vector<vector<double>> head; // max reserve headroom at x=0
    vector<vector<vector<pair<double,double>>>> segN, segS; // (cost,cap) sorted by cost
};

static FastModel buildFast(const Instance& I){
    FastModel F; F.T=I.T; F.G=I.G; F.BIGT=I.T+1;
    F.head.assign(F.G, vector<double>(F.T,0.0));
    F.segN.assign(F.G, vector<vector<pair<double,double>>>(F.T));
    F.segS.assign(F.G, vector<vector<pair<double,double>>>(F.T));
    for(int g=0;g<F.G;++g){
        const Unit& U=I.units[g];
        for(int t=0;t<F.T;++t){
            double h=unitHeadroom(U,t,F.T);
            F.head[g][t]=h;
            auto sortcaps=[&](double allow)->vector<pair<double,double>>{
                vector<pair<double,double>> v;
                vector<int> ids(U.segs[t].size()); iota(ids.begin(),ids.end(),0);
                sort(ids.begin(),ids.end(),[&](int a,int b){return U.segs[t][a].cost<U.segs[t][b].cost;});
                double used=0;
                for(int s:ids){
                    double cap=min(U.segs[t][s].cap,max(0.0,allow-used));
                    if(cap>1e-12){ v.push_back({U.segs[t][s].cost,cap}); used+=cap; }
                }
                return v;
            };
            F.segN[g][t]=sortcaps(h);
            double xstop=max(0.0,min({U.pmax,U.pstop})-U.pbase);
            F.segS[g][t]=sortcaps(min(h,xstop));
        }
    }
    return F;
}

struct SplitSegs {
    bool ok=true;
    double mandX=0, mandCost=0;
    vector<pair<double,double>> rem;
};
static SplitSegs splitSegmentList(const vector<pair<double,double>>& segs,double xmin,double allow){
    SplitSegs r;
    double mleft=max(0.0,xmin), addLeft=max(0.0,allow-xmin);
    for(auto [c,cap]:segs){
        double sc=cap;
        if(mleft>1e-12){ double take=min(sc,mleft); r.mandX+=take; r.mandCost+=take*c; mleft-=take; sc-=take; }
        if(sc>1e-12 && addLeft>1e-12){ double take=min(sc,addLeft); r.rem.push_back({c,take}); addLeft-=take; }
    }
    r.ok=(mleft<=1e-7 && xmin<=allow+1e-7);
    r.mandX=xmin;
    return r;
}

struct BaseHour {
    double pmin=0, res=0, cap=0, mandX=0, mandCost=0;
    bool infeas=false;
    vector<pair<double,double>> choices;
    vector<double> costs, prefCap, prefCost;
    void finalizeSorted(){
        size_t n=choices.size();
        costs.resize(n); prefCap.assign(n+1,0.0); prefCost.assign(n+1,0.0);
        for(size_t i=0;i<n;++i){
            costs[i]=choices[i].first;
            prefCap[i+1]=prefCap[i]+choices[i].second;
            prefCost[i+1]=prefCost[i]+choices[i].first*choices[i].second;
        }
        cap=prefCap[n];
    }
    void finalize(){
        sort(choices.begin(),choices.end(),[](auto&a,auto&b){return a.first<b.first;});
        finalizeSorted();
    }
};

static inline double fillCostFast(const BaseHour& bh,const vector<pair<double,double>>& gs,double target){
    if(target<=1e-12) return 0.0;
    double rem=target, cost=0.0;
    size_t Bn=bh.choices.size(), gi=0, bi=0;
    int ng=min((int)gs.size(),8);
    double gc[8], gp[8];
    for(int i=0;i<ng;++i){ gc[i]=gs[i].first; gp[i]=gs[i].second; }
    while(rem>1e-12 && (bi<Bn || gi<(size_t)ng)){
        if(gi<(size_t)ng && (bi>=Bn || gc[gi] <= bh.costs[bi])){
            double take=min(gp[gi],rem);
            cost+=take*gc[gi]; rem-=take; gp[gi]-=take;
            if(gp[gi]<=1e-14) gi++;
        } else {
            size_t limit=Bn;
            if(gi<(size_t)ng){
                limit=lower_bound(bh.costs.begin()+bi,bh.costs.end(),gc[gi])-bh.costs.begin();
                if(limit<=bi){
                    double take=min(gp[gi],rem); cost+=take*gc[gi]; rem-=take; gp[gi]-=take;
                    if(gp[gi]<=1e-14) gi++;
                    continue;
                }
            }
            double avail=bh.prefCap[limit]-bh.prefCap[bi];
            if(avail<=rem+1e-14){
                cost+=bh.prefCost[limit]-bh.prefCost[bi]; rem-=avail; bi=limit;
            } else {
                double want=bh.prefCap[bi]+rem;
                auto it=lower_bound(bh.prefCap.begin()+bi+1,bh.prefCap.begin()+limit+1,want);
                size_t idx=(size_t)(it-bh.prefCap.begin());
                cost += (bh.prefCost[idx-1]-bh.prefCost[bi]) + (want-bh.prefCap[idx-1])*bh.costs[idx-1];
                rem=0;
            }
        }
    }
    return cost;
}

static inline double evalHourStateBH(const BaseHour& bh,double D,double R,double extraPmin,double extraRes,
                                     const vector<pair<double,double>>& gs,double gMandX,double gMandCost,bool infeasible){
    if(infeasible || bh.infeas) return BIG;
    double pmin=bh.pmin+extraPmin;
    double res=bh.res+extraRes;
    double mandX=bh.mandX+gMandX;
    double pen=0;
    if(pmin>D+1e-7) pen+=1e7*(pmin-D);
    if(res<R-1e-7) pen+=1e7*(R-res);
    double need=D-pmin-mandX;
    if(need < -1e-7){ pen+=1e7*(-need); need=0; }
    double gcap=0; for(auto &q:gs) gcap+=q.second;
    double target=min({need, bh.cap+gcap, max(0.0,res-R)});
    double xc=fillCostFast(bh,gs,target);
    double shed=need-target;
    return pen+bh.mandCost+gMandCost+xc+g_shed_cost*shed;
}

static void computeUnitStateCosts(const Instance& I,const FastModel& F,const Commitment& C,int g,
                                  vector<double>& cOff,vector<double>& cStart,vector<double>& cNorm,vector<double>& cShut){
    int T=I.T,G=I.G;
    cOff.assign(T,BIG); cStart.assign(T,BIG); cNorm.assign(T,BIG); cShut.assign(T,BIG);
    const Unit& U=I.units[g];
    static const vector<pair<double,double>> empty;
    BaseHour bh;
    for(int t=0;t<T;++t){
        double D=-accumulate(I.baseInj[t].begin(),I.baseInj[t].end(),0.0);
        double R=I.rreq[t];
        bh.pmin=0; bh.res=0; bh.mandX=0; bh.mandCost=0; bh.infeas=false; bh.choices.clear();
        for(int h=0;h<G;++h){
            if(h==g) continue;
            if(!C.u[h][t]){
                if(t==0 && I.units[h].initMustOn) bh.infeas=true;
                continue;
            }
            const Unit& H=I.units[h];
            bh.pmin+=H.pbase;
            bool y=C.y[h][t], shut=(t+1<T && C.z[h][t+1]);
            double xmin=initXMin(H,t);
            const auto& sv=y?empty:(shut?F.segS[h][t]:F.segN[h][t]);
            double allowCap=0; for(auto &q:sv) allowCap+=q.second;
            if(y){
                if(t==0 && (xmin>1e-7 || H.initPminOn>H.pbase+1e-7 || H.initPmaxOn<H.pbase-1e-7)) bh.infeas=true;
            } else {
                if(xmin>allowCap+1e-7) bh.infeas=true;
                double xm=min(xmin,allowCap);
                SplitSegs sp=splitSegmentList(sv,xm,allowCap);
                if(!sp.ok) bh.infeas=true;
                bh.res += F.head[h][t]-xm;
                bh.mandX += xm; bh.mandCost += sp.mandCost;
                for(auto q:sp.rem) bh.choices.push_back(q);
            }
        }
        bh.finalize();
        double h=F.head[g][t], xmin=initXMin(U,t), un=U.un[t];
        cOff[t]=evalHourStateBH(bh,D,R,0,0,empty,0,0,(t==0 && U.initMustOn));
        bool sbad=(t==0 && (xmin>1e-7 || U.initPminOn>U.pbase+1e-7 || U.initPmaxOn<U.pbase-1e-7));
        cStart[t]=evalHourStateBH(bh,D,R,U.pbase,0,empty,0,0,sbad);
        if(cStart[t]<BIG/2) cStart[t]+=un;
        for(int mode=0;mode<2;++mode){
            const auto& sv=(mode==0?F.segN[g][t]:F.segS[g][t]);
            double allowCap=0; for(auto&q:sv) allowCap+=q.second;
            bool bad=(t==0 && U.initPminOn>U.initPmaxOn+1e-7);
            double xm=min(xmin,allowCap); if(xmin>allowCap+1e-7) bad=true;
            SplitSegs sp=splitSegmentList(sv,xm,allowCap); if(!sp.ok) bad=true;
            double rr=evalHourStateBH(bh,D,R,U.pbase,h-xm,sp.rem,xm,sp.mandCost,bad);
            double vv=(rr<BIG/2?rr+un:BIG);
            if(mode==0) cNorm[t]=vv; else cShut[t]=vv;
        }
    }
}

static double pathCostLocal(const Instance& I,const Commitment& C,int g,
                            const vector<double>& cOff,const vector<double>& cStart,
                            const vector<double>& cNorm,const vector<double>& cShut){
    const Unit& U=I.units[g]; int T=I.T;
    double cost=0;
    for(int t=0;t<T;++t){
        if(!C.u[g][t]) cost+=cOff[t];
        else if(C.y[g][t]) cost+=cStart[t]+solveKAt(I,g,t,C.z,1);
        else if(t+1<T && C.z[g][t+1]) cost+=cShut[t];
        else cost+=cNorm[t];
    }
    return cost;
}

static double optimizeMonotoneUnit(const Instance& I,const Commitment& C,int g,
                                   const vector<double>& cOff,const vector<double>& cStart,
                                   const vector<double>& cNorm,
                                   vector<uint8_t>& bestU){
    const Unit& U=I.units[g]; int T=I.T, KCAP=T+1;
    int MD=max(1,U.mindown);
    vector<double> prefOff(T+1,0), suffNorm(T+1,0);
    for(int t=0;t<T;++t) prefOff[t+1]=prefOff[t]+cOff[t];
    for(int t=T-1;t>=0;--t) suffNorm[t]=suffNorm[t+1]+cNorm[t];
    double bestc=BIG; bestU.assign(T,0);
    auto tryS=[&](int s,double kc){
        double cost=prefOff[s];
        if(s<T){
            if(cStart[s]>=BIG/2) return;
            cost+=cStart[s]+kc;
            if(s+1<T) cost+=suffNorm[s+1];
        }
        if(cost<bestc){
            bestc=cost;
            for(int t=0;t<T;++t) bestU[t]=(t>=s ? 1:0);
        }
    };
    if(U.initOn){
        // stay on from t0
        double cost=suffNorm[0];
        if(cost<bestc){ bestc=cost; fill(bestU.begin(),bestU.end(),1); }
        // stop at t0, restart at s>=MD, or stay off
        for(int s=MD;s<=T;++s){
            double kc=(s<T ? U.kcost[s][min(s,KCAP)] + U.ycost[s] : 0.0);
            if(s<T && kc>=BIG/2) continue;
            tryS(s,kc);
        }
    } else {
        for(int s=0;s<=T;++s){
            double kc=(s<T ? U.kcost[s][KCAP] + U.ycost[s] : 0.0);
            if(s<T && kc>=BIG/2) continue;
            tryS(s,kc);
        }
    }
    return bestc;
}

static double optimizeShutdownUnitDP(const Instance& I,const Commitment& C,int g,
                                     const vector<double>& cOff,const vector<double>& cStart,
                                     const vector<double>& cNorm,const vector<double>& cShut,
                                     vector<uint8_t>& bestU){
    const Unit& U=I.units[g]; int T=I.T, KCAP=T+1;
    int MU=max(1,U.minup), MD=max(1,U.mindown);
    int S=1+MU+KCAP;
    auto onAgeIdx=[&](int a){return a;};
    auto offIdx=[&](int d){return 1+MU+(d-1);};
    vector<double> cur(S,BIG), nxt(S,BIG);
    vector<vector<int>> prev(T,vector<int>(S,-1));
    vector<vector<uint8_t>> dec(T,vector<uint8_t>(S,0));
    if(U.initOn){
        cur[onAgeIdx(MU)] = cNorm[0];
        cur[offIdx(1)] = cOff[0];
    } else {
        cur[offIdx(KCAP)] = cOff[0];
        double kc=U.kcost[0][KCAP]+U.ycost[0];
        if(kc<BIG/2 && cStart[0]<BIG/2) cur[0]=cStart[0]+kc;
    }
    auto relax=[&](int t,int ns,double val,int ps,uint8_t d){
        if(val<nxt[ns]-1e-12){ nxt[ns]=val; prev[t][ns]=ps; dec[t][ns]=d; }
    };
    for(int t=0;t<T-1;++t){
        fill(nxt.begin(),nxt.end(),BIG);
        for(int s=0;s<S;++s){
            double cv=cur[s]; if(cv>=BIG/2) continue;
            if(s==0 || (s>=1 && s<=MU)){
                int age=(s==0?1:s);
                // stay on at t+1
                int ns=onAgeIdx(min(MU,age+1));
                if(cNorm[t+1]<BIG/2) relax(t+1,ns,cv+cNorm[t+1],s,1);
                // stop at t+1
                if(age>=MU && U.pstop>=U.pbase-1e-7 && cShut[t]<BIG/2 && cOff[t+1]<BIG/2){
                    double adj=(s==0 ? 0.0 : cShut[t]-cNorm[t]);
                    relax(t+1,offIdx(1),cv+adj+cOff[t+1],s,0);
                }
            } else {
                int d=s-(1+MU)+1;
                int nd=min(KCAP,d+1);
                if(cOff[t+1]<BIG/2) relax(t+1,offIdx(nd),cv+cOff[t+1],s,0);
                if(d>=MD && cStart[t+1]<BIG/2){
                    double kc=U.kcost[t+1][min(d,KCAP)]+U.ycost[t+1];
                    if(kc<BIG/2) relax(t+1,0,cv+cStart[t+1]+kc,s,1);
                }
            }
        }
        cur.swap(nxt);
    }
    int best=-1; double bv=BIG;
    for(int s=0;s<S;++s) if(cur[s]<bv){ bv=cur[s]; best=s; }
    bestU.assign(T,0);
    if(best>=0){
        int s=best;
        for(int t=T-1;t>=0;--t){
            if(t==0) bestU[0]=(s>=0 && s<=MU)?1:0;
            else { bestU[t]=dec[t][s]; s=prev[t][s]; }
        }
    }
    return bv;
}

static void setUSchedule(const Unit& U,Commitment& C,int g,const vector<uint8_t>& u){
    C.u[g]=u; deriveYZ(U,u,C.y[g],C.z[g]);
}

struct IncContribution {
    double pmin=0, res=0, mandX=0, mandCost=0;
    bool infeas=false;
    vector<pair<double,double>> segs;
};
struct IncEntry { double cost, cap; int owner; };
struct IncState {
    vector<vector<IncContribution>> contrib;
    vector<vector<IncEntry>> entries;
    vector<double> sumPmin,sumRes,sumMandX,sumMandCost;
    vector<int> sumInfeas;
};

static IncContribution makeContribution(const Instance& I,const FastModel& F,const Commitment& C,int g,int t){
    const Unit& U=I.units[g]; IncContribution c;
    static const vector<pair<double,double>> empty;
    if(!C.u[g][t]){ c.infeas=(t==0 && U.initMustOn); return c; }
    c.pmin=U.pbase;
    bool y=C.y[g][t], shut=(t+1<I.T && C.z[g][t+1]);
    double xmin=initXMin(U,t), h=unitHeadroom(U,t,I.T);
    const auto& sv=y?empty:(shut?F.segS[g][t]:F.segN[g][t]);
    double allowCap=0; for(auto&q:sv) allowCap+=q.second;
    if(y){
        if(t==0 && (xmin>1e-7 || U.initPminOn>U.pbase+1e-7 || U.initPmaxOn<U.pbase-1e-7)) c.infeas=true;
        if(t==0 && U.initPminOn>U.initPmaxOn+1e-7) c.infeas=true;
    } else {
        if(t==0 && U.initPminOn>U.initPmaxOn+1e-7) c.infeas=true;
        if(xmin>allowCap+1e-7) c.infeas=true;
        double xm=min(xmin,allowCap);
        SplitSegs sp=splitSegmentList(sv,xm,allowCap);
        if(!sp.ok) c.infeas=true;
        c.res=h-xm; c.mandX=xm; c.mandCost=sp.mandCost; c.segs=sp.rem;
    }
    return c;
}

static IncState buildIncState(const Instance& I,const FastModel& F,const Commitment& C){
    int T=I.T,G=I.G;
    IncState st;
    st.contrib.assign(G,vector<IncContribution>(T));
    st.entries.assign(T,{});
    st.sumPmin.assign(T,0.0); st.sumRes.assign(T,0.0); st.sumMandX.assign(T,0.0); st.sumMandCost.assign(T,0.0); st.sumInfeas.assign(T,0);
    for(int g=0;g<G;++g) for(int t=0;t<T;++t){
        auto c=makeContribution(I,F,C,g,t);
        st.contrib[g][t]=c;
        st.sumPmin[t]+=c.pmin; st.sumRes[t]+=c.res; st.sumMandX[t]+=c.mandX; st.sumMandCost[t]+=c.mandCost;
        if(c.infeas) st.sumInfeas[t]++;
        for(auto &sg:c.segs) st.entries[t].push_back({sg.first,sg.second,g});
    }
    for(int t=0;t<T;++t) sort(st.entries[t].begin(),st.entries[t].end(),[](auto&a,auto&b){return a.cost<b.cost;});
    return st;
}

static void syncIncUnit(const Instance& I,const FastModel& F,const Commitment& C,IncState& st,int g){
    int T=I.T;
    for(int t=0;t<T;++t){
        auto &old=st.contrib[g][t];
        st.sumPmin[t]-=old.pmin; st.sumRes[t]-=old.res; st.sumMandX[t]-=old.mandX; st.sumMandCost[t]-=old.mandCost;
        if(old.infeas) st.sumInfeas[t]--;
        auto &v=st.entries[t];
        v.erase(remove_if(v.begin(),v.end(),[g](const IncEntry&e){return e.owner==g;}),v.end());
        auto c=makeContribution(I,F,C,g,t);
        st.contrib[g][t]=c;
        st.sumPmin[t]+=c.pmin; st.sumRes[t]+=c.res; st.sumMandX[t]+=c.mandX; st.sumMandCost[t]+=c.mandCost;
        if(c.infeas) st.sumInfeas[t]++;
        for(auto &sg:c.segs){
            IncEntry e{sg.first,sg.second,g};
            auto pos=lower_bound(v.begin(),v.end(),e,[](const IncEntry&a,const IncEntry&b){return a.cost<b.cost;});
            v.insert(pos,e);
        }
    }
}

static void computeUnitStateCostsInc(const Instance& I,const FastModel& F,const IncState& st,int g,
                                     vector<double>& cOff,vector<double>& cStart,vector<double>& cNorm,vector<double>& cShut){
    int T=I.T;
    const Unit& U=I.units[g];
    static const vector<pair<double,double>> empty;
    cOff.assign(T,BIG); cStart.assign(T,BIG); cNorm.assign(T,BIG); cShut.assign(T,BIG);
    BaseHour bh;
    for(int t=0;t<T;++t){
        double D=-accumulate(I.baseInj[t].begin(),I.baseInj[t].end(),0.0), R=I.rreq[t];
        const auto &cg=st.contrib[g][t];
        bh.pmin=st.sumPmin[t]-cg.pmin;
        bh.res=st.sumRes[t]-cg.res;
        bh.mandX=st.sumMandX[t]-cg.mandX;
        bh.mandCost=st.sumMandCost[t]-cg.mandCost;
        bh.infeas=((st.sumInfeas[t]-(cg.infeas?1:0))>0);
        bh.choices.clear();
        for(const auto &e:st.entries[t]) if(e.owner!=g) bh.choices.push_back({e.cost,e.cap});
        bh.finalizeSorted();
        double h=F.head[g][t], xmin=initXMin(U,t), un=U.un[t];
        cOff[t]=evalHourStateBH(bh,D,R,0,0,empty,0,0,(t==0 && U.initMustOn));
        bool sbad=(t==0 && (xmin>1e-7 || U.initPminOn>U.pbase+1e-7 || U.initPmaxOn<U.pbase-1e-7));
        cStart[t]=evalHourStateBH(bh,D,R,U.pbase,0,empty,0,0,sbad);
        if(cStart[t]<BIG/2) cStart[t]+=un;
        for(int mode=0;mode<2;++mode){
            const auto& sv=(mode==0?F.segN[g][t]:F.segS[g][t]);
            double allowCap=0; for(auto&q:sv) allowCap+=q.second;
            bool bad=(t==0 && U.initPminOn>U.initPmaxOn+1e-7);
            double xm=min(xmin,allowCap); if(xmin>allowCap+1e-7) bad=true;
            SplitSegs sp=splitSegmentList(sv,xm,allowCap); if(!sp.ok) bad=true;
            double rr=evalHourStateBH(bh,D,R,U.pbase,h-xm,sp.rem,xm,sp.mandCost,bad);
            double vv=(rr<BIG/2?rr+un:BIG);
            if(mode==0) cNorm[t]=vv; else cShut[t]=vv;
        }
    }
}

static Commitment coordinateOptimize(const Instance& I,Commitment C,double maxSeconds,int maxSweeps=10,uint64_t seed=0,const vector<int>* firstOrder=nullptr,int excludeG=-1){
    int T=I.T,G=I.G;
    FastModel F=buildFast(I);
    // zero-output units are always best off
    for(int g=0;g<G;++g){
        const Unit& U=I.units[g];
        if(U.pmax<=1e-9 && !U.initMustOn){
            vector<uint8_t> u(T,0); setUSchedule(U,C,g,u);
        }
    }
    IncState inc=buildIncState(I,F,C);
    bool feas; double cur=commitmentProxyCost(I,C,feas);
    cerr<<"[coord] start proxy="<<cur<<" feas="<<feas<<"\n";
    auto tstart=chrono::steady_clock::now();
    vector<double> cOff,cStart,cNorm,cShut;
    vector<int> order(G); iota(order.begin(),order.end(),0);
    mt19937_64 rng(seed ? seed : 0x9e3779b97f4a7c15ULL);
    for(int sw=0;sw<maxSweeps;++sw){
        bool improved=false;
        if(sw==0 && firstOrder) order=*firstOrder;
        else if(seed) shuffle(order.begin(),order.end(),rng);
        for(int g:order){
            if(g==excludeG) continue;
            const Unit& U=I.units[g];
            if(U.pmax<=1e-9) continue;
            computeUnitStateCostsInc(I,F,inc,g,cOff,cStart,cNorm,cShut);
            double curUnit=pathCostLocal(I,C,g,cOff,cStart,cNorm,cShut);
            vector<uint8_t> bestU; double bestc;
            bool canShut=(U.pstop>=U.pbase-1e-7);
            if(canShut) bestc=optimizeShutdownUnitDP(I,C,g,cOff,cStart,cNorm,cShut,bestU);
            else bestc=optimizeMonotoneUnit(I,C,g,cOff,cStart,cNorm,bestU);
            if(bestc < curUnit-1e-6){
                setUSchedule(U,C,g,bestU);
                syncIncUnit(I,F,C,inc,g);
                improved=true;
            }
        }
        bool f2; double nxt=commitmentProxyCost(I,C,f2);
        double secs=chrono::duration<double>(chrono::steady_clock::now()-tstart).count();
        cerr<<"[coord sweep "<<sw+1<<"] proxy="<<nxt<<" feas="<<f2<<" improved="<<improved<<" sec="<<secs<<"\n";
        cur=nxt; feas=f2;
        if(!improved || secs>maxSeconds) break;
    }
    return C;
}


// ---------------- Network-aware dispatch improvement ----------------
static void computeHourFlows(Instance& I,int t,const vector<double>& pcol,const vector<double>& dcol,vector<double>& f){
    exactHourFlows(I,t,pcol,dcol,f);
}
struct OptSeg { int g,s; double cost,cap,x,A; };

static double evalBranchOverload(const Instance& I,int t,const vector<double>& f,
                                 vector<double>& o,int& worstBranch,const LRow*& worstRow){
    o.assign(I.L,0.0);
    vector<const LRow*> bestRow(I.L,nullptr);
    for(const LRow& lr:I.lrows[t]){
        double g=lr.c1*f[lr.f1]; if(lr.f2>=0) g+=lr.c2*f[lr.f2];
        if(lr.ocoef<0){
            double req=(g-lr.rhs)/(-lr.ocoef);
            if(req>o[lr.obranch]){ o[lr.obranch]=req; bestRow[lr.obranch]=&lr; }
        }
    }
    double cost=0; worstBranch=-1; double worstCost=0;
    for(int l=0;l<I.L;++l){
        if(o[l]<0)o[l]=0;
        double w=I.M->obj[I.ovid[t][l]];
        cost+=w*o[l];
        if(w*o[l]>worstCost+1e-9){ worstCost=w*o[l]; worstBranch=l; }
    }
    worstRow=(worstBranch>=0?bestRow[worstBranch]:nullptr);
    return cost;
}

static void optimizeDispatchNetwork(Instance& I,const Commitment& C,DispatchResult& D,int maxRounds=10){
    int T=I.T,G=I.G,B=I.B,L=I.L,NG=I.genBusList.size();
    struct Item { int kind; int g,s,b; double cost,cap,x,A; };
    for(int t=0;t<T;++t){
        double hourOv=0, hourSh=0;
        for(int l=0;l<L;++l){ int ov=I.ovid[t][l]; if(D.o[t][l]>1e-12 && ov>=0) hourOv+=I.M->obj[ov]*D.o[t][l]; }
        for(int b=0;b<B;++b){ int dv=I.dvid[t][b]; if(D.d[t][b]>1e-12 && dv>=0) hourSh+=I.M->obj[dv]*D.d[t][b]; }
        if(hourOv<=1e-9 && hourSh<=1e-9) continue;
        vector<Item> items;
        vector<double> pFixed(G,0.0);
        vector<vector<double>> mandPart(G);
        for(int g=0;g<G;++g) mandPart[g].assign(I.units[g].segs[t].size(),0.0);
        double pminSum=0,maxResBase=0,mandX=0;
        for(int g=0;g<G;++g){
            const Unit& U=I.units[g]; if(!C.u[g][t]) continue;
            pminSum+=U.pbase;
            pFixed[g]=U.pbase;
            bool y=C.y[g][t], shut=(t+1<T && C.z[g][t+1]);
            double h=unitHeadroom(U,t,T), xmin=initXMin(U,t);
            if(!y) maxResBase+=h;
            double allow = y?0.0:(shut?max(0.0,min({U.pmax,U.pstop,U.pbase+h})-U.pbase):h);
            vector<int> ids(U.segs[t].size()); iota(ids.begin(),ids.end(),0);
            sort(ids.begin(),ids.end(),[&](int a,int b){
                if(fabs(U.segs[t][a].cost-U.segs[t][b].cost)>1e-12) return U.segs[t][a].cost<U.segs[t][b].cost;
                return a<b;
            });
            double xleft=min(xmin,allow), addLeft=max(0.0,allow-xleft), addUsed=0;
            for(int s:ids){
                double sc=U.segs[t][s].cap;
                double tm=min(sc,xleft); xleft-=tm; sc-=tm;
                mandPart[g][s]=tm; pFixed[g]+=tm; mandX+=tm;
                double curAdd=max(0.0,D.xseg[g][t][s]-tm);
                double cap=min(sc,max(0.0,addLeft-addUsed)); addUsed+=cap;
                if(cap>1e-12) items.push_back({0,g,s,-1,U.segs[t][s].cost,cap,min(cap,curAdd),0.0});
            }
        }
        double Dtot=0; for(int b=0;b<B;++b) Dtot-=I.baseInj[t][b];
        double needOptional=Dtot-pminSum-mandX;
        double maxXReserve=max(0.0,maxResBase-mandX-I.rreq[t]);
        // load shedding items
        for(int b=0;b<B;++b){
            double cap=I.dload[t][b]; if(cap<=1e-10) continue;
            double cost=(I.dvid[t][b]>=0?I.M->obj[I.dvid[t][b]]:0.0);
            items.push_back({1,-1,-1,b,cost,cap,D.d[t][b],0.0});
        }
        double totalVal=0; for(auto&q:items) totalVal+=q.x;
        if(items.empty() || totalVal<=1e-10) continue;
        // split index ranges
        size_t nX=0; while(nX<items.size() && items[nX].kind==0) nX++;
        vector<double> fBase; { vector<double> dzero(B,0.0); computeHourFlows(I,t,pFixed,dzero,fBase); }
        auto currentVectors=[&](const vector<Item>& it, vector<double>& pcol, vector<double>& dcol){
            pcol=pFixed; dcol.assign(B,0.0);
            for(auto&q:it){ if(q.kind==0) pcol[q.g]+=q.x; else dcol[q.b]+=q.x; }
        };
        auto evalItems=[&](const vector<Item>& it, vector<double>& o){
            vector<double> pcol,dcol,f;
            currentVectors(it,pcol,dcol);
            computeHourFlows(I,t,pcol,dcol,f);
            int wb; const LRow* wr;
            double oc=evalBranchOverload(I,t,f,o,wb,wr);
            double c=0; for(auto&q:it) c+=q.cost*q.x;
            return c+oc;
        };
        vector<double> o;
        double bestObj=evalItems(items,o);
        vector<double> bestVals(items.size()); for(size_t j=0;j<items.size();++j) bestVals[j]=items[j].x;
        for(int round=0;round<maxRounds;++round){
            // evaluate current state and find worst branch
            vector<double> pcol,dcol,f;
            currentVectors(items,pcol,dcol);
            computeHourFlows(I,t,pcol,dcol,f);
            int wb; const LRow* wr;
            double ovCost=evalBranchOverload(I,t,f,o,wb,wr);
            double curObj=0; for(auto&q:items) curObj+=q.cost*q.x; curObj+=ovCost;
            if(curObj<bestObj-1e-8){
                bestObj=curObj; for(size_t j=0;j<items.size();++j) bestVals[j]=items[j].x;
            }
            if(ovCost<1e-3 || wr==nullptr) break;
            const LRow& lr=*wr;
            double w=I.M->obj[I.ovid[t][wb]];
            double C0=lr.c1*fBase[lr.f1]; if(lr.f2>=0) C0+=lr.c2*fBase[lr.f2];
            const vector<double>& row1=getBranchPtdfRow(I,lr.f1);
            const vector<double>* row2=(lr.f2>=0 ? &getBranchPtdfRow(I,lr.f2) : nullptr);
            for(auto&q:items){
                if(q.kind==0){
                    int b=I.units[q.g].bus;
                    double av=lr.c1*row1[b]; if(row2) av+=lr.c2*(*row2)[b];
                    q.A=av*I.units[q.g].pQ;
                } else {
                    double av=lr.c1*row1[q.b]; if(row2) av+=lr.c2*(*row2)[q.b];
                    q.A=av;
                }
            }
            double Bconst=lr.rhs-C0;
            if(getenv("NETDEBUG") && (t==17||t==18)){
                vector<int> io(items.size()); iota(io.begin(),io.end(),0);
                sort(io.begin(),io.end(),[&](int i,int j){return items[i].A<items[j].A;});
                double rem=totalVal,xu=0,vmin=0;
                for(int id:io){ if(rem<=1e-12)break; double cap=items[id].cap; if(items[id].kind==0)cap=min(cap,max(0.0,maxXReserve-xu)); double tk=min(cap,rem); vmin+=items[id].A*tk; rem-=tk; if(items[id].kind==0)xu+=tk; }
                vmin-=Bconst;
                cerr<<"[netdbg t="<<t<<" r="<<round<<"] ovCost="<<ovCost<<" wb="<<wb<<" w="<<w<<" vmin="<<vmin<<" totalVal="<<totalVal<<" maxXRes="<<maxXReserve<<"\n";
            }
            size_t nGen=nX, nLoad=items.size()-nX;
            vector<int> ordGen(nGen); iota(ordGen.begin(),ordGen.end(),0);
            vector<int> loadByA(nLoad); iota(loadByA.begin(),loadByA.end(),(int)nX);
            sort(loadByA.begin(),loadByA.end(),[&](int i,int j){
                if(fabs(items[i].A-items[j].A)>1e-15) return items[i].A<items[j].A;
                return i<j;
            });
            vector<int> loadOrig(nLoad); iota(loadOrig.begin(),loadOrig.end(),(int)nX);
            vector<double> gkey(nGen);
            vector<double> tmp(items.size()), bestCut(items.size());
            double bestPrimal=BIG;
            auto evalMu=[&](double mu){
                for(size_t i=0;i<nGen;++i) gkey[i]=items[i].cost+mu*items[i].A;
                sort(ordGen.begin(),ordGen.end(),[&](int i,int j){
                    if(fabs(gkey[i]-gkey[j])>1e-12) return gkey[i]<gkey[j];
                    return i<j;
                });
                fill(tmp.begin(),tmp.end(),0.0);
                double rem=totalVal, xUsed=0.0;
                const vector<int>& loadOrd=(mu>1e-15?loadByA:loadOrig);
                size_t gi=0, li=0;
                while(rem>1e-12 && (gi<ordGen.size() || li<loadOrd.size())){
                    bool takeGen;
                    if(gi>=ordGen.size()) takeGen=false;
                    else if(li>=loadOrd.size()) takeGen=true;
                    else {
                        int ig=ordGen[gi], il=loadOrd[li];
                        double sg=gkey[ig], sl=items[il].cost+mu*items[il].A;
                        if(fabs(sg-sl)>1e-12) takeGen=(sg<sl);
                        else takeGen=(ig<il);
                    }
                    int idx = takeGen ? ordGen[gi++] : loadOrd[li++];
                    double cap=items[idx].cap;
                    if(items[idx].kind==0) cap=min(cap,max(0.0,maxXReserve-xUsed));
                    double take=min(cap,rem);
                    tmp[idx]=take; rem-=take; if(items[idx].kind==0) xUsed+=take;
                }
                double v=-Bconst,c=0;
                for(size_t j=0;j<items.size();++j){v+=items[j].A*tmp[j];c+=items[j].cost*tmp[j];}
                double prim=c+w*max(0.0,v);
                if(prim<bestPrimal){ bestPrimal=prim; bestCut=tmp; }
                return c+mu*v;
            };
            const double gr=(sqrt(5.0)-1.0)/2.0;
            double a=0,b=w,cpt=b-gr*(b-a),dpt=a+gr*(b-a);
            double fc=evalMu(cpt),fd=evalMu(dpt);
            for(int it=0;it<28;++it){
                if(fc>fd){ b=dpt;dpt=cpt;fd=fc;cpt=b-gr*(b-a);fc=evalMu(cpt); }
                else { a=cpt;cpt=dpt;fc=fd;dpt=a+gr*(b-a);fd=evalMu(dpt); }
            }
            evalMu(0.5*(a+b)); evalMu(0.0); evalMu(w);
            for(size_t j=0;j<items.size();++j) items[j].x=bestCut[j];
        }
        for(size_t j=0;j<items.size();++j) items[j].x=bestVals[j];
        // write back
        vector<double> pcol,dcol; currentVectors(items,pcol,dcol);
        for(int g=0;g<G;++g){
            if(C.u[g][t]) D.p[g][t]=pcol[g];
            for(size_t s=0;s<mandPart[g].size();++s) D.xseg[g][t][s]=mandPart[g][s];
        }
        for(auto&q:items) if(q.kind==0) D.xseg[q.g][t][q.s]+=q.x;
        D.d[t]=dcol;
    }
}

static void recomputeDispatchDerived(Instance& I,const Commitment& C,DispatchResult& R){
    int T=I.T,G=I.G,B=I.B,L=I.L;
    for(int g=0;g<G;++g) fill(R.r[g].begin(),R.r[g].end(),0.0);
    // reserve allocation
    for(int t=0;t<T;++t){
        double need=I.rreq[t];
        struct RC{double cap;int g;};
        vector<RC> caps; double total=0;
        for(int g=0;g<G;++g){
            const Unit& U=I.units[g]; if(!C.u[g][t]) continue;
            double xt=R.p[g][t]-U.pbase;
            double xprev=(t>0&&C.u[g][t-1])?(R.p[g][t-1]-U.pbase):0.0;
            double xnext=(t+1<T&&C.u[g][t+1])?(R.p[g][t+1]-U.pbase):0.0;
            double cap=U.delta-U.delta*C.y[g][t]-xt;
            if(t==0) cap=min(cap,(U.initPmaxOn-U.pbase)-xt);
            if(t==0&&U.ru0<BIG/2) cap=min(cap,U.ru0-xt);
            if(t>0) cap=min(cap,U.ru-xt+xprev);
            if(t+1<T) cap=min(cap,U.rd-xt+xnext);
            cap=max(0.0,cap);
            if(cap>1e-10){caps.push_back({cap,g});total+=cap;}
        }
        R.feasibleReserve=(total>=need-1e-6);
        sort(caps.begin(),caps.end(),[](const RC&a,const RC&b){return a.cap>b.cap;});
        double rem=need;
        for(auto&rc:caps){ if(rem<=1e-12)break; double take=min(rc.cap,rem);R.r[rc.g][t]=take;rem-=take; }
    }
    R.overloadCost=0; R.shedCost=0; R.unCost=0; R.suCost=0; R.xCost=0; R.genCost=0;
    for(int t=0;t<T;++t){
        computeFlows(I,t,R.p,R.d,R.f[t]);
        R.overloadCost+=evaluateOverloads(I,t,R.f[t],R.o[t]);
        for(int b=0;b<B;++b) R.shedCost+=I.M->obj[I.dvid[t][b]]*R.d[t][b];
    }
    for(int g=0;g<G;++g){
        const Unit& U=I.units[g];
        for(int t=0;t<T;++t){
            if(C.u[g][t]){R.genCost+=U.un[t];R.unCost+=U.un[t];}
            if(C.y[g][t]){double kc=solveKAt(I,g,t,C.z,1,&R.kval[g][t]);R.genCost+=kc;R.suCost+=kc;}
            for(size_t s=0;s<U.segs[t].size();++s){double v=U.segs[t][s].cost*R.xseg[g][t][s];R.genCost+=v;R.xCost+=v;}
        }
    }
    R.feasibleRamp=true;
    for(int g=0;g<G;++g){
        const Unit& U=I.units[g];
        for(int t=1;t<T;++t){
            double l1=R.p[g][t]-R.p[g][t-1]+R.r[g][t]+U.pbase*(C.u[g][t-1]-C.u[g][t]);
            double l2=R.p[g][t-1]-R.p[g][t]+R.r[g][t-1]+U.pbase*(C.u[g][t]-C.u[g][t-1]);
            if(l1>U.ru+1e-6||l2>U.rd+1e-6) R.feasibleRamp=false;
        }
    }
}


static double hourlyDualValue(const Instance& I,int t,double lam,double mu){
    double D=-accumulate(I.baseInj[t].begin(),I.baseInj[t].end(),0.0);
    double R=I.rreq[t];
    double v=lam*D+mu*R;
    for(int g=0;g<I.G;++g){
        const Unit& U=I.units[g];
        double B=U.pmax-U.pbase;
        double val=U.un[t]-lam*U.pbase-mu*B;
        for(const auto&seg:U.segs[t]) val+=min(0.0,(seg.cost-lam+mu)*seg.cap);
        v+=min(0.0,val);
    }
    return v;
}
static double computeDualLB(const Instance& I,vector<double>* outLam=nullptr,vector<double>* outMu=nullptr){
    const double GR=(sqrt(5.0)-1.0)/2.0;
    double total=0;
    if(outLam) outLam->assign(I.T,0.0);
    if(outMu) outMu->assign(I.T,0.0);
    for(int t=0;t<I.T;++t){
        double lam=50,mu=0;
        for(int outer=0;outer<6;++outer){
            // maximize over lambda in [0,1000]
            double a=0,b=1000;
            double c=b-GR*(b-a),d=a+GR*(b-a);
            double fc=hourlyDualValue(I,t,c,mu),fd=hourlyDualValue(I,t,d,mu);
            for(int it=0;it<32;++it){
                if(fc>fd){b=d;d=c;fd=fc;c=b-GR*(b-a);fc=hourlyDualValue(I,t,c,mu);}
                else{a=c;c=d;fc=fd;d=a+GR*(b-a);fd=hourlyDualValue(I,t,d,mu);}
            }
            // lambda approximately at max; for concave nonsmooth choose midpoint or best sampled
            double bestL=lam,bestV=-BIG;
            for(double x:{a,(a+b)/2,b,c,d}){double v=hourlyDualValue(I,t,x,mu);if(v>bestV){bestV=v;bestL=x;}}
            lam=bestL;
            // maximize over mu in [0,1000]
            a=0;b=1000;c=b-GR*(b-a);d=a+GR*(b-a);
            fc=hourlyDualValue(I,t,lam,c);fd=hourlyDualValue(I,t,lam,d);
            for(int it=0;it<32;++it){
                if(fc>fd){b=d;d=c;fd=fc;c=b-GR*(b-a);fc=hourlyDualValue(I,t,lam,c);}
                else{a=c;c=d;fc=fd;d=a+GR*(b-a);fd=hourlyDualValue(I,t,lam,d);}
            }
            bestV=-BIG;double bestM=mu;
            for(double x:{a,(a+b)/2,b,c,d}){double v=hourlyDualValue(I,t,lam,x);if(v>bestV){bestV=v;bestM=x;}}
            mu=bestM;
        }
        total+=hourlyDualValue(I,t,lam,mu);
        if(outLam) (*outLam)[t]=lam;
        if(outMu) (*outMu)[t]=mu;
    }
    return total;
}


static double commitmentNoLoadStartup(const Instance& I,const Commitment& C,int skipG=-1){
    double c=0; int T=I.T,G=I.G;
    for(int g=0;g<G;++g){
        if(g==skipG) continue;
        const Unit& U=I.units[g];
        for(int t=0;t<T;++t){
            if(C.u[g][t]) c+=U.un[t];
            if(C.y[g][t]) c+=solveKAt(I,g,t,C.z,1);
        }
    }
    return c;
}

static vector<BaseHour> buildBaseHours(const Instance& I,const FastModel& F,const Commitment& C,int excludeG){
    int T=I.T,G=I.G;
    vector<BaseHour> base(T);
    static const vector<pair<double,double>> empty;
    for(int t=0;t<T;++t){
        BaseHour &bh=base[t];
        for(int h=0;h<G;++h){
            if(h==excludeG) continue;
            if(!C.u[h][t]){
                if(t==0 && I.units[h].initMustOn) bh.infeas=true;
                continue;
            }
            const Unit& H=I.units[h];
            bh.pmin+=H.pbase;
            bool y=C.y[h][t], shut=(t+1<T && C.z[h][t+1]);
            double xmin=initXMin(H,t);
            const auto& sv = y ? empty : (shut ? F.segS[h][t] : F.segN[h][t]);
            double allowCap=0; for(auto &q:sv) allowCap+=q.second;
            if(y){
                if(t==0 && (xmin>1e-7 || H.initPminOn>H.pbase+1e-7 || H.initPmaxOn<H.pbase-1e-7)) bh.infeas=true;
            } else {
                if(xmin>allowCap+1e-7) bh.infeas=true;
                double xm=min(xmin,allowCap);
                SplitSegs sp=splitSegmentList(sv,xm,allowCap);
                if(!sp.ok) bh.infeas=true;
                bh.res += F.head[h][t]-xm;
                bh.mandX += xm; bh.mandCost += sp.mandCost;
                for(auto q:sp.rem){ bh.choices.push_back(q); bh.cap+=q.second; }
            }
        }
        bh.finalize();
    }
    return base;
}

static void unitCostsAgainstBase(const Instance& I,const FastModel& F,const vector<BaseHour>& base,int B,
                                 vector<double>& cOff,vector<double>& cStart,vector<double>& cNorm,vector<double>& cShut){
    int T=I.T;
    const Unit& U=I.units[B];
    static const vector<pair<double,double>> empty;
    cOff.assign(T,BIG); cStart.assign(T,BIG); cNorm.assign(T,BIG); cShut.assign(T,BIG);
    for(int t=0;t<T;++t){
        double D=-accumulate(I.baseInj[t].begin(),I.baseInj[t].end(),0.0), R=I.rreq[t];
        const BaseHour& bh=base[t];
        double h=F.head[B][t], xmin=initXMin(U,t), un=U.un[t];
        cOff[t]=evalHourStateBH(bh,D,R,0,0,empty,0,0,(t==0 && U.initMustOn));
        bool sbad=(t==0 && (xmin>1e-7 || U.initPminOn>U.pbase+1e-7 || U.initPmaxOn<U.pbase-1e-7));
        cStart[t]=evalHourStateBH(bh,D,R,U.pbase,0,empty,0,0,sbad);
        if(cStart[t]<BIG/2) cStart[t]+=un;
        for(int mode=0;mode<2;++mode){
            const auto& sv=(mode==0?F.segN[B][t]:F.segS[B][t]);
            double allowCap=0; for(auto&q:sv) allowCap+=q.second;
            bool bad=bh.infeas || (t==0 && U.initPminOn>U.initPmaxOn+1e-7);
            double xm=min(xmin,allowCap); if(xmin>allowCap+1e-7) bad=true;
            SplitSegs sp=splitSegmentList(sv,xm,allowCap); if(!sp.ok) bad=true;
            double rr=evalHourStateBH(bh,D,R,U.pbase,h-xm,sp.rem,xm,sp.mandCost,bad);
            double vv=(rr<BIG/2?rr+un:BIG);
            if(mode==0) cNorm[t]=vv; else cShut[t]=vv;
        }
    }
}

struct CandidateEval {
    bool ok=false;
    double total=BIG;
    DispatchResult D;
};
static CandidateEval evaluateCommitment(Instance& I,const Commitment& C,int rounds=8){
    CandidateEval E;
    DispatchResult D=buildDispatch(I,C);
    if(D.overloadCost<=1e-9 && D.shedCost<=1e-9){
        E.ok = D.feasibleBalance && D.feasibleReserve && D.feasibleRamp;
        E.total = D.genCost;
        E.D=std::move(D);
        return E;
    }
    optimizeDispatchNetwork(I,C,D,rounds);
    recomputeDispatchDerived(I,C,D);
    E.ok = D.feasibleBalance && D.feasibleReserve && D.feasibleRamp;
    E.total = D.genCost + D.shedCost + D.overloadCost;
    E.D=std::move(D);
    return E;
}

static Commitment pairSwapImprove(Instance& I,Commitment C,const FastModel& F,double timeLimit,int maxPasses=3, vector<Commitment>* trajectory=nullptr,int maxCandidates=520){
    int T=I.T,G=I.G;
    auto t0=chrono::steady_clock::now();
    if(trajectory) trajectory->push_back(C);
    bool feas; double curProxy=commitmentProxyCost(I,C,feas);
    CandidateEval curEval=evaluateCommitment(I,C,8);
    double curTotal=curEval.ok?curEval.total:BIG;
    cerr<<"[swap] start proxy="<<curProxy<<" total="<<curTotal<<" feas="<<feas<<"\n";
    vector<double> cOff,cStart,cNorm,cShut;
    for(int pass=0;pass<maxPasses;++pass){
        double elapsed=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
        if(elapsed>timeLimit) break;
        vector<int> onUnits,offUnits;
        for(int g=0;g<G;++g){
            const Unit& U=I.units[g]; if(U.pmax<=1e-9 || U.initMustOn) continue;
            bool ever=false; for(int t=0;t<T;++t) ever|= (C.u[g][t]!=0);
            if(ever) onUnits.push_back(g); else offUnits.push_back(g);
        }
        if(onUnits.empty() || offUnits.empty()) break;
        struct SwapPlan { double pred; int A,B; vector<uint8_t> ub; };
        vector<SwapPlan> plans;
        for(int A:onUnits){
            if(chrono::duration<double>(chrono::steady_clock::now()-t0).count()>timeLimit) break;
            Commitment C2=C;
            { vector<uint8_t> u(T,0); setUSchedule(I.units[A],C2,A,u); }
            double baseNS=commitmentNoLoadStartup(I,C2);
            vector<BaseHour> base=buildBaseHours(I,F,C2,A);
            vector<tuple<double,int,vector<uint8_t>>> local;
            for(int B:offUnits){
                unitCostsAgainstBase(I,F,base,B,cOff,cStart,cNorm,cShut);
                vector<uint8_t> ub; double ubCost;
                if(I.units[B].pstop>=I.units[B].pbase-1e-7)
                    ubCost=optimizeShutdownUnitDP(I,C2,B,cOff,cStart,cNorm,cShut,ub);
                else
                    ubCost=optimizeMonotoneUnit(I,C2,B,cOff,cStart,cNorm,ub);
                double pred=baseNS+ubCost;
                double band=max(1.0,0.0015*curProxy)+1.5*max(0.0,curTotal-curProxy)+3000.0;
                if(pred < curProxy+band) local.push_back({pred,B,std::move(ub)});
            }
            sort(local.begin(),local.end(),[](auto&x,auto&y){return get<0>(x)<get<0>(y);});
            int take=min((int)local.size(),6);
            for(int j=0;j<take;++j){
                auto &[pred,B,ub]=local[j];
                plans.push_back({pred,A,B,std::move(ub)});
            }
        }
        if(plans.empty()) break;
        sort(plans.begin(),plans.end(),[](auto&a,auto&b){return a.pred<b.pred;});
        vector<char> picked(plans.size(),0), seenA(G,0), seenB(G,0);
        vector<int> ids;
        auto addId=[&](int i){ if(!picked[i]){picked[i]=1; ids.push_back(i);} };
        int topKeep=min((int)plans.size(),max(20,maxCandidates/3));
        for(int i=0;i<topKeep;++i) addId(i);
        for(int i=0;i<(int)plans.size();++i) if(!seenA[plans[i].A]){ seenA[plans[i].A]=1; addId(i); }
        for(int i=0;i<(int)plans.size();++i) if(!seenB[plans[i].B]){ seenB[plans[i].B]=1; addId(i); }
        for(int i=0;i<(int)plans.size() && (int)ids.size()<maxCandidates;++i) addId(i);
        double bestTotal=curTotal-1e-6; Commitment bestC; bool have=false;
        int checked=0;
        for(int id:ids){
            if(chrono::duration<double>(chrono::steady_clock::now()-t0).count()>timeLimit) break;
            Commitment C2=C;
            { vector<uint8_t> u0(T,0); setUSchedule(I.units[plans[id].A],C2,plans[id].A,u0); }
            setUSchedule(I.units[plans[id].B],C2,plans[id].B,plans[id].ub);
            CandidateEval E=evaluateCommitment(I,C2,8);
            checked++;
            if(E.ok && E.total<bestTotal){
                bestTotal=E.total; bestC=std::move(C2); have=true;
            }
        }
        cerr<<"[swap pass "<<pass+1<<"] plans="<<plans.size()<<" checked="<<checked<<" best="<<bestTotal<<"\n";
        if(!have) break;
        // try coordinate polishing of the best network-aware candidate
        Commitment Cpol=coordinateOptimize(I,bestC,60.0,3);
        CandidateEval Ep=evaluateCommitment(I,Cpol,8);
        Commitment bestPass=bestC; double passTotal=bestTotal;
        if(Ep.ok && Ep.total<passTotal-1e-6){ bestPass=Cpol; passTotal=Ep.total; }
        C=bestPass;
        curProxy=commitmentProxyCost(I,C,feas);
        curTotal=passTotal;
        if(trajectory) trajectory->push_back(C);
        cerr<<"[swap pass "<<pass+1<<"] total="<<curTotal<<" proxy="<<curProxy<<" improvement="<<(curEval.total-curTotal)<<"\n";
        curEval.total=curTotal;
    }
    return C;
}

static Commitment pairSwapOld(Instance& I,Commitment C,const FastModel& F,double timeLimit,int maxPasses=12,vector<Commitment>* trajectory=nullptr){
    int T=I.T,G=I.G;
    auto t0=chrono::steady_clock::now();
    if(trajectory) trajectory->push_back(C);
    bool feas; double curProxy=commitmentProxyCost(I,C,feas);
    CandidateEval curEval=evaluateCommitment(I,C,8);
    double curTotal=curEval.ok?curEval.total:BIG;
    cerr<<"[oldswap] start proxy="<<curProxy<<" total="<<curTotal<<"\n";
    vector<double> cOff,cStart,cNorm,cShut;
    for(int pass=0;pass<maxPasses;++pass){
        if(chrono::duration<double>(chrono::steady_clock::now()-t0).count()>timeLimit) break;
        vector<int> onUnits,offUnits;
        for(int g=0;g<G;++g){
            const Unit& U=I.units[g]; if(U.pmax<=1e-9 || U.initMustOn) continue;
            bool ever=false; for(int t=0;t<T;++t) ever|= (C.u[g][t]!=0);
            if(ever) onUnits.push_back(g); else offUnits.push_back(g);
        }
        if(onUnits.empty() || offUnits.empty()) break;
        struct SwapCand { double pred; Commitment C; };
        vector<SwapCand> top;
        for(int A:onUnits){
            if(chrono::duration<double>(chrono::steady_clock::now()-t0).count()>timeLimit) break;
            Commitment C2=C;
            { vector<uint8_t> u(T,0); setUSchedule(I.units[A],C2,A,u); }
            double baseNS=commitmentNoLoadStartup(I,C2);
            vector<BaseHour> base=buildBaseHours(I,F,C2,A);
            vector<tuple<double,int,vector<uint8_t>>> local;
            for(int B:offUnits){
                unitCostsAgainstBase(I,F,base,B,cOff,cStart,cNorm,cShut);
                vector<uint8_t> ub; double ubCost;
                if(I.units[B].pstop>=I.units[B].pbase-1e-7)
                    ubCost=optimizeShutdownUnitDP(I,C2,B,cOff,cStart,cNorm,cShut,ub);
                else ubCost=optimizeMonotoneUnit(I,C2,B,cOff,cStart,cNorm,ub);
                double pred=baseNS+ubCost;
                if(pred < curProxy + 0.006*max(1.0,curProxy)) local.push_back({pred,B,ub});
            }
            sort(local.begin(),local.end(),[](auto&x,auto&y){return get<0>(x)<get<0>(y);});
            int take=min((int)local.size(),3);
            for(int j=0;j<take;++j){
                auto &tup=local[j]; int B=get<1>(tup);
                Commitment C3=C2; setUSchedule(I.units[B],C3,B,get<2>(tup));
                top.push_back({get<0>(tup),std::move(C3)});
            }
        }
        if(top.empty()) break;
        sort(top.begin(),top.end(),[](auto&a,auto&b){return a.pred<b.pred;});
        int check=min((int)top.size(),16);
        double bestTotal=curTotal-1e-6; Commitment bestC; bool have=false;
        for(int i=0;i<check;++i){
            if(chrono::duration<double>(chrono::steady_clock::now()-t0).count()>timeLimit) break;
            CandidateEval E=evaluateCommitment(I,top[i].C,8);
            if(E.ok && E.total<bestTotal){ bestTotal=E.total; bestC=top[i].C; have=true; }
        }
        if(!have) break;
        Commitment Cpol=coordinateOptimize(I,bestC,60.0,3);
        CandidateEval Ep=evaluateCommitment(I,Cpol,8);
        Commitment bestPass=bestC; double passTotal=bestTotal;
        if(Ep.ok && Ep.total<passTotal-1e-6){ bestPass=Cpol; passTotal=Ep.total; }
        C=bestPass; curProxy=commitmentProxyCost(I,C,feas); curTotal=passTotal;
        if(trajectory) trajectory->push_back(C);
        cerr<<"[oldswap pass "<<pass+1<<"] total="<<curTotal<<" proxy="<<curProxy<<"\n";
    }
    return C;
}

struct MonoDesc {
    bool valid=false;
    double pmin=0,res=0,mandX=0,mandCost=0,noload=0;
    vector<pair<double,double>> segs;
};
static void buildMonoDescs(const Instance& I,const FastModel& F,vector<vector<array<MonoDesc,3>>>& D){
    int G=I.G,T=I.T;
    D.assign(G,vector<array<MonoDesc,3>>(T));
    for(int g=0;g<G;++g){
        const Unit& U=I.units[g];
        for(int t=0;t<T;++t){
            D[g][t][0].valid=!(t==0 && U.initMustOn);
            MonoDesc s1; s1.valid=true;
            double xmin=initXMin(U,t), h=F.head[g][t];
            if(t==0 && (xmin>1e-7 || U.initPminOn>U.pbase+1e-7 || U.initPmaxOn<U.pbase-1e-7 || U.initPminOn>U.initPmaxOn+1e-7)) s1.valid=false;
            s1.pmin=U.pbase; s1.noload=U.un[t];
            D[g][t][1]=std::move(s1);
            MonoDesc s2; s2.valid=true;
            const auto& sv=F.segN[g][t];
            double allowCap=0; for(auto&q:sv) allowCap+=q.second;
            if(t==0 && U.initPminOn>U.initPmaxOn+1e-7) s2.valid=false;
            if(xmin>allowCap+1e-7) s2.valid=false;
            double xm=min(xmin,allowCap);
            SplitSegs sp=splitSegmentList(sv,xm,allowCap); if(!sp.ok) s2.valid=false;
            s2.pmin=U.pbase; s2.res=max(0.0,h-xmin); s2.mandX=xm; s2.mandCost=sp.mandCost; s2.segs=sp.rem; s2.noload=U.un[t];
            D[g][t][2]=std::move(s2);
        }
    }
}
static inline double fillCostFastRaw(const BaseHour& bh,const double* cin,const double* pin,int ng,double target){
    if(target<=1e-12) return 0.0;
    double rem=target, cost=0.0;
    size_t Bn=bh.choices.size(), bi=0;
    double gc[8], gp[8];
    for(int i=0;i<ng;++i){ gc[i]=cin[i]; gp[i]=pin[i]; }
    int gi=0;
    while(rem>1e-12 && (bi<Bn || gi<ng)){
        if(gi<ng && (bi>=Bn || gc[gi] <= bh.costs[bi])){
            double take=min(gp[gi],rem);
            cost+=take*gc[gi]; rem-=take; gp[gi]-=take;
            if(gp[gi]<=1e-14) gi++;
        } else {
            size_t limit=Bn;
            if(gi<ng){
                limit=lower_bound(bh.costs.begin()+bi,bh.costs.end(),gc[gi])-bh.costs.begin();
                if(limit<=bi){
                    double take=min(gp[gi],rem); cost+=take*gc[gi]; rem-=take; gp[gi]-=take;
                    if(gp[gi]<=1e-14) gi++;
                    continue;
                }
            }
            double avail=bh.prefCap[limit]-bh.prefCap[bi];
            if(avail<=rem+1e-14){
                cost+=bh.prefCost[limit]-bh.prefCost[bi]; rem-=avail; bi=limit;
            } else {
                double want=bh.prefCap[bi]+rem;
                auto it=lower_bound(bh.prefCap.begin()+bi+1,bh.prefCap.begin()+limit+1,want);
                size_t idx=(size_t)(it-bh.prefCap.begin());
                double takeCap=want-bh.prefCap[idx-1];
                cost+=bh.prefCost[idx-1]-bh.prefCost[bi]+takeCap*bh.costs[idx-1];
                rem=0;
            }
        }
    }
    return cost;
}
static inline double evalPairMonoBH(const BaseHour& bh,double D,double R,const MonoDesc& a,const MonoDesc& b){
    if(bh.infeas || !a.valid || !b.valid) return BIG;
    double pmin=bh.pmin+a.pmin+b.pmin;
    double res=bh.res+a.res+b.res;
    double mandX=bh.mandX+a.mandX+b.mandX;
    double mandCost=bh.mandCost+a.mandCost+b.mandCost;
    double pen=0;
    if(pmin>D+1e-7) pen+=1e7*(pmin-D);
    if(res<R-1e-7) pen+=1e7*(R-res);
    double need=D-pmin-mandX;
    if(need < -1e-7){ pen+=1e7*(-need); need=0; }
    double gc[8],gp[8]; int ng=0,i=0,j=0;
    while(i<(int)a.segs.size() || j<(int)b.segs.size()){
        double cc, cp;
        if(j>=(int)b.segs.size() || (i<(int)a.segs.size() && a.segs[i].first<=b.segs[j].first)){ cc=a.segs[i].first; cp=a.segs[i].second; i++; }
        else { cc=b.segs[j].first; cp=b.segs[j].second; j++; }
        if(ng<8){ gc[ng]=cc; gp[ng]=cp; ng++; }
    }
    double gcap=0; for(int k=0;k<ng;++k) gcap+=gp[k];
    double target=min({need,bh.cap+gcap,max(0.0,res-R)});
    double xc=fillCostFastRaw(bh,gc,gp,ng,target);
    double shed=need-target;
    return pen+mandCost+xc+g_shed_cost*shed+a.noload+b.noload;
}

static Commitment monoPair2Opt(Instance& I,Commitment C,const FastModel& F,double timeLimit,int maxPasses,int probeTop,vector<Commitment>* trajectory=nullptr){
    int T=I.T,G=I.G;
    auto t0=chrono::steady_clock::now();
    if(trajectory) trajectory->push_back(C);
    vector<vector<array<MonoDesc,3>>> desc;
    buildMonoDescs(I,F,desc);
    vector<int> noncyc;
    for(int g=0;g<G;++g){ const Unit& U=I.units[g]; if(U.pmax>1e-9 && U.pstop < U.pbase-1e-7) noncyc.push_back(g); }
    auto actOf=[&](int g){
        const Unit& U=I.units[g]; int x=T;
        if(C.u[g][0]) x=(U.initOn?-1:0);
        else { for(int t=0;t<T;++t) if(C.u[g][t]){ x=t; break; } }
        return x;
    };
    auto startCost=[&](int g,int x)->double{
        if(x<0 || x>=T) return 0.0;
        const Unit& U=I.units[g]; int KCAP=T+1;
        if(!U.initOn) return U.ycost[x]+U.kcost[x][KCAP];
        return U.ycost[x]+U.kcost[x][min(x,KCAP)];
    };
    auto makeSched=[&](int g,int x){
        vector<uint8_t> u(T,0);
        if(x<0) fill(u.begin(),u.end(),1);
        else if(x<T) for(int t=x;t<T;++t) u[t]=1;
        return u;
    };
    bool feas; double curProxy=commitmentProxyCost(I,C,feas);
    CandidateEval curEval=evaluateCommitment(I,C,8);
    double curTotal=curEval.ok?curEval.total:BIG;
    cerr<<"[mono2] start proxy="<<curProxy<<" total="<<curTotal<<"\n";
    for(int pass=0;pass<maxPasses;++pass){
        if(chrono::duration<double>(chrono::steady_clock::now()-t0).count()>timeLimit) break;
        IncState st=buildIncState(I,F,C);
        vector<int> act(G,T);
        for(int g:noncyc) act[g]=actOf(g);
        struct PC { double pred; int A,B,xA,xB; };
        vector<PC> cand;
        double netGap=max(0.0,curTotal-curProxy);
        double band=max(1500.0,1.15*netGap+1000.0);
        long long pairsDone=0;
        bool timedOut=false;
        for(size_t ia=0;ia<noncyc.size();++ia){
            int A=noncyc[ia];
            if(act[A]>=T) continue;
            for(size_t ib=ia+1;ib<noncyc.size();++ib){
                int B=noncyc[ib];
                if(!(act[A]<T || act[B]<T)) continue;
                vector<double> ctab; ctab.reserve((size_t)T*9);
                for(int t=0;t<T;++t){
                    BaseHour b;
                    const auto& ca=st.contrib[A][t], &cb=st.contrib[B][t];
                    b.pmin=st.sumPmin[t]-ca.pmin-cb.pmin;
                    b.res=st.sumRes[t]-ca.res-cb.res;
                    b.mandX=st.sumMandX[t]-ca.mandX-cb.mandX;
                    b.mandCost=st.sumMandCost[t]-ca.mandCost-cb.mandCost;
                    b.infeas=((st.sumInfeas[t]-(ca.infeas?1:0)-(cb.infeas?1:0))>0);
                    b.choices.clear();
                    for(const auto& e:st.entries[t]) if(e.owner!=A && e.owner!=B) b.choices.push_back({e.cost,e.cap});
                    b.finalizeSorted();
                    double D=-accumulate(I.baseInj[t].begin(),I.baseInj[t].end(),0.0), R=I.rreq[t];
                    for(int sa=0;sa<3;++sa) for(int sb=0;sb<3;++sb)
                        ctab.push_back(evalPairMonoBH(b,D,R,desc[A][t][sa],desc[B][t][sb]));
                }
                vector<double> pref(9*(T+1),0.0);
                for(int s=0;s<9;++s) for(int t=0;t<T;++t) pref[s*(T+1)+t+1]=pref[s*(T+1)+t]+ctab[t*9+s];
                auto sumRange=[&](int l,int r,int sa,int sb)->double{
                    if(l>=r) return 0.0; int s=sa*3+sb;
                    return pref[s*(T+1)+r]-pref[s*(T+1)+l];
                };
                auto pairSum=[&](int x,int y)->double{
                    auto costAt=[&](int t,int sa,int sb)->double{ return ctab[t*9+sa*3+sb]; };
                    if(x==-1 && y==-1) return sumRange(0,T,2,2);
                    if(x==-1){
                        if(y==T) return sumRange(0,T,2,0);
                        return sumRange(0,y,2,0)+costAt(y,2,1)+sumRange(y+1,T,2,2);
                    }
                    if(y==-1){
                        if(x==T) return sumRange(0,T,0,2);
                        return sumRange(0,x,0,2)+costAt(x,1,2)+sumRange(x+1,T,2,2);
                    }
                    if(x==y){
                        if(x==T) return sumRange(0,T,0,0);
                        return sumRange(0,x,0,0)+costAt(x,1,1)+sumRange(x+1,T,2,2);
                    }
                    if(x<y){
                        double v=sumRange(0,x,0,0)+costAt(x,1,0);
                        if(y==T) v+=sumRange(x+1,T,2,0);
                        else v+=sumRange(x+1,y,2,0)+costAt(y,2,1)+sumRange(y+1,T,2,2);
                        return v;
                    } else {
                        double v=sumRange(0,y,0,0)+costAt(y,0,1);
                        if(x==T) v+=sumRange(y+1,T,0,2);
                        else v+=sumRange(y+1,x,0,2)+costAt(x,1,2)+sumRange(x+1,T,2,2);
                        return v;
                    }
                };
                int xA0=act[A], xB0=act[B];
                double oldSum=pairSum(xA0,xB0);
                double oldSc=startCost(A,xA0)+startCost(B,xB0);
                auto getValid=[&](int g,vector<int>& out){
                    const Unit& U=I.units[g];
                    if(U.initMustOn){ if(U.initOn) out.push_back(-1); else out.push_back(0); return; }
                    if(U.initOn){ out.push_back(-1); int MD=max(1,U.mindown); for(int x=MD;x<=T;++x) out.push_back(x); }
                    else for(int x=0;x<=T;++x) out.push_back(x);
                };
                vector<int> xsA,xsB; getValid(A,xsA); getValid(B,xsB);
                double bestV=BIG; int bx=xA0,by=xB0;
                for(int x:xsA) for(int y:xsB){
                    double v=pairSum(x,y)+startCost(A,x)+startCost(B,y);
                    if(v<bestV){ bestV=v; bx=x; by=y; }
                }
                double pred=curProxy-oldSum-oldSc+bestV;
                bool changed=(bx!=xA0 || by!=xB0);
                if(changed && pred < curProxy+band) cand.push_back({pred,A,B,bx,by});
                pairsDone++;
            }
            if(chrono::duration<double>(chrono::steady_clock::now()-t0).count()>timeLimit){ timedOut=true; break; }
        }
        if(timedOut) break;
        cerr<<"[mono2 pass "<<pass+1<<"] scanned="<<pairsDone<<" cands="<<cand.size()<<"\n";
        if(cand.empty()) break;
        sort(cand.begin(),cand.end(),[](const PC&a,const PC&b){return a.pred<b.pred;});
        vector<int> ids;
        vector<char> picked(cand.size(),0), seenA(G,0), seenB(G,0);
        auto addId=[&](int i){ if(!picked[i]){picked[i]=1; ids.push_back(i);} };
        int primary=min((int)cand.size(),probeTop);
        for(int i=0;i<primary;++i) addId(i);
        for(int i=0;i<(int)cand.size() && (int)ids.size()<probeTop+140;++i) if(!seenA[cand[i].A]){ seenA[cand[i].A]=1; addId(i); }
        for(int i=0;i<(int)cand.size() && (int)ids.size()<probeTop+280;++i) if(!seenB[cand[i].B]){ seenB[cand[i].B]=1; addId(i); }
        double bestTotal=curTotal-1e-6; Commitment bestC; bool have=false;
        int checked=0;
        for(int id:ids){
            if(chrono::duration<double>(chrono::steady_clock::now()-t0).count()>timeLimit) break;
            Commitment C2=C;
            setUSchedule(I.units[cand[id].A],C2,cand[id].A,makeSched(cand[id].A,cand[id].xA));
            setUSchedule(I.units[cand[id].B],C2,cand[id].B,makeSched(cand[id].B,cand[id].xB));
            CandidateEval E=evaluateCommitment(I,C2,8);
            checked++;
            if(E.ok && E.total<bestTotal-1e-7){ bestTotal=E.total; bestC=std::move(C2); have=true; }
        }
        cerr<<"[mono2 pass "<<pass+1<<"] checked="<<checked<<" best="<<bestTotal<<" improved="<<have<<"\n";
        if(!have) break;
        Commitment Cpol=coordinateOptimize(I,bestC,30.0,4);
        CandidateEval Ep=evaluateCommitment(I,Cpol,8);
        if(Ep.ok && Ep.total<bestTotal-1e-6){ bestC=Cpol; bestTotal=Ep.total; }
        C=bestC; curEval=evaluateCommitment(I,C,8); curTotal=curEval.total;
        curProxy=commitmentProxyCost(I,C,feas);
        if(trajectory) trajectory->push_back(C);
        cerr<<"[mono2 accept] total="<<curTotal<<" proxy="<<curProxy<<"\n";
    }
    return C;
}

struct UnitSchedCand {
    double predProxy;
    int g;
    vector<uint8_t> u;
};
static Commitment netSingleImprove(Instance& I,Commitment C,double timeLimit,int maxPasses,int perUnit,int maxProbe,vector<Commitment>* trajectory=nullptr){
    int T=I.T,G=I.G,KCAP=T+1;
    auto t0=chrono::steady_clock::now();
    if(trajectory) trajectory->push_back(C);
    FastModel F=buildFast(I);
    bool cf; double curProxy=commitmentProxyCost(I,C,cf);
    CandidateEval curE=evaluateCommitment(I,C,8);
    double curTotal=curE.ok?curE.total:BIG;
    cerr<<"[netsingle] start proxy="<<curProxy<<" total="<<curTotal<<"\n";
    vector<double> cOff,cStart,cNorm,cShut;
    for(int pass=0;pass<maxPasses;++pass){
        if(chrono::duration<double>(chrono::steady_clock::now()-t0).count()>timeLimit) break;
        IncState inc=buildIncState(I,F,C);
        double netGap=max(0.0,curTotal-curProxy);
        double band=max(1800.0,1.25*netGap+1000.0);
        vector<UnitSchedCand> all;
        for(int g=0;g<G;++g){
            const Unit& U=I.units[g];
            if(U.pmax<=1e-9 || U.initMustOn) continue;
            computeUnitStateCostsInc(I,F,inc,g,cOff,cStart,cNorm,cShut);
            double curLocal=pathCostLocal(I,C,g,cOff,cStart,cNorm,cShut);
            vector<double> prefOff(T+1,0),suffNorm(T+1,0);
            for(int t=0;t<T;++t) prefOff[t+1]=prefOff[t]+cOff[t];
            for(int t=T-1;t>=0;--t) suffNorm[t]=suffNorm[t+1]+cNorm[t];
            vector<tuple<double,int,vector<uint8_t>>> local;
            auto addStart=[&](int s,double kc){
                if(s<T && cStart[s]>=BIG/2) return;
                double c=prefOff[s];
                if(s<T) c+=cStart[s]+kc+suffNorm[s+1];
                vector<uint8_t> u(T,0);
                if(s<T) for(int t=s;t<T;++t) u[t]=1;
                double pred=curProxy+c-curLocal;
                if(pred < curTotal+band) local.push_back({pred,s,std::move(u)});
            };
            if(U.initOn){
                double p=curProxy+suffNorm[0]-curLocal;
                if(p < curTotal+band){
                    vector<uint8_t> u(T,1);
                    if(u!=C.u[g]) local.push_back({p,-1,std::move(u)});
                }
                int MD=max(1,U.mindown);
                for(int s=MD;s<=T;++s){
                    double kc=(s<T?U.kcost[s][min(s,KCAP)]+U.ycost[s]:0.0);
                    if(s<T && kc>=BIG/2) continue;
                    addStart(s,kc);
                }
            } else {
                for(int s=0;s<=T;++s){
                    double kc=(s<T?U.kcost[s][KCAP]+U.ycost[s]:0.0);
                    if(s<T && kc>=BIG/2) continue;
                    addStart(s,kc);
                }
            }
            if(U.pstop>=U.pbase-1e-7){
                vector<uint8_t> ub; double bc=optimizeShutdownUnitDP(I,C,g,cOff,cStart,cNorm,cShut,ub);
                if(bc<BIG/2){
                    double pred=curProxy+bc-curLocal;
                    if(pred < curTotal+band && ub!=C.u[g]) local.push_back({pred,-2,std::move(ub)});
                }
            }
            sort(local.begin(),local.end(),[](auto&a,auto&b){return get<0>(a)<get<0>(b);});
            int take=min((int)local.size(),perUnit);
            for(int q=0;q<take;++q){
                auto &tup=local[q];
                all.push_back({get<0>(tup),g,std::move(get<2>(tup))});
            }
        }
        sort(all.begin(),all.end(),[](const UnitSchedCand&a,const UnitSchedCand&b){return a.predProxy<b.predProxy;});
        int check=min((int)all.size(),maxProbe);
        double bestTotal=curTotal-1e-7; Commitment bestC; bool have=false;
        for(int q=0;q<check;++q){
            if(chrono::duration<double>(chrono::steady_clock::now()-t0).count()>timeLimit) break;
            Commitment C2=C; setUSchedule(I.units[all[q].g],C2,all[q].g,all[q].u);
            CandidateEval E2=evaluateCommitment(I,C2,8);
            if(E2.ok && E2.total<bestTotal-1e-7){ bestTotal=E2.total; bestC=std::move(C2); have=true; }
        }
        cerr<<"[netsingle pass "<<pass+1<<"] cands="<<all.size()<<" checked="<<check<<" best="<<bestTotal<<" improved="<<have<<"\n";
        if(!have) break;
        Commitment Cpol=coordinateOptimize(I,bestC,30.0,4);
        CandidateEval Ep=evaluateCommitment(I,Cpol,8);
        if(Ep.ok && Ep.total<bestTotal-1e-6){ bestC=Cpol; bestTotal=Ep.total; }
        C=bestC; curE=evaluateCommitment(I,C,8); curTotal=curE.total;
        curProxy=commitmentProxyCost(I,C,cf);
        if(trajectory) trajectory->push_back(C);
        cerr<<"[netsingle accept] total="<<curTotal<<" proxy="<<curProxy<<"\n";
    }
    return C;
}

static vector<uint8_t> randomValidMonotone(const Unit& U,int T,mt19937_64& rng){
    int MD=max(1,U.mindown);
    vector<int> starts;
    if(U.initOn){
        starts.push_back(0);
        for(int s=MD;s<=T;++s) starts.push_back(s);
    } else {
        for(int s=0;s<=T;++s) starts.push_back(s);
    }
    if(U.initMustOn){
        vector<int> filter;
        for(int s:starts){
            if(s!=0) continue;
            if(U.initOn) filter.push_back(0);
            else if(U.initPminOn<=U.pbase+1e-7 && U.pbase<=U.initPmaxOn+1e-7) filter.push_back(0);
        }
        if(!filter.empty()) starts=filter;
    }
    int s=starts[rng()%starts.size()];
    vector<uint8_t> u(T,0);
    if(s<T) for(int t=s;t<T;++t) u[t]=1;
    return u;
}

static vector<uint8_t> randomOnMonotone(const Unit& U,int T,mt19937_64& rng){
    int MD=max(1,U.mindown);
    vector<int> starts;
    if(U.initOn){
        starts.push_back(0);
        for(int s=MD;s<T;++s) starts.push_back(s);
    } else {
        for(int s=0;s<T;++s) starts.push_back(s);
    }
    if(U.initMustOn){
        vector<int> f;
        for(int s:starts) if(s==0) f.push_back(0);
        if(!f.empty()) starts=f;
    }
    if(starts.empty()){
        vector<uint8_t> u(T,0); if(T)u[0]=1; return u;
    }
    int s=starts[rng()%starts.size()];
    vector<uint8_t> u(T,0); for(int t=s;t<T;++t) u[t]=1; return u;
}

static void perturbCommitment(const Instance& I,Commitment& C,mt19937_64& rng,int strength){
    int T=I.T,G=I.G;
    vector<int> active,onU,offU;
    for(int g=0;g<G;++g){
        const Unit& U=I.units[g]; if(U.pmax<=1e-9) continue;
        active.push_back(g);
        bool ever=false; for(int t=0;t<T;++t) ever|=C.u[g][t];
        if(ever) onU.push_back(g); else if(!U.initMustOn) offU.push_back(g);
    }
    bool swapMode=(!onU.empty() && !offU.empty() && (rng()%100)<55);
    if(swapMode){
        int nswap=1+(int)(rng()%max(1,min(4,(int)min(onU.size(),offU.size()))));
        for(int it=0;it<nswap;++it){
            // sample expensive on unit and cheap off unit
            int A=onU[rng()%onU.size()]; double bestRatio=-1;
            for(int q=0;q<3;++q){ int cand=onU[rng()%onU.size()]; double r=I.units[cand].un[0]/max(1e-6,I.units[cand].pmax); if(r>bestRatio){bestRatio=r;A=cand;} }
            int B=offU[rng()%offU.size()]; double bestR=1e300;
            for(int q=0;q<3;++q){ int cand=offU[rng()%offU.size()]; double r=I.units[cand].un[0]/max(1e-6,I.units[cand].pmax); if(r<bestR){bestR=r;B=cand;} }
            if(A!=B){
                vector<uint8_t> u0(T,0); setUSchedule(I.units[A],C,A,u0);
                auto ub=randomOnMonotone(I.units[B],T,rng); setUSchedule(I.units[B],C,B,ub);
            }
        }
    } else {
        int kmax=max(2,min((int)active.size(),strength));
        int k=2+(int)(rng()%max(1,kmax-1));
        for(int it=0;it<k;++it){
            int g;
            if(!onU.empty() && (rng()%100)<65) g=onU[rng()%onU.size()];
            else g=active[rng()%active.size()];
            const Unit& U=I.units[g];
            if(U.initMustOn){ vector<uint8_t> u0(T,0); if(T)u0[0]=1; setUSchedule(U,C,g,u0); }
            else {
                int r=rng()%100;
                if(r<45){ vector<uint8_t> u0(T,0); setUSchedule(U,C,g,u0); }
                else if(r<85){ auto u0=randomValidMonotone(U,T,rng); setUSchedule(U,C,g,u0); }
                else {
                    int cur=T; for(int t=0;t<T;++t) if(C.u[g][t]){cur=t;break;}
                    int MD=max(1,U.mindown); int delta=1+(int)(rng()%8);
                    int ns=cur+((rng()&1)?delta:-delta); ns=max(0,min(T,ns));
                    if(U.initOn && ns>0 && ns<MD) ns=MD;
                    vector<uint8_t> u0(T,0); if(ns<T) for(int t=ns;t<T;++t) u0[t]=1;
                    setUSchedule(U,C,g,u0);
                }
            }
        }
    }
}

static void perturbCommitmentRandom(const Instance& I,Commitment& C,mt19937_64& rng,int strength){
    int T=I.T,G=I.G;
    vector<int> active,onU;
    for(int g=0;g<G;++g){
        const Unit& U=I.units[g]; if(U.pmax<=1e-9) continue;
        active.push_back(g);
        bool ever=false; for(int t=0;t<T;++t) ever|=C.u[g][t];
        if(ever) onU.push_back(g);
    }
    int kmax=max(2,min((int)active.size(),strength));
    int k=2+(int)(rng()%max(1,kmax-1));
    for(int it=0;it<k;++it){
        int g;
        if(!onU.empty() && (rng()%100)<65) g=onU[rng()%onU.size()];
        else g=active[rng()%active.size()];
        const Unit& U=I.units[g];
        if(U.initMustOn){ vector<uint8_t> u0(T,0); if(T)u0[0]=1; setUSchedule(U,C,g,u0); }
        else {
            int r=rng()%100;
            if(r<45){ vector<uint8_t> u0(T,0); setUSchedule(U,C,g,u0); }
            else if(r<85){ auto u0=randomValidMonotone(U,T,rng); setUSchedule(U,C,g,u0); }
            else {
                int cur=T; for(int t=0;t<T;++t) if(C.u[g][t]){cur=t;break;}
                int MD=max(1,U.mindown); int delta=1+(int)(rng()%8);
                int ns=cur+((rng()&1)?delta:-delta); ns=max(0,min(T,ns));
                if(U.initOn && ns>0 && ns<MD) ns=MD;
                vector<uint8_t> u0(T,0); if(ns<T) for(int t=ns;t<T;++t) u0[t]=1;
                setUSchedule(U,C,g,u0);
            }
        }
    }
}

static uint64_t commitmentHash(const Commitment& C){
    uint64_t h=1469598103934665603ULL;
    for(auto &row:C.u) for(uint8_t b:row){ h^=(uint64_t)(b+1); h*=1099511628211ULL; }
    return h;
}

static Commitment buildAllOffCommitment(const Instance& I){
    int T=I.T,G=I.G;
    Commitment C;
    C.u.assign(G,vector<uint8_t>(T,0));
    C.y.assign(G,vector<uint8_t>(T,0));
    C.z.assign(G,vector<uint8_t>(T,0));
    for(int g=0;g<G;++g){
        const Unit& U=I.units[g];
        if(U.initMustOn){
            for(int t=0;t<T;++t) C.u[g][t]=1;
        }
        deriveYZ(U,C.u[g],C.y[g],C.z[g]);
    }
    return C;
}

static vector<int> costOrder(const Instance& I,uint64_t seed=0,int mode=0){
    int G=I.G,T=max(1,I.T);
    vector<pair<double,int>> v;
    mt19937_64 rng(seed ? seed : 1);
    for(int g=0;g<G;++g){
        const Unit& U=I.units[g];
        double cap=max(1e-6,U.pmax);
        double xsum=0, xcost=0;
        for(int t=0;t<T;++t) for(const auto&sg:U.segs[t]){ xsum+=sg.cap; xcost+=sg.cost*sg.cap; }
        double full=U.un[0] + (xsum>0?xcost:0.0);
        double start=U.ycost[0];
        if(U.nk>0 && !U.kcost[0].empty()){
            double mn=BIG; for(double vv:U.kcost[0]) if(vv>=0) mn=min(mn,vv);
            if(mn<BIG/2) start+=mn;
        }
        double score;
        if(mode==0) score=(U.un[0] + xcost + start)/cap;
        else if(mode==1) score=(U.un[0] + 0.4*xcost + start)/cap;
        else score=(U.un[0] + 0.15*xcost + start)/cap;
        if(seed) score*=0.92+0.16*((double)(rng()%10000)/10000.0);
        v.push_back({score,g});
    }
    sort(v.begin(),v.end());
    vector<int> o; o.reserve(G); for(auto&q:v)o.push_back(q.second); return o;
}

static Commitment crossoverCommitment(const Instance& I,const Commitment& A,const Commitment& B,mt19937_64& rng){
    int G=I.G,T=I.T;
    Commitment C; C.u.assign(G,vector<uint8_t>(T,0)); C.y.assign(G,vector<uint8_t>(T,0)); C.z.assign(G,vector<uint8_t>(T,0));
    for(int g=0;g<G;++g){
        const auto &src=((rng()&1)?A.u[g]:B.u[g]);
        C.u[g]=src; deriveYZ(I.units[g],C.u[g],C.y[g],C.z[g]);
    }
    return C;
}

static vector<Commitment> ilsImprove(Instance& I,Commitment initial,double timeLimit,int poolSize=10,int mode=0,uint64_t seed=123456789ULL,bool networkAware=false,const vector<pair<double,Commitment>>* extraPool=nullptr){
    int T=I.T,G=I.G;
    auto t0=chrono::steady_clock::now();
    vector<pair<double,Commitment>> pool;
    vector<uint64_t> hashes;
    auto addPoolEntry=[&](double score,const Commitment& Cc){
        uint64_t h=commitmentHash(Cc);
        for(uint64_t x:hashes) if(x==h) return;
        if((int)pool.size()<poolSize){ pool.push_back({score,Cc}); hashes.push_back(h); }
        else {
            int worst=0; for(int i=1;i<(int)pool.size();++i) if(pool[i].first>pool[worst].first) worst=i;
            if(score<pool[worst].first){ pool[worst]={score,Cc}; hashes[worst]=h; }
        }
    };
    bool f0=true; double p0=BIG;
    uint64_t hinit=commitmentHash(initial);
    if(extraPool){
        for(const auto& pr:*extraPool){
            if(commitmentHash(pr.second)==hinit){ p0=pr.first; f0=true; }
            addPoolEntry(pr.first,pr.second);
        }
    }
    if(p0>=BIG/2){
        if(networkAware){ CandidateEval E0=evaluateCommitment(I,initial,8); f0=E0.ok; p0=E0.total; }
        else p0=commitmentProxyCost(I,initial,f0);
        addPoolEntry(p0,initial);
    }
    sort(pool.begin(),pool.end(),[](auto&a,auto&b){return a.first<b.first;});
    double bestP=pool[0].first; Commitment bestC=pool[0].second;
    Commitment cur=bestC; double curP=bestP;
    mt19937_64 rng(seed);
    int iter=0, sinceImp=0;
    while(chrono::duration<double>(chrono::steady_clock::now()-t0).count()<timeLimit){
        Commitment C;
        if(mode==0){
            if(sinceImp>12 && pool.size()>1){
                C=pool[rng()%pool.size()].second; perturbCommitmentRandom(I,C,rng,8+(int)(rng()%18));
            } else {
                C=bestC; perturbCommitmentRandom(I,C,rng,2+(int)(rng()%10)+(sinceImp>4?8:0));
            }
            C=coordinateOptimize(I,C,5.0,4,(uint64_t)(rng()+1));
            bool ff; double pc;
            if(networkAware){ CandidateEval EE=evaluateCommitment(I,C,8); ff=EE.ok; pc=EE.total; }
            else pc=commitmentProxyCost(I,C,ff);
            iter++;
            if(ff && pc<bestP-1e-6){ bestP=pc;bestC=C;sinceImp=0;cur=C;curP=pc;cerr<<"[ils m0 iter "<<iter<<"] "<<(networkAware?"total":"proxy")<<"="<<bestP<<" pool="<<pool.size()<<"\n"; }
            else sinceImp++;
            if(!ff) continue;
            uint64_t h=commitmentHash(C); bool dup=false; for(uint64_t x:hashes) if(x==h){dup=true;break;}
            if(dup) continue;
            if((int)pool.size()<poolSize){ pool.push_back({pc,C}); hashes.push_back(h); }
            else { int worst=0;for(int i=1;i<(int)pool.size();++i)if(pool[i].first>pool[worst].first)worst=i; if(pc<pool[worst].first){pool[worst]={pc,C};hashes[worst]=h;} }
            continue;
        }
        int choice=(int)(rng()%100);
        if(pool.size()>=2 && choice<12){
            const auto &a=pool[rng()%pool.size()].second;
            const auto &b=pool[rng()%pool.size()].second;
            C=crossoverCommitment(I,a,b,rng);
            perturbCommitment(I,C,rng,3);
        } else if(choice<45) {
            C=cur;
            perturbCommitment(I,C,rng,2+(int)(rng()%8)+(sinceImp>6?8:0));
        } else {
            const Commitment& base = (pool.size()>1 && choice<60 ? pool[rng()%pool.size()].second : bestC);
            C=base;
            int strength=2+(int)(rng()%10)+(sinceImp>4?8:0);
            perturbCommitment(I,C,rng,strength);
        }
        C=coordinateOptimize(I,C,5.0,4,(uint64_t)(rng()+1));
        bool ff; double pc;
        if(networkAware){ CandidateEval EE=evaluateCommitment(I,C,8); ff=EE.ok; pc=EE.total; }
        else pc=commitmentProxyCost(I,C,ff);
        iter++;
        if(ff && pc<bestP-1e-6){
            bestP=pc; bestC=C; sinceImp=0; cur=C; curP=pc;
            cerr<<"[ils iter "<<iter<<"] "<<(networkAware?"total":"proxy")<<"="<<bestP<<" pool="<<pool.size()<<"\n";
        } else sinceImp++;
        if(!ff) continue;
        if(pc<curP+max(2000.0,0.0015*bestP) || (rng()%100)<8){
            cur=C; curP=pc;
        }
        if(curP>bestP*1.008){ cur=bestC; curP=bestP; }
        uint64_t h=commitmentHash(C);
        bool dup=false; for(uint64_t x:hashes) if(x==h){dup=true;break;}
        if(dup) continue;
        if((int)pool.size()<poolSize){ pool.push_back({pc,C}); hashes.push_back(h); }
        else {
            int worst=0; for(int i=1;i<(int)pool.size();++i) if(pool[i].first>pool[worst].first) worst=i;
            if(pc<pool[worst].first){ pool[worst]={pc,C}; hashes[worst]=h; }
        }
    }
    cerr<<"[ils m"<<mode<<"] iters="<<iter<<" best"<<(networkAware?"Total":"Proxy")<<"="<<bestP<<"\n";
    vector<Commitment> out; out.push_back(bestC);
    for(auto &pr:pool) out.push_back(pr.second);
    return out;
}

int main(int argc,char**argv){
    ios::sync_with_stdio(false);
    if(argc<3){ cerr<<"usage: solver INPUT OUTPUT [TOOL]\n"; return 1; }
    string input=argv[1], output=argv[2];
    string mps=input+"/model.mps";
    auto tstart=chrono::steady_clock::now();
    struct timespec mono_ts; clock_gettime(CLOCK_MONOTONIC,&mono_ts);
    double mono_start=mono_ts.tv_sec+mono_ts.tv_nsec*1e-9;
    double total_budget=1200.0;
    if(const char* ev=getenv("MEB_CASE_DEADLINE")){
        double dl=atof(ev);
        if(isfinite(dl) && dl>mono_start) total_budget=dl-mono_start;
    }
    if(const char* ev=getenv("SOLVER_BUDGET")){
        double b=atof(ev);
        if(isfinite(b) && b>10.0) total_budget=min(total_budget,b);
    }
    total_budget=min(total_budget,1150.0);
    auto deadline_steady=tstart+chrono::duration_cast<chrono::steady_clock::duration>(chrono::duration<double>(total_budget));
    auto time_left=[&](){ return chrono::duration<double>(deadline_steady-chrono::steady_clock::now()).count(); };
    Model m=parseMPS(mps);
    auto tparse=chrono::steady_clock::now();
    cerr<<"[parse] rows="<<m.rn.size()<<" cols="<<m.vn.size()<<" nnz="<<m.crow.size()
        <<" sec="<<chrono::duration<double>(tparse-tstart).count()<<"\n";
    Instance I=extractInstance(m);
    if(getenv("CHECK_ROWS")){
        int NG=I.genBusList.size();
        for(int l=0;l<std::min(20,I.L);++l){
            auto &row=getBranchPtdfRow(I,l);
            double mx=0; for(int j=0;j<NG;++j){int b=I.genBusList[j]; mx=max(mx,fabs(row[b]-I.ptdf[(size_t)l*NG+j]));}
            if(mx>1e-8) cerr<<"ROWCHECK l="<<l<<" diff="<<mx<<"\n";
        }
        cerr<<"ROWCHECK done\n"; return 0;
    }
    auto textract=chrono::steady_clock::now();
    cerr<<"[extract] sec="<<chrono::duration<double>(textract-tparse).count()<<"\n";
    vector<double> dualLam,dualMu;
    double lb=computeDualLB(I,&dualLam,&dualMu);
    cerr<<"[LB] hourly_dual_no_startup_minup_network="<<lb<<"\n";
    auto tSearch0=chrono::steady_clock::now();
    vector<double> lam,mu;
    Commitment C=tuneCommitment(I,std::numeric_limits<double>::infinity(),lam,mu,nullptr,5);
    C=coordinateOptimize(I,C,200.0,10);
    Commitment bestC; CandidateEval bestE; bool haveBest=false;
    unordered_set<uint64_t> seenHashes;
    vector<pair<double,Commitment>> proxyPool, totalPool;
    auto addScorePool=[&](vector<pair<double,Commitment>>& pool,double score,const Commitment& Cc,int cap=16){
        uint64_t h=commitmentHash(Cc);
        for(const auto& pr:pool) if(commitmentHash(pr.second)==h) return;
        if((int)pool.size()<cap) pool.push_back({score,Cc});
        else {
            int worst=0; for(int i=1;i<(int)pool.size();++i) if(pool[i].first>pool[worst].first) worst=i;
            if(score<pool[worst].first) pool[worst]={score,Cc};
        }
    };
    auto consider=[&](const Commitment& Cc,const string& label,bool quiet=false)->CandidateEval{
        uint64_t h=commitmentHash(Cc);
        if(seenHashes.count(h)) return CandidateEval{};
        seenHashes.insert(h);
        CandidateEval E=evaluateCommitment(I,Cc,8);
        if(!quiet) cerr<<"[cand "<<label<<"] ok="<<E.ok<<" total="<<E.total<<" gen="<<E.D.genCost<<" shed="<<E.D.shedCost<<" ovl="<<E.D.overloadCost<<"\n";
        if(E.ok){
            addScorePool(totalPool,E.total,Cc,16);
            bool ffp; double pp=commitmentProxyCost(I,Cc,ffp);
            if(ffp) addScorePool(proxyPool,pp,Cc,16);
            if(!haveBest || E.total<bestE.total-1e-7){
                vector<double> trial=buildSolutionVector(I,E.D,Cc);
                auto Vt=validateSolution(m,trial);
                if(Vt.maxViol<1e-7 && Vt.badInt==0 && Vt.badBnd==0){
                    bestE=E; bestC=Cc; haveBest=true;
                    if(quiet) cerr<<"[best "<<label<<"] total="<<bestE.total<<"\n";
                } else {
                    cerr<<"[reject-invalid "<<label<<"] maxViol="<<Vt.maxViol<<" badRows="<<Vt.badRows<<"\n";
                }
            }
        }
        return E;
    };
    auto writeBestNow=[&](bool force)->bool{
        if(!haveBest && !force) return false;
        if(!haveBest) return false;
        vector<double> solx=buildSolutionVector(I,bestE.D,bestC);
        auto VV=validateSolution(m,solx);
        if(VV.maxViol<1e-7 && VV.badInt==0 && VV.badBnd==0){
            writeJSONAtomic(m,solx,output);
            if(getenv("WRITE_SCORE")) writeScoreAtomic(output+".score",VV.obj);
            cerr<<"[write] obj="<<fixed<<setprecision(2)<<VV.obj<<" total="<<bestE.total<<" viol="<<VV.maxViol<<"\n";
            return true;
        }
        cerr<<"[write-skip] invalid maxViol="<<VV.maxViol<<" badRows="<<VV.badRows<<"\n";
        return false;
    };
    CandidateEval E0=consider(C,"tuner0");
    if(getenv("CHECK_PROXY")){
        bool fp; double pc=commitmentProxyCost(I,C,fp);
        DispatchResult Dc=buildDispatch(I,C);
        cerr<<"[proxycheck] proxy="<<pc<<" build_gen_shed="<<(Dc.genCost+Dc.shedCost)<<" diff="<<(pc-(Dc.genCost+Dc.shedCost))<<" feat="<<Dc.feasibleBalance<<"/"<<Dc.feasibleReserve<<"\n";
    }
    bool wrote=writeBestNow(false);
    Commitment C0=C;
    // proxy seeds and cost-biased Lagrangian restarts
    bool fproxy; double p0=commitmentProxyCost(I,C0,fproxy);
    vector<pair<double,Commitment>> seeds; seeds.push_back({p0,C0});
    addScorePool(proxyPool,p0,C0,16);
    {
        DPResult ddp=runDP(I,dualLam,dualMu,true,nullptr);
        Commitment Cd{ddp.u,ddp.y,ddp.z};
        Cd=coordinateOptimize(I,Cd,200.0,10);
        bool fd; double pd=commitmentProxyCost(I,Cd,fd);
        cerr<<"[dual-seed] proxy="<<pd<<" feas="<<fd<<"\n";
        if(fd){ seeds.push_back({pd,Cd}); addScorePool(proxyPool,pd,Cd,16); }
        consider(Cd,"dual",true);
    }
    int nbias=2; if(const char* ev=getenv("BIAS_SEEDS")) nbias=atoi(ev);
    for(int s=1;s<=nbias && time_left()>35.0;++s){
        mt19937_64 brng(1000ULL+s*7919ULL);
        vector<double> bias(I.G,0.0);
        for(int g=0;g<I.G;++g){
            double r=(double)(brng()%20001)/10000.0-1.0;
            bias[g]=I.units[g].un[0]*0.15*r + ((double)(brng()%401)-200.0);
        }
        vector<double> bl,bm;
        Commitment Cb=tuneCommitment(I,std::numeric_limits<double>::infinity(),bl,bm,&bias,4);
        Cb=coordinateOptimize(I,Cb,200.0,8);
        bool ff; double pb=commitmentProxyCost(I,Cb,ff);
        if(ff){ seeds.push_back({pb,Cb}); addScorePool(proxyPool,pb,Cb,16); }
        consider(Cb,"bias"+to_string(s),true);
    }
    for(int gm=0;gm<3 && time_left()>35.0;++gm){
        Commitment Cg=buildAllOffCommitment(I);
        vector<int> ord=costOrder(I,gm==2?7777ULL:0,gm);
        Cg=coordinateOptimize(I,Cg,30.0,12,gm==2?424242ULL:0,&ord);
        bool fg; double pg=commitmentProxyCost(I,Cg,fg);
        if(fg){ seeds.push_back({pg,Cg}); addScorePool(proxyPool,pg,Cg,16); }
        consider(Cg,"greedy"+to_string(gm),true);
    }
    sort(seeds.begin(),seeds.end(),[](auto&a,auto&b){return a.first<b.first;});
    Commitment bestProxyC=seeds[0].second;
    double bestProxy=seeds[0].first;
    writeBestNow(false);
    // budgets
    double leftNow=max(0.0,time_left()-50.0);
    double budgetUnit=min(1000.0,leftNow);
    int pipeCfg=0;
    if(const char* ev=getenv("PIPE_CFG")) pipeCfg=atoi(ev);
    bool customBudgets = getenv("ILS0_SEC")||getenv("ILS_SEC")||getenv("ILS1_SEC")||getenv("SWAP_SEC");
    double ils0Total=(pipeCfg==1?0.20:0.15)*budgetUnit;
    double ils1Total=(pipeCfg==1?0.34:0.38)*budgetUnit;
    double swapSec=(pipeCfg==1?0.17:0.20)*budgetUnit;
    int swapMaxCandidates=(pipeCfg==1?420:520);
    if(const char* ev=getenv("ILS0_SEC")) ils0Total=atof(ev);
    if(const char* ev=getenv("ILS_SEC")) ils0Total=atof(ev);
    if(const char* ev=getenv("ILS1_SEC")) ils1Total=atof(ev);
    if(const char* ev=getenv("SWAP_SEC")) swapSec=atof(ev);
    int r0count=2, r1count=3;
    if(const char* ev=getenv("ILS0_RUNS")) r0count=max(1,atoi(ev));
    if(const char* ev=getenv("ILS1_RUNS")) r1count=max(1,atoi(ev));

    auto updateProxyFromPool=[&](const vector<Commitment>& pool){
        for(const auto&Cc:pool){
            bool ff; double pp=commitmentProxyCost(I,Cc,ff);
            if(ff && pp<bestProxy-1e-7){ bestProxy=pp; bestProxyC=Cc; }
            if(ff) addScorePool(proxyPool,pp,Cc,16);
        }
    };

    // ILS mode 0: random destroy/repair restarts
    if(ils0Total>0.1 && time_left()>25.0){
        double per=max(0.1,ils0Total/max(1,r0count));
        for(int r=0;r<r0count && time_left()>20.0;++r){
            Commitment start=(r==0 || r>=(int)seeds.size())?bestProxyC:seeds[r].second;
            double tl=min(per,max(0.1,time_left()-20.0));
            auto pool=ilsImprove(I,start,tl,14,0,123456789ULL+(uint64_t)r*1000003ULL,false,&proxyPool);
            updateProxyFromPool(pool);
            for(size_t j=0;j<pool.size();++j) consider(pool[j],"ils0_"+to_string(r),j>0);
            writeBestNow(false);
        }
    }
    // ILS mode 1: swap-based perturbation + crossover
    if(ils1Total>0.1 && time_left()>25.0){
        double per=max(0.1,ils1Total/max(1,r1count));
        for(int r=0;r<r1count && time_left()>20.0;++r){
            double tl=min(per,max(0.1,time_left()-20.0));
            Commitment start2=haveBest?bestC:bestProxyC;
            int mode=(r==1?0:1);
            uint64_t sd=(mode==1?987654321ULL:555555555ULL)+(uint64_t)r*1000003ULL;
            auto pool=ilsImprove(I,start2,tl,14,mode,sd,true,&totalPool);
            updateProxyFromPool(pool);
            for(size_t j=0;j<pool.size();++j) consider(pool[j],"ils1_"+to_string(r),j>0);
            writeBestNow(false);
        }
    }
    // Targeted destroy-and-repair on the most expensive committed units
    if(haveBest && time_left()>80.0){
        vector<pair<double,int>> costly;
        for(int g=0;g<I.G;++g){
            const Unit& U=I.units[g]; if(U.pmax<=1e-9 || U.initMustOn) continue;
            bool ever=false; for(int t=0;t<I.T;++t) ever|=bestC.u[g][t];
            if(!ever) continue;
            double cost=0; for(int t=0;t<I.T;++t){ if(bestC.u[g][t]) cost+=U.un[t]; if(bestC.y[g][t]) cost+=solveKAt(I,g,t,bestC.z,1); }
            double score=(cost + U.un[0]*I.T*0.2)/max(1e-6,U.pmax);
            costly.push_back({-score,g});
        }
        sort(costly.begin(),costly.end());
        int done=0;
        for(auto &pr:costly){
            if(done>=28 || time_left()<65.0) break;
            int A=pr.second;
            Commitment C2=bestC;
            vector<uint8_t> u0(I.T,0); setUSchedule(I.units[A],C2,A,u0);
            uint64_t sd=7770000ULL+(uint64_t)done*1000003ULL;
            C2=coordinateOptimize(I,C2,4.0,3,sd,nullptr,A);
            consider(C2,"drop"+to_string(A),true);
            done++;
        }
        cerr<<"[drop] tried="<<done<<" best="<<bestE.total<<" left="<<time_left()<<"\n";
        writeBestNow(false);
    }
    FastModel F=buildFast(I);
    Commitment preSwapC=haveBest?bestC:C0;
    if(pipeCfg==1 && haveBest && time_left()>100.0){
        vector<Commitment> otr;
        double oldTl=min(40.0,max(5.0,time_left()-90.0));
        pairSwapOld(I,preSwapC,F,oldTl,12,&otr);
        for(size_t k=1;k<otr.size();++k) consider(otr[k],"oldswap"+to_string(k),true);
        writeBestNow(false);
    }
    // Network-aware one-for-one swaps starting from the best full-cost solution
    if(swapSec>0.1 && haveBest && time_left()>20.0){
        auto ts0=chrono::steady_clock::now();
        double tl=min(swapSec,max(0.1,time_left()-20.0));
        vector<Commitment> traj;
        Commitment wideStart=(pipeCfg==1?preSwapC:bestC);
        pairSwapImprove(I,wideStart,F,tl,20,&traj,swapMaxCandidates);
        for(size_t k=1;k<traj.size();++k) consider(traj[k],"swap"+to_string(k),true);
        cerr<<"[times] swap="<<chrono::duration<double>(chrono::steady_clock::now()-ts0).count()<<"\n";
        writeBestNow(false);
    }
    if((!customBudgets || getenv("ALLOW_REFINE")) && haveBest){
        // Refine a few distinct elite basins before concentrating on the incumbent.
        if(getenv("USE_ELITE")){
        vector<Commitment> elitePool;
        auto addElite=[&](const Commitment& Cc){
            uint64_t h=commitmentHash(Cc);
            if(h==commitmentHash(bestC)) return;
            for(const auto& old:elitePool) if(commitmentHash(old)==h) return;
            elitePool.push_back(Cc);
        };
        for(const auto& pr:totalPool) addElite(pr.second);
        for(const auto& pr:proxyPool) addElite(pr.second);
        vector<pair<double,Commitment>> rankedElites;
        for(const auto& Cc:elitePool){
            CandidateEval Ee=evaluateCommitment(I,Cc,6);
            if(Ee.ok) rankedElites.push_back({Ee.total,Cc});
        }
        sort(rankedElites.begin(),rankedElites.end(),[](auto&a,auto&b){return a.first<b.first;});
        int eliteTried=0;
        double eliteBudget=min(72.0,max(0.0,time_left()-170.0));
        double perElite=min(18.0,eliteBudget/4.0);
        for(const auto& pr:rankedElites){
            if(eliteTried>=4 || perElite<3.0 || time_left()<=135.0) break;
            vector<Commitment> tr;
            pairSwapImprove(I,pr.second,F,perElite,2,&tr,180);
            for(size_t k=1;k<tr.size();++k) consider(tr[k],"elite"+to_string(eliteTried)+"_"+to_string(k),true);
            writeBestNow(false);
            eliteTried++;
        }
        if(eliteTried>0) cerr<<"[elite] tried="<<eliteTried<<" best="<<bestE.total<<" left="<<time_left()<<"\n";
        }
        auto runMono=[&](double tl,int passes,const string& tag){
            if(time_left()<=75.0) return;
            tl=min(tl,max(1.0,time_left()-70.0));
            vector<Commitment> tr;
            monoPair2Opt(I,bestC,F,tl,passes,120,&tr);
            for(size_t k=1;k<tr.size();++k) consider(tr[k],tag+to_string(k),true);
            writeBestNow(false);
        };
        auto runNet=[&](double tl,int passes,const string& tag,double minGap=0.0){
            if(time_left()<=75.0) return;
            if(minGap>0.0){
                bool ff; double pp=commitmentProxyCost(I,bestC,ff);
                if(bestE.total-pp<=minGap) return;
            }
            tl=min(tl,max(1.0,time_left()-70.0));
            vector<Commitment> tr;
            netSingleImprove(I,bestC,tl,passes,2,500,&tr);
            for(size_t k=1;k<tr.size();++k) consider(tr[k],tag+to_string(k),true);
            writeBestNow(false);
        };
        auto runSwap=[&](double tl,int passes,const string& tag){
            if(time_left()<=75.0) return;
            tl=min(tl,max(1.0,time_left()-70.0));
            vector<Commitment> tr;
            pairSwapImprove(I,bestC,F,tl,passes,&tr,360);
            for(size_t k=1;k<tr.size();++k) consider(tr[k],tag+to_string(k),true);
            writeBestNow(false);
        };
        runMono(min(90.0,max(10.0,time_left()-80.0)),6,"mono0_");
        runNet(min(80.0,max(10.0,time_left()-80.0)),3,"net0_",800.0);
        int refIter=0;
        while(time_left()>95.0 && refIter<12){
            int mode=(refIter%2==0?1:0);
            uint64_t sd=(mode==1?314159265ULL:271828182ULL)+(uint64_t)refIter*1000003ULL;
            double tl=min(38.0,max(2.0,time_left()-70.0));
            auto pool=ilsImprove(I,bestC,tl,14,mode,sd,true,&totalPool);
            updateProxyFromPool(pool);
            for(size_t j=0;j<pool.size();++j) consider(pool[j],"ref"+to_string(refIter),j>0);
            writeBestNow(false);
            runSwap(min(30.0,max(5.0,time_left()-75.0)),6,"refswap_"+to_string(refIter)+"_");
            runMono(min(28.0,max(5.0,time_left()-75.0)),3,"refmono_"+to_string(refIter)+"_");
            runNet(min(32.0,max(5.0,time_left()-75.0)),2,"refnet_"+to_string(refIter)+"_",200.0);
            refIter++;
        }
    }
    if(!haveBest){ // last resort fallback (should be unreachable)
        bestC=C0; bestE=E0; haveBest=bestE.ok;
    }
    C=bestC; DispatchResult D=bestE.D;
    cerr<<"[selected] total="<<bestE.total<<" gen="<<D.genCost<<" shed="<<D.shedCost<<" ovl="<<D.overloadCost<<"\n";
    cerr<<"[times] search="<<chrono::duration<double>(chrono::steady_clock::now()-tSearch0).count()<<" left="<<time_left()<<"\n";
    vector<double> sol=buildSolutionVector(I,D,C);
    auto V=validateSolution(m,sol);
    if(getenv("SOLVER_DEBUG")){
        for(int t=0;t<I.T;++t){
            double Dem=-accumulate(I.baseInj[t].begin(),I.baseInj[t].end(),0.0);
            double pmin=0,pmx=0,pcur=0,res=0,shed=0; int non=0;
            for(int g=0;g<I.G;++g){
                const Unit& U=I.units[g];
                if(C.u[g][t]){ pmin+=U.pbase; pcur+=D.p[g][t]; res+=D.r[g][t]; non++; }
                if(C.u[g][t]&&!C.y[g][t]) pmx+=U.pbase+unitHeadroom(U,t,I.T);
            }
            for(int b=0;b<I.B;++b) shed+=D.d[t][b];
            double oc=0; int nb=0; for(int l=0;l<I.L;++l){ if(D.o[t][l]>1e-6)nb++; oc+=I.M->obj[I.ovid[t][l]]*D.o[t][l]; }
            cerr<<"[hour "<<setw(2)<<t<<"] o="<<oc<<" nob="<<nb<<" D="<<setw(9)<<fixed<<setprecision(2)<<Dem<<" pmin="<<pmin<<" p="<<pcur<<" max="<<pmx<<" res="<<res<<" req="<<I.rreq[t]<<" shed="<<shed<<" non="<<non<<"\n";
        }
        int starts=0,stops=0; vector<pair<int,int>> su;
        for(int g=0;g<I.G;++g){int ns=0;for(int t=0;t<I.T;++t){starts+=C.y[g][t];stops+=C.z[g][t];ns+=C.y[g][t];} if(ns)su.push_back({ns,g});}
        sort(su.rbegin(),su.rend());
        double approxSu=0;
        for(int g=0;g<I.G;++g){const Unit&U=I.units[g];for(int t=0;t<I.T;++t) if(C.y[g][t]){
            int d=I.T+1; for(int s=t-1;s>=0;--s) if(C.z[g][s]){d=t-s;break;}
            approxSu+=U.kcost[t][min(d,I.T+1)]+U.ycost[t];
        }}
        cerr<<"[commit] starts="<<starts<<" stops="<<stops<<" un="<<D.unCost<<" su="<<D.suCost<<" approxSu="<<approxSu<<" x="<<D.xCost<<"\n";
        for(int q=0;q<(int)su.size()&&q<15;++q){int g=su[q].second;const Unit&U=I.units[g];cerr<<"  cyc g="<<g<<" starts="<<su[q].first<<" p="<<U.pbase<<".."<<U.pmax<<" ramp="<<U.ru<<" pstop="<<U.pstop<<" un="<<U.un[0]<<" nk="<<U.nk<<"\n";}
        {
          vector<tuple<double,double,int>> sr;
          for(int g=0;g<I.G;++g){const Unit&U=I.units[g]; if(U.pbase>1e-9) sr.push_back({U.un[0]/U.pbase,U.pbase,g});}
          sort(sr.begin(),sr.end());
          double cum=0; int n=0; cerr<<"[supply]";
          for(auto [r,pb,g]:sr){ cum+=pb; n++; if(n<=30 || n%25==0) cerr<<" "<<n<<":g"<<g<<"@"<<fixed<<setprecision(1)<<r<<"/"<<pb; }
          cerr<<" |n="<<n<<" cum="<<cum<<"\n";
        }
        { int shutok=0, active=0, flex=0; double shutcap=0;
          for(int g=0;g<I.G;++g){const Unit&U=I.units[g]; if(U.pbase>1e-9||U.pmax>1e-9){active++; if(U.pmax>U.pbase+1e-9)flex++;} if(U.pbase>1e-9 && U.pstop>=U.pbase-1e-7){shutok++; shutcap+=U.pmax;} }
          cerr<<"[units] active="<<active<<" flex="<<flex<<" shutok="<<shutok<<" shutcap="<<shutcap<<"\n";
          int shown=0; for(int g=0;g<I.G&&shown<30;++g){const Unit&U=I.units[g]; if(U.pbase>1e-9&&U.pstop>=U.pbase-1e-7){cerr<<"  shut g="<<g<<" p="<<U.pbase<<".."<<U.pmax<<" ru="<<U.ru<<" un="<<U.un[0]<<" ratio="<<U.un[0]/U.pbase<<"\n";shown++;}}
        }
    }
    printViolations(m,sol,30);
    cerr<<"[baseline] obj="<<V.obj<<" gen="<<D.genCost<<" shed="<<D.shedCost<<" ovl="<<D.overloadCost
        <<" maxViol="<<V.maxViol<<" badRows="<<V.badRows<<" badInt="<<V.badInt<<" badBnd="<<V.badBnd
        <<" bal="<<D.feasibleBalance<<" res="<<D.feasibleReserve<<" ramp="<<D.feasibleRamp
        <<" worst="<<V.worst<<"\n";
    if(V.maxViol<1e-7 && V.badInt==0 && V.badBnd==0){
        writeJSONAtomic(m,sol,output);
        if(getenv("WRITE_SCORE")) writeScoreAtomic(output+".score",V.obj);
    } else {
        cerr<<"[final-write-skipped] invalid solution retained previous output\n";
    }
    auto tend=chrono::steady_clock::now();
    cerr<<"[done] sec="<<chrono::duration<double>(tend-tstart).count()<<"\n";
    return 0;
}
