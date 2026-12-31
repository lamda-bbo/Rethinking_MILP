#pragma once
#include "model.h"
#include <bitset>

using Prices=array<Curve,Z+2>;
constexpr int UP=Z, DN=Z+1;
struct Pattern {
    array<Curve,3> a{};
    double cost=0;
    Bits on{};
    array<int,4> start{};
    double rc(int z,const Prices& p)const{
        double v=0;
        for(int t=0;t<T;t++)v+=a[0][t]*p[z][t]+a[1][t]*p[UP][t]+a[2][t]*p[DN][t];
        return cost-v;
    }
};

// Exact pricing on a thermal unit. Under fixed commitment every extreme
// optimal dispatch can be chosen at a cost/reserve breakpoint or bound
// translated by an integral number of ramps (including initial power).
struct UnitOracle{
    static constexpr int K=32;
    int i,n;
    double pw[K],fuel[K],up[K],dn[K];
    int left[K],right[K];
    void init(int i_){
        i=i_;auto &g=gen[i];
        vector<double> b;
        for(double x:{g.lo,g.lo+g.res,g.kink,g.hi-g.res,g.hi,g.prev}){
            if(x<g.lo-1e-7)continue;
            for(int j=-6;j<=6;j++){
                double v=x+j*g.ramp;
                if(v>=g.lo-1e-8&&v<=g.hi+1e-8)b.push_back(clamp(v,g.lo,g.hi));
            }
        }
        sort(b.begin(),b.end());
        n=0;
        for(double x:b)if(!n||x>pw[n-1]+1e-8)pw[n++]=x;
        assert(n<=K);
        for(int k=0;k<n;k++){
            fuel[k]=g.cost(pw[k]);up[k]=min(g.res,g.hi-pw[k]);dn[k]=min(g.res,pw[k]-g.lo);
            int l=k,r=k;
            while(l>0&&pw[l-1]>=pw[k]-g.ramp-1.e-8)l--;
            while(r+1<n&&pw[r+1]<=pw[k]+g.ramp+1.e-8)r++;
            left[k]=l;right[k]=r;
        }
    }
    struct Table{
        double val[T][K],start[T];
    };
    void fillTable(Table &a,const Prices& p)const{
        auto &g=gen[i];
        for(int t=0;t<T;t++){
            a.start[t]=p[UP][t]*g.res;
            for(int k=0;k<n;k++)
                a.val[t][k]=fuel[k]-pw[k]*p[g.z][t]-up[k]*p[UP][t]-dn[k]*p[DN][t];
        }
    }
    // Minimize cost for a fixed commitment trajectory, reconstruct dispatch.
    double dispatch(const Table& a, Pattern &q)const{
        auto &g=gen[i];
        q.cost=0;
        double sum=0;
        int t=0,last=-1000;
        int pred[T][K];
        double val[2][K];
        for(auto &r:q.a)r.fill(0);
        while(t<T){
            if(!q.on[t]){t++;continue;}
            int s=t,best=0;
            bool start=t>0||!g.init;
            if(start){
                double c=g.st[s-last<=g.window];
                q.cost+=c;sum+=c+a.start[s];
            }
            for(int k=0;k<n;k++)
                val[t&1][k]=(start?k==0:abs(pw[k]-g.prev)<g.ramp+1e-7)?a.val[t][k]:Inf;
            if(!start)for(int k=1;k<n;k++)if(val[t&1][k]<val[t&1][best])best=k;
            for(++t;t<T&&q.on[t];t++){
                int opt=best;best=0;
                auto &f=val[t&1];auto &h=val[1-(t&1)];
                for(int k=0;k<n;k++){
                    int j=clamp(opt,left[k],right[k]);pred[t][k]=j;
                    f[k]=h[j]+a.val[t][k];if(f[k]<f[best])best=k;
                }
            }
            last=t-1;
            if(t<T){sum+=g.stop+a.start[last];q.cost+=g.stop;best=0;}
            sum+=val[last&1][best];
            for(int h=last;h>=s;h--){
                q.a[0][h]=pw[best];
                q.a[1][h]=((h==s&&start)||(h==last&&t<T))?0:up[best];
                q.a[2][h]=dn[best];q.cost+=fuel[best];
                if(h>s)best=pred[h][best];
            }
        }
        return sum;
    }

    // Keep one convex cost profile for each possible age below minimum up
    // time. Beyond that point ages can be merged, retaining start indices.
    double choose(const Table &a,Bits &out,const int *fixed=nullptr)const{
        const auto &g=gen[i];
        const int U=g.minup,D=g.mindown;
        if(!fixed)fixed=g.fixed.data();
        struct Profile{double f[K];int best;};
        Profile young[T];
        double old[2][K];int tag[2][K];
        int prev[T],start[T];
        double stopped[T];
        int force=-1,first=0;
        bool mature=false;
        double optimum=Inf;
        int terminal=-1,ls=-1;
        for(int t=0;t<T;t++){
            int r=t&1;
            auto &o=old[r];auto &id=tag[r];
            double startCost=(!g.init&&force<0)?g.st[0]:Inf;
            int e=-1;
            bool canStart=fixed[t]!=0&&(t>0||!g.init);
            if(canStart){
                for(int k=max(0,force);k<t-D;k++){
                    double v=stopped[k]+g.st[t-k<=g.window];
                    if(v<startCost){startCost=v;e=k;}
                }
            }
            prev[t]=e;
            if(fixed[t]==1)force=t;
            stopped[t]=Inf;
            if(fixed[t]==0){mature=false;first=t+1;continue;}
            if(t==0&&g.init){
                mature=true;
                for(int k=0;k<n;k++){
                    o[k]=abs(pw[k]-g.prev)<g.ramp+1.e-7?a.val[0][k]:Inf;id[k]=0;
                }
                first=1;
            }else if(mature){
                auto &f=old[1-r];
                int j=0,h=-1;
                for(int k=0;k<n;k++){
                    if(j<left[k]){j=left[k];h=j;}
                    while(h<right[k]){++h;if(f[h]<f[j])j=h;}
                    o[k]=f[j]+a.val[t][k];id[k]=tag[1-r][j];
                }
            }
            for(int s=max(first,t-U+1);s<=t;s++){
                auto &y=young[s];
                auto &f=y.f;
                if(s==t){
                    f[0]=startCost+a.start[t]+a.val[t][0];y.best=0;
                    for(int k=1;k<n;k++)f[k]=Inf;
                }else if(y.best>=0){
                    int j=y.best,b=0;
                    double tmp[K];
                    for(int k=0;k<n;k++){
                        tmp[k]=f[clamp(j,left[k],right[k])]+a.val[t][k];
                        if(tmp[k]<tmp[b])b=k;
                    }
                    y.best=b;
                    memcpy(f,tmp,n*sizeof(double));
                }
                if(y.best<0)continue;
                if(t-s+1==U||t==T-1){
                    for(int k=0;k<n;k++)if(!mature||f[k]<o[k]){o[k]=f[k];id[k]=s;}
                    mature=true;
                }else if(mature&&o[y.best]<=f[y.best]){
                    bool dom=true;
                    for(int k=0;k<n;k++)if(f[k]<o[k]){dom=false;break;}
                    if(dom)y.best=-1;
                }
            }
            if(mature){
                stopped[t]=o[0]+g.stop+a.start[t];start[t]=id[0];
                if(t==T-1){
                    for(int k=0;k<n;k++)if(o[k]<optimum){optimum=o[k];ls=id[k];}
                    terminal=T-1;
                }
            }
        }
        if(!g.init&&force<0&&optimum>0){optimum=0;terminal=-1;}
        for(int e=max(0,force);e<T-1;e++)if(stopped[e]<optimum){
            optimum=stopped[e];terminal=e;ls=start[e];
        }
        out.fill(0);
        if(optimum>Inf/2)return Inf;
        while(terminal>=0){
            for(int k=ls;k<=terminal;k++)out[k]=1;
            terminal=prev[ls];
            if(terminal>=0)ls=start[terminal];
        }
        return optimum;
    }

    double price(const Prices& p,Pattern &q,const int *fixed=nullptr)const{
        Table a;
        fillTable(a,p);
        double opt=choose(a,q.on,fixed);
        if(opt>Inf/2)return Inf;
        double v=dispatch(a,q);
        assert(abs(v-opt)<1.e-3&&abs(v-q.rc(gen[i].z,p))<1.e-3);
        return v;
    }
} oracle[G];

struct JobOracle {
    int z,id[4];
    void init(int z_){
        z=z_;int n=0;
        for(int i=0;i<J;i++)if(job[i].z==z)id[n++]=i;
        assert(n==4);
    }
    void get(Pattern &q)const{
        for(auto &a:q.a)a.fill(0);
        for(int k=0;k<4;k++){
            auto &b=job[id[k]];int t=q.start[k];
            for(int j=0;j<b.len;j++){
                q.a[0][t+j]=-b.power[j];q.a[1][t+j]=-b.up[j];q.a[2][t+j]=-b.dn[j];
            }
        }
        q.cost=0;
    }
    double price(const Prices& p,Pattern &q)const{
        double val[16][T+1];int back[16][T+1];double cost[4][T];
        for(int i=0;i<4;i++){
            auto &b=job[id[i]];
            for(int t=b.first;t<=b.last;t++){
                double v=0;
                for(int k=0;k<b.len;k++){
                    v+=b.power[k]*p[z][t+k]+b.up[k]*p[UP][t+k]+b.dn[k]*p[DN][t+k];
                }
                cost[i][t]=v;
            }
        }
        fill(val[0],val[0]+T+1,0.);
        for(int m=1;m<16;m++){
            val[m][0]=Inf;
            for(int t=1;t<=T;t++){
                double f=val[m][t-1];int a=-1;
                for(int i=0;i<4;i++)if((m>>i)&1){
                    auto &b=job[id[i]];int x=t-b.len;
                    if(x>=b.first&&x<=b.last){
                        double v=val[m^(1<<i)][x]+cost[i][x];
                        if(v<f){a=i;f=v;}
                    }
                }
                val[m][t]=f;back[m][t]=a;
            }
        }
        for(int m=15,t=T;m;){
            int i=back[m][t];if(i<0){t--;continue;}
            q.start[i]=t-=job[id[i]].len;m^=1<<i;
        }
        get(q);
        return val[15][T];
    }
} jobs[Z];

// Convex incremental energy costs in the relaxed storage problem. At each
// step merge the two marginal segments, then clip to the storage bounds.
double batteryPrice(int z,const Prices& p,Pattern &q){
    auto &b=bat[z];
    struct Item{double price,n;int k;};
    Item a[2*T+1];
    double take[2*T]{};
    int n=0;
    auto add=[&](Item v){
        int i=n++;
        while(i&&a[i-1].price>v.price){a[i]=a[i-1];i--;}
        a[i]=v;
    };
    double lo=b.E0,hi=lo;
    for(int t=0;t<T;t++){
        add({(b.cch+p[z][t]+p[DN][t])/b.ch,b.cap*b.ch,2*t});
        add({(p[z][t]-b.cdis-p[UP][t])/b.dis,b.cap*b.dis,2*t+1});
        lo-=b.dis*b.cap;hi+=b.ch*b.cap;
        double lower=(t==T-1?b.Eend:0.);
        while(n&&(lo<lower-1.e-10||(t==T-1&&a[0].price<0&&lo<b.E-1.e-9))){
            double v=t==T-1&&a[0].price<0&&lo<b.E-1.e-9?min(a[0].n,b.E-lo):min(a[0].n,lower-lo);
            lo+=v;take[a[0].k]+=v;a[0].n-=v;
            if(a[0].n<1e-10){--n;memmove(a,a+1,n*sizeof(Item));}
        }
        while(n&&hi>b.E+1.e-10){
            double v=min(a[n-1].n,hi-b.E);
            hi-=v;a[n-1].n-=v;
            if(a[n-1].n<1e-10)n--;
        }
    }
    q.cost=0;
    for(int t=0;t<T;t++){
        double c=take[2*t]/b.ch,d=b.cap-take[2*t+1]/b.dis;
        q.cost+=b.cch*c+b.cdis*d;
        q.a[0][t]=d-c;q.a[1][t]=b.cap-d;q.a[2][t]=b.cap-c;
    }
    return q.rc(z,p);
}

// Vertices of the admissible net-injection polytope under line outages.
// Start at the angle box and successively intersect with security limits.
struct GridOracle{
    vector<Zones<double>> points;
    static double dot(const Zones<double>& a,const Zones<double>& b){
        double x=0;
        for(int i=1;i<Z;i++)x+=a[i]*b[i];
        return x;
    }
    void init(){
        using Mask=bitset<200>;
        struct Vertex{ Zones<double> x;Mask active;double gap; };
        vector<Vertex> v;
        vector<NetworkRow> rows;
        for(int z=1;z<Z;z++)for(int sign:{1,-1}){
            NetworkRow r{{},3.141592653589793*grid.scale};r.a[z]=sign;rows.push_back(r);
        }
        for(int mask=0;mask<(1<<(Z-1));mask++){
            Vertex q{};
            for(int z=1;z<Z;z++){
                int h=(mask>>(z-1))&1;
                q.active.set(2*(z-1)+h);
                q.x[z]=(1-2*h)*3.141592653589793*grid.scale;
            }
            v.push_back(q);
        }
        auto adjacent=[&](Mask mask){
            if(mask.count()<Z-2)return false;
            Zones<double> mat[Z];
            int k=0;
            for(int i=0;i<int(rows.size());i++)if(mask[i]){
                auto a=rows[i].a;
                for(int j=0;j<k;j++){
                    double c=dot(a,mat[j]);
                    for(int z=1;z<Z;z++)a[z]-=c*mat[j][z];
                }
                double d=dot(a,a);
                if(d>1.e-12){
                    d=1/sqrt(d);for(int z=1;z<Z;z++)mat[k][z]=a[z]*d;
                    if(++k==Z-2)return true;
                }
            }
            return false;
        };
        const double eps=1.e-6;
        for(auto r:grid.limits)for(int s=0;s<2;s++){
            if(s)for(double &x:r.a)x=-x;
            vector<Vertex> nv;
            int h=rows.size();
            for(auto &p:v){
                p.gap=dot(p.x,r.a)-r.b;
                if(abs(p.gap)<eps)p.active.set(h);
                if(p.gap<eps)nv.push_back(p);
            }
            if(nv.size()<v.size()){
                for(auto &p:v)if(p.gap>eps)for(auto &q:v)if(q.gap< -eps){
                    Mask common=p.active&q.active;
                    if(!adjacent(common))continue;
                    Vertex a{};
                    a.active=common;a.active.set(h);
                    double k=p.gap/(p.gap-q.gap);
                    for(int z=1;z<Z;z++)a.x[z]=p.x[z]+k*(q.x[z]-p.x[z]);
                    nv.push_back(a);
                }
                v.swap(nv);
            }
            rows.push_back(r);
        }
        for(auto &p:v){
            Zones<double> a{};
            for(int l=0;l<L;l++){
                double f=dot(p.x,grid.flow[l]);
                for(int z=0;z<Z;z++)a[z]+=f*mps.coef("zone_balance"+ix(z,0),"flow"+ix(l,0));
            }
            points.push_back(a);
        }
    }
} gridPrice;

void initPricing(){
    for(int i=0;i<G;i++)oracle[i].init(i);
    for(int z=0;z<Z;z++)jobs[z].init(z);
    gridPrice.init();
}
