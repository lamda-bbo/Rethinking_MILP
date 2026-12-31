#pragma once
#include "master.h"
#include <immintrin.h>

// A collection of prices for a one-period relaxation. The value is the
// maximum over the supporting affine functions. Startup costs and ramp
// envelopes are added for the chosen commitment.
constexpr int Kp=96;
struct alignas(64) Costs {
    float x[Kp];
    void add(const Costs &a,float s=1){for(int k=0;k<Kp;k++)x[k]+=a.x[k]*s;}
    float high()const{
        __m256 v=_mm256_load_ps(x);
        for(int k=8;k<Kp;k+=8)v=_mm256_max_ps(v,_mm256_load_ps(x+k));
        __m128 a=_mm_max_ps(_mm256_castps256_ps128(v),_mm256_extractf128_ps(v,1));
        a=_mm_max_ps(a,_mm_movehl_ps(a,a));a=_mm_max_ss(a,_mm_shuffle_ps(a,a,1));
        return _mm_cvtss_f32(a);
    }
    float with(const Costs &other)const{
        Costs z;
        for(int k=0;k<Kp;k++)z.x[k]=x[k]+other.x[k];
        return z.high();
    }
    float with(const Costs &other,float s)const{
        Costs z;
        for(int k=0;k<Kp;k++)z.x[k]=x[k]+other.x[k]*s;
        return z.high();
    }
};
struct Scenario {
    Zones<double> e{};
    double r=0;
};
double support(const Zones<double> &p){
    double mx=0;
    for(auto &w:gridPrice.points){
        double x=0;
        for(int z=1;z<Z;z++)x+=(p[z]-p[0])*w[z];
        mx=max(mx,x);
    }
    return mx;
}

// Find the storage multipliers using the conjugate of the inventory
// problem. They price the energy used by the one-period relaxations.
Curve inventory(int z,const Prices &p){
    auto &b=bat[z];
    double v[2*T];
    for(int t=0;t<T;t++){
        v[2*t]=(p[z][t]+b.cch+p[DN][t])/b.ch;
        v[2*t+1]=(p[z][t]-b.cdis-p[UP][t])/b.dis;
    }
    sort(v,v+2*T);
    double a[2*T]{},d[2*T];
    int back[T][2*T];
    for(int t=0;t<T;t++){
        for(int i=0;i<2*T;i++){
            d[i]=a[i];back[t][i]=i;
            if(t)for(int j=0;j<2*T;j++){
                double q=a[j]+b.E*max(0.,v[i]-v[j])+1.e-7*abs(v[j]-v[i]);
                if(q<d[i]){d[i]=q;back[t][i]=j;}
            }
            d[i]+=b.cap*(max(0.,v[i]*b.ch-p[z][t]-b.cch-p[DN][t])+max(0.,p[z][t]-b.cdis-p[UP][t]-v[i]*b.dis));
            if(t==0)d[i]+=b.E0*v[i];
            if(t==T-1)d[i]-=b.Eend*v[i];
        }
        copy(d,d+2*T,a);
    }
    int k=min_element(a,a+2*T)-a;Curve ret;
    for(int t=T-1;t>=0;t--){ret[t]=v[k];k=back[t][k];}
    return ret;
}
struct Screening {
    using StateCosts=array<Costs,5>;
    vector<Series<StateCosts>> thermal;
    Series<Costs> base{};
    Zones<Series<Costs>> jobPrice{};
    Zones<Curve> storage;
    array<array<Scenario,Kp>,T> list;

    void prepare(Master &m){
        thermal.resize(G);
        auto &p=m.center;
        for(int z=0;z<Z;z++)storage[z]=inventory(z,p);
        for(int t=0;t<T;t++){
            vector<Scenario> v;
            Scenario main;
            for(int z=0;z<Z;z++)main.e[z]=p[z][t];
            main.r=p[UP][t];v.push_back(main);
            auto flat=[&](double x,double y=0.){
                Scenario c;c.e.fill(x);c.r=y;v.push_back(c);
            };
            for(double f:{0.,6.8,7.3,7.8,8.05,8.3,9.57,9.79,10.,10.22,10.44,10.72,10.96,11.21,11.45,11.7,12.3,13.,15.,17.,19.,23.})flat(f);
            for(double f:{9.8,10.2,10.7,11.2,11.7,12.,13.,14.,16.,18.}){
                for(double h:{8.,10.,11.,11.6})if(f>h+.15)flat(f,f-h);
            }
            flat(100,80);flat(80,0);flat(11,90);
            for(int z=0;z<Z;z++){
                for(double f:{8.,12.,14.,18.,80.}){
                    auto s=main;s.e[z]=f;v.push_back(s);
                }
            }
            for(int mask=1;mask<(1<<Z)-1;mask++)if(__builtin_popcount(mask)>=2&&__builtin_popcount(mask)<=3){
                auto s=main;
                for(int z=0;z<Z;z++)if(mask>>z&1)s.e[z]=80.;
                v.push_back(s);
            }
            for(int k=0;v.size()<Kp;k++){
                auto s=main;
                double f=.35*(1+k/4)*(k%2?1:-1);
                for(double &x:s.e)x+=f;
                if(k%4>=2)s.r=max(0.,s.r+f);
                v.push_back(s);
            }
            for(int k=0;k<Kp;k++)list[t][k]=v[k];
        }
        build();
    }
    void build(){
        for(int t=0;t<T;t++)for(int k=0;k<Kp;k++)one(t,k);
    }
    // At fixed prices, the dual function separates into the network
    // support function, battery values, and one term per unit and
    // permitted ramp distance. The four-way minimum evaluates every
    // possible breakpoint of the offer with upward reserve.
    void one(int t,int k){
        auto &w=list[t][k];
        double v=grid.up[t]*w.r-support(w.e);
        for(int z=0;z<Z;z++){
            auto &b=bat[z];
            double e=w.e[z],s=storage[z][t];
            v+=grid.load[z][t]*e;
            v-=b.cap*(w.r+max({0.,e-w.r-b.cdis-s*b.dis,s*b.ch-e-b.cch}));
            jobPrice[z][t].x[k]=e+.08*w.r;
        }
        for(auto &h:hyd)v-=h.maxpg[t]*w.e[h.z];
        base[t].x[k]=v;
        for(int i=0;i<G;i++){
            auto &g=gen[i];
            for(int d=0;d<=4;d++){
                double lo=g.lo,hi=min(g.hi,g.lo+d*g.ramp);
                if(g.init){
                    hi=min(hi,g.prev+g.ramp*(t+1));lo=max(lo,g.prev-g.ramp*(t+1));
                }
                {
                    double mn=Inf;
                    for(double x:{lo,hi,g.kink,g.hi-g.res}){
                        if(x<lo-1.e-7||x>hi+1.e-7)continue;
                        double a=g.cost(x)-w.e[g.z]*x;
                        if(d)a-=w.r*min(g.res,g.hi-x);
                        mn=min(mn,a);
                    }
                    thermal[i][t][d].x[k]=mn;
                }
            }
        }
    }
};
struct FastPlan {
    const Screening *weights;
    Plan p;
    Series<Costs> sum;
    double trans=0;
    double damping=1;
    void unit(int i,double sign){
        auto &u=p.on[i];auto &g=gen[i];const auto &a=weights->thermal[i];
        int s=0,last=-1000;
        while(s<T){
            if(!u[s]){s++;continue;}
            int e=s;
            while(e+1<T&&u[e+1])e++;
            bool start=s>0||!g.init;
            if(start)trans+=sign*g.st[s-last<=g.window];
            if(e<T-1)trans+=sign*g.stop;
            for(int t=s;t<=e;t++){
                int d=min(start?t-s:4,e<T-1?e-t:4);
                sum[t].add(a[t][min(d,4)],sign);
            }
            last=e;s=e+1;
        }
    }
    void batch(int i,double sign){
        auto &b=job[i];int s=p.start[i];
        for(int t=0;t<b.len;t++)sum[s+t].add(weights->jobPrice[b.z][s+t],b.power[t]*sign);
    }
    void set(const Screening &ctx,const Plan& init){
        p=init;sum=ctx.base;weights=&ctx;trans=0;
        for(int i=0;i<G;i++)unit(i,1);
        for(int i=0;i<J;i++)batch(i,1);
    }
    double val()const{
        double q=trans;
        for(auto &v:sum)q+=v.high();
        return q;
    }
    double noise(double scale){return scale==0?0:scale*log(-log(max(1.e-10,rand01())));}
    // Best response including the two-sided ramp envelope. Allowed on
    // intervals have a running cost with at most four corrections at shutdown.
    bool optUnit(int i,double temp=0){
        auto &g=gen[i];auto &u=p.on[i];
        auto old=u;
        unit(i,-1);
        double f[T][5];
        for(int t=0;t<T;t++){
            double base=sum[t].high();
            for(int d=0;d<=4;d++){
                auto &q=weights->thermal[i][t][d];
                f[t][d]=(sum[t].with(q)-base)*damping+(1.-damping)*q.x[0];
            }
        }
        double cost[T];int begin[T],prev[T];
        fill(cost,cost+T,Inf);
        double endValue=g.init?Inf:noise(temp);int end=-1;
        for(int s=0;s<T;s++){
            if(g.fixed[s]==0)continue;
            bool start=s||!g.init;
            int prior=-1;
            double c=g.init?(s?Inf:0.):g.st[0];
            if(start){
                for(int j=0;j<s-g.mindown;j++){
                    double v=cost[j]+g.st[s-j<=g.window];
                    if(v<c){prior=j;c=v;}
                }
            }
            if(c>Inf/2)continue;
            prev[s]=prior;
            if(start)c+=noise(temp*.65);
            double a=0;
            for(int e=s;e<T;e++){
                if(g.fixed[e]==0)break;
                int d=start?min(4,e-s):4;
                a+=f[e][d];
                if(e==T-1){
                    double v=c+a+noise(temp*.45);
                    if(v<endValue){endValue=v;end=e;begin[e]=s;}
                }else if((!start||e-s+1>=g.minup)&&(!g.init||e>=1)){
                    double v=c+a+g.stop;
                    for(int r=0;r<4&&r<=e-s;r++){
                        int k=start?min(4,e-s-r):4;
                        if(r<k)v+=f[e-r][r]-f[e-r][k];
                    }
                    if(v<cost[e]){cost[e]=v;begin[e]=s;}
                }
            }
        }
        for(int e=0;e<T-1;e++)if(cost[e]<Inf/2){
            double v=cost[e]+noise(temp*.65);
            if(v<endValue){endValue=v;end=e;}
        }
        u.fill(0);
        while(end>=0){
            int s=begin[end];
            for(int t=s;t<=end;t++)u[t]=1;
            end=prev[s];
        }
        unit(i,1);return u!=old;
    }
    bool optLine(int z,double temp=0){
        auto &ids=jobs[z].id;
        for(int i:ids)batch(i,-1);
        const auto &price=weights->jobPrice[z];
        double base[T];for(int t=0;t<T;t++)base[t]=sum[t].high();
        double delta[4][T];
        for(int j=0;j<4;j++){
            auto &b=job[ids[j]];
            for(int s=b.first;s<=b.last;s++)delta[j][s]=noise(temp);
            for(int k=0;k<b.len;k+=4){
                double c[T+1]={};
                for(int t=b.first+k;t<b.last+k+4;t++)
                    c[t+1]=c[t]+(sum[t].with(price[t],b.power[k])-base[t])*damping+(1.-damping)*price[t].x[0]*b.power[k];
                for(int s=b.first;s<=b.last;s++)delta[j][s]+=c[s+k+4]-c[s+k];
            }
        }
        struct Node {double cost;int j;};
        Node d[16][T+1];
        for(auto &q:d[0])q={0,-1};
        for(int mask=1;mask<16;mask++){
            for(auto &q:d[mask])q={Inf,-1};
            for(int j=0;j<4;j++)if((mask>>j)&1){
                auto &b=job[ids[j]];
                auto &a=d[mask^(1<<j)];
                for(int s=b.first;s<=b.last;s++){
                    double x=delta[j][s]+a[s].cost;
                    if(x<d[mask][s+b.len].cost)d[mask][s+b.len]={x,j};
                }
            }
            for(int t=1;t<=T;t++)if(d[mask][t-1].cost<d[mask][t].cost)d[mask][t]={d[mask][t-1].cost,-1};
        }
        bool changed=false;
        for(int mask=15,t=T;mask;){
            int j=d[mask][t].j;
            if(j<0){t--;continue;}
            int i=ids[j];t-=job[i].len;
            changed|=p.start[i]!=t;
            p.start[i]=t;
            mask^=1<<j;
        }
        for(int i:ids)batch(i,1);
        return changed;
    }
    int sweep(double temp=0,int level=0,int frozen=-1){
        int change=0;
        vector<int> cand;
        for(int i=0;i<G;i++){
            if(frozen==i)continue;
            if(frozen==-2&&gen[i].hi>500)continue;
            if(level>0&&gen[i].minup==24&&irand(12)>0)continue;
            if(level>0&&gen[i].minup==4&&irand(8)>0&&!count(p.on[i].begin(),p.on[i].end(),1))continue;
            cand.push_back(i);
        }
        for(int z=0;z<Z;z++)if(G+z!=frozen)cand.push_back(z+G);
        shuffle(cand.begin(),cand.end(),rng);
        for(int i:cand)if(i>=G)change+=optLine(i-G,temp);
        else change+=optUnit(i,temp);
        return change;
    }
};
