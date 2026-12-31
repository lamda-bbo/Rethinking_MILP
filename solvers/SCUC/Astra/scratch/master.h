#pragma once
#include "pricing.h"
struct Face {
    Zones<double> n{};
    double b;
    double dot(const Zones<double>& x)const{
        double d=0;
        for(int z=0;z<Z;z++)d+=n[z]*x[z];
        return d;
    }
};
vector<Face> faces;
void initFaces(){
    double a[Z][2*Z]{};
    for(int z=0;z<Z;z++){
        for(int i=0;i<Z;i++){
            for(int l=0;l<L;l++)a[z][i]+=mps.coef("zone_balance"+ix(z,0),"flow"+ix(l,0))*grid.flow[l][i];
            a[z][i+Z]=(i==z)-1./Z;
        }
        a[z][0]=1;
    }
    for(int z=0;z<Z;z++){
        double x=a[z][z];
        for(int i=0;i<2*Z;i++)a[z][i]/=x;
        for(int k=0;k<Z;k++)if(k!=z){
            double f=a[k][z];for(int i=0;i<2*Z;i++)a[k][i]-=f*a[z][i];
        }
    }
    for(auto &l:grid.limits){
        Face f;
        for(int i=1;i<Z;i++)for(int z=0;z<Z;z++)f.n[z]+=l.a[i]*a[i][z+Z];
        double d=sqrt(f.dot(f.n));f.b=l.b/d;
        for(auto &x:f.n)x/=d;
        faces.push_back(f);
    }
}

// Active face projection of balanced net injections in a quarter hour.
struct Exchange {
    Zones<double> x{};
    int active[Z],sign[Z],n=0;
    void project(Zones<double> dst){
        double avg=accumulate(dst.begin(),dst.end(),0.)/Z;
        for(auto &v:dst)v-=avg;
        for(int k=0;k<30;k++){
            Zones<double> v=dst,mu{};
            Face orth[Z];double tri[Z][Z]{};
            for(int i=0;i<n;i++){
                auto &f=faces[active[i]];
                auto &q=orth[i];q.n=f.n;
                for(int j=0;j<i;j++){
                    double a=tri[i][j]=orth[j].dot(q.n);
                    for(int z=0;z<Z;z++)q.n[z]-=a*orth[j].n[z];
                }
                double d=sqrt(q.dot(q.n));
                if(d<1.e-8){n=i;break;}
                tri[i][i]=1/d;
                for(auto &w:q.n)w/=d;
                double a=mu[i]=(f.dot(v)-sign[i]*f.b)/d;
                for(int z=0;z<Z;z++)v[z]-=a*q.n[z];
            }
            double step=1;
            int block=-1,s=1;
            if(n<Z-1){
                for(int i=0;i<(int)faces.size();i++){
                    auto &f=faces[i];
                    double e=f.dot(v);
                    if(abs(e)>f.b+1.e-7){
                        int t=e>0?1:-1;
                        double d=t*f.dot(x);
                        double r=(f.b-d)/(abs(e)-d);
                        if(r<step){step=max(0.,r);block=i;s=t;}
                    }
                }
            }
            if(block<0){
                x=v;
                int drop=-1;double bad=-1.e-7;
                for(int i=n-1;i>=0;i--){
                    mu[i]*=tri[i][i];
                    for(int j=0;j<i;j++)mu[j]-=mu[i]*tri[i][j];
                    if(mu[i]*sign[i]<bad){drop=i;bad=mu[i]*sign[i];}
                }
                if(drop<0)return;
                --n;active[drop]=active[n];sign[drop]=sign[n];
            }else{
                active[n]=block;sign[n++]=s;
                for(int z=0;z<Z;z++)x[z]+=(v[z]-x[z])*step;
            }
        }
        n=0;
    }
};

struct Pool {
    struct Col:Pattern{double w=0;int age=0;};
    vector<Col> cols;
    int zone;
    void add(const Pattern &q){
        for(auto &c:cols)if(c.a==q.a&&c.cost==q.cost){c.age=0;return;}
        cols.push_back({q,cols.empty()?1.:0.,0});
    }
    void prune(int k){
        for(int j=cols.size()-1;j>=0;j--){
            auto &q=cols[j];
            if(q.w>0)q.age=0;
            else if(++q.age>k){
                if(j+1<(int)cols.size())q=cols.back();
                cols.pop_back();
            }
        }
    }
    double evaluate(const Prices &p)const{
        double c=Inf;
        for(auto &q:cols)c=min(c,q.rc(zone,p));
        return c;
    }
    double accumulate(Prices& res)const{
        double total=0;
        for(auto &q:cols)if(q.w>0){
            total+=q.w*q.cost;
            for(int k=0;k<3;k++){
                int z=k?UP+k-1:zone;
                for(int t=0;t<T;t++)res[z][t]-=q.a[k][t]*q.w;
            }
        }
        return total;
    }

    double exchange(Prices& p,double rho,double rate){
        if(cols.size()<2)return 0;
        int in=-1,out=-1;
        double mn=Inf,mx=-Inf,avg=0;
        for(int i=0;i<(int)cols.size();i++){
            auto &q=cols[i];
            double r=q.rc(zone,p);
            if(r<mn){mn=r;in=i;}
            if(q.w>0){
                avg+=q.w*r;
                if(r>mx){mx=r;out=i;}
            }
        }
        if(mx<mn+1.e-7)return 0.;
        auto &a=cols[in];auto &b=cols[out];
        double d=0;
        for(int k=0;k<3;k++){
            double sq=0;
            for(int t=0;t<T;t++){
                double x=a.a[k][t]-b.a[k][t];sq+=x*x;
            }
            d+=sq*(k?rate:1.);
        }
        double step=min(b.w,(mx-mn)/(rho*d+1.e-12));
        a.w+=step;b.w-=step;
        for(int k=0;k<3;k++){
            int z=k?UP+k-1:zone;
            double v=step*rho*(k?rate:1.);
            for(int t=0;t<T;t++)p[z][t]-=v*(a.a[k][t]-b.a[k][t]);
        }
        return avg-mn;
    }
};
// Proximal Lagrangian master problem. The prices dualize six power
// balances and the two reserve requirements in each period. Each
// iteration adds minimizing trajectories to the pools. Pairwise
// exchanges update the convex weights, with a quadratic penalty on
// imbalance. Project network exchanges separately in each period.
struct Master {
    array<Pool,G+2*Z> sets;
    Exchange flow[T];
    Prices demand{},center{},trial{},slack{};
    double rate=2, rho=.001;
    int iter=0;
    double best=-Inf,primal=0;
    void init(){
        for(int z=0;z<Z;z++){
            demand[z]=grid.load[z];
            sets[G+z].zone=sets[G+Z+z].zone=z;
        }
        demand[UP]=grid.up;demand[DN]=grid.down;
        for(auto &h:hyd)for(int t=0;t<T;t++)demand[h.z][t]-=h.maxpg[t];
        for(int i=0;i<G;i++)sets[i].zone=gen[i].z;
        for(int t=0;t<T;t++){
            double f=11.;
            if(t>=40&&t<60)f=8.;
            if(t>=68&&t<90)f=13.;
            for(int z=0;z<Z;z++)center[z][t]=f;
            center[UP][t]=.5;
        }
        trial=center;
    }
    double gridValue(const Prices& p){
        double v=0;
        for(int t=0;t<T;t++){
            Zones<double> h{};
            for(int z=0;z<Z;z++)h[z]=p[z][t]-p[0][t];
            double mx=0;
            for(auto &q:gridPrice.points)mx=max(mx,GridOracle::dot(q,h));
            v+=mx;
        }
        return v;
    }
    double value(const Prices& p,bool add,bool net=true){
        double v=0;
        for(int z=0;z<Z+2;z++)for(int t=0;t<T;t++)v+=demand[z][t]*p[z][t];
        if(net)v-=gridValue(p);
        if(add){
            for(int i=0;i<G+2*Z;i++){
                Pattern q;
                if(i<G)v+=oracle[i].price(p,q);
                else if(i<G+Z)v+=batteryPrice(i-G,p,q);
                else v+=jobs[i-G-Z].price(p,q);
                sets[i].add(q);
            }
        }else for(auto &s:sets)v+=s.evaluate(p);
        return v;
    }
    void project(Prices &p){
        for(int t=0;t<T;t++){
            auto &g=flow[t];
            Zones<double> dst{};
            for(int z=0;z<Z;z++)dst[z]=p[z][t]/rho+g.x[z];
            g.project(dst);
            for(int z=0;z<Z;z++)p[z][t]=rho*(dst[z]-g.x[z]);
        }
    }
    void restrictPrice(Prices &p){
        for(int z=0;z<Z+2;z++)for(int t=0;t<T;t++){
            double r=rho*(z>=Z?rate:1.);
            double v=p[z][t]-r*slack[z][t];
            p[z][t]=clamp(v,0.,45.);
            slack[z][t]=(p[z][t]-v)/r;
        }
    }
    double move(int sweeps){
        Prices res=demand;
        primal=0;
        for(auto &s:sets)primal+=s.accumulate(res);
        for(int z=0;z<Z+2;z++)for(int t=0;t<T;t++){
            if(z<Z)res[z][t]-=flow[t].x[z];
            double r=rho*(z>=Z?rate:1.);
            trial[z][t]=center[z][t]+r*(res[z][t]+slack[z][t]);
        }
        project(trial);restrictPrice(trial);
        double gap=0;
        int n=sets.size();
        for(int j=0;j<sweeps;j++){
            gap=0;
            for(int k=0;k<n;k++){
                int i=j%2?k:n-k-1;
                gap+=sets[i].exchange(trial,rho,rate);
                if(i>=G)restrictPrice(trial);
            }
            project(trial);restrictPrice(trial);
        }
        return gap;
    }
    double solve(int iterations,int sweeps=20,int report=10){
        for(int k=0;k<iterations;k++,iter++){
            double v=value(trial,true);
            bool improve=v>best;
            if(improve){
                best=v;center=trial;
            }
            for(auto &s:sets)s.prune(20);
            double gap=move(sweeps);
            if(report&&k%report==0){
                double d=0;
                for(int z=0;z<Z+2;z++)for(int t=0;t<T;t++){
                    double x=trial[z][t]-center[z][t];d+=x*x;
                }
                int col=0,act=0,conf=0;
                for(int i=0;i<G+2*Z;i++){
                    int n=0;Bits bits{};bool mix=false;
                    for(auto &c:sets[i].cols){
                        col++;
                        if(c.w>0){
                            if(!n)bits=c.on;
                            else if(c.on!=bits)mix=true;
                            n++;act++;
                        }
                    }
                    conf+=mix;
                }
                fprintf(stderr,"%d %.3fs %c %.1f LB %.1f primal %.1f gap %.1f d %.3f rho %.5f n %d %d %d\n",
                    k,elapsed(),improve?'+':' ',v,best,primal,gap,sqrt(d),rho,col,act,conf);
            }
            if(improve)rho=min(.012,rho*1.1);
            else rho=max(.0002,rho*.85);
        }
        return best;
    }
};
