#pragma once
#include "economic.hpp"

// Energy and reserve shadow prices for the common coupling constraints.
struct Price {
    Zones<Day<double>> p;
    Day<double> r,d;
    void read(const Dispatch &lp){
        for(int t=0;t<T;t++){
            for(int z=0;z<Z;z++)p[z][t]=lp.pi()[lp.balance[z][t]];
            r[t]=max(0.,lp.pi()[lp.upRow[t]]);
            d[t]=max(0.,lp.pi()[lp.dnRow[t]]);
        }
    }
    double batchValue(int j,int s)const{
        const Job& b=job[j];
        double v=0;
        for(int t=s;t<s+b.dur;t++)v+=(p[b.z][t]+b.upRate*r[t]+b.downRate*d[t])*b.load[s][t];
        return v;
    }
};

constexpr int MAXL=32;
struct Grid {
    int n;
    array<double,MAXL> y,len,slope,up,dn;
    array<int,MAXL> pl,mi;
    int width;
    void make(const Unit &u){
        vector<double> grid;
        double h=u.cap-u.pm,m=u.knee-u.pm,r=u.ramp;
        for(double e:{0.,h,m,u.res,h-u.res,u.p0-u.pm*u.initial}){
            for(int i=-10;i<=10;++i)if(e+i*r>=-1.e-7 && e+i*r<=h+1.e-7)grid.push_back(e+i*r);
        }
        sort(grid.begin(),grid.end());
        n=0;
        for(double v:grid)if(n==0 || abs(y[n-1]-v)>1.e-6)y.at(n++)=max(0.,min(h,v));
        --n;
        width=lower_bound(y.begin(),y.begin()+n,r-1.e-7)-y.begin();
        for(int i=0;i<n;i++){
            len[i]=y[i+1]-y[i];
            double mid=.5*(y[i]+y[i+1]);
            pl[i]=mid+r>h?n:upper_bound(y.begin(),y.begin()+n+1,mid+r)-y.begin()-1;
            mi[i]=mid<r?n:upper_bound(y.begin(),y.begin()+n+1,mid-r)-y.begin()-1;
            slope[i]=.25*(mid<m?u.a0:u.a1);
            dn[i]=mid<u.res;
            up[i]=mid>h-u.res;
        }
    }
};
array<Grid,G> grids;
void initGrids(){for(int i=0;i<G;i++)grids[i].make(gen[i]);}

// At given multipliers the optimum cost on an on-interval is a
// one-dimensional convex piecewise linear dynamic program. The ramp
// transition shifts negative slopes left and positive slopes right.
// All breakpoints lie on the translates of the bid and reserve breakpoints.
struct ThermalPrice {
    double val[T][T+1]; // energy and shutdown cost of [s,e), no startup fee
    double initial[T+1];
    const Unit* u;
    const Grid* grid;
    const Price *pr;
    Day<double> base,credit;
    Day<array<double,MAXL>> slope;
    void init(int g,const Price& price){
        u=&gen[g];grid=&grids[g];pr=&price;
        double fc=.25*u->fuel(u->pm);
        for(int t=0;t<T;t++){
            double p=price.p[u->z][t];
            base[t]=fc-p*u->pm;credit[t]=price.r[t]*u->res;
            for(int i=0;i<grid->n;i++)
                slope[t][i]=grid->slope[i]-p+grid->up[i]*price.r[t]-grid->dn[i]*price.d[t];
        }
    }
    double shift(int t,double v,const double *a,double *b) const {
        auto &gr=*grid;
        double loss=0;
        for(int i=0;i<gr.width;i++)loss+=gr.len[i]*min(a[i],0.);
        for(int i=0;i<gr.n;i++)b[i]=slope[t][i]+min(a[gr.pl[i]],0.)+max(a[gr.mi[i]],0.);
        return v+loss+base[t]-credit[t];
    }
    double finish(double v,const double *a)const{
        for(int i=0;i<grid->n;i++)v+=grid->len[i]*min(a[i],0.);
        return v;
    }
    void compute(){
        const auto &gr=*grid;
        double tmp[2][MAXL]{};
        double ref[T][MAXL];
        double *a=tmp[0],*b=tmp[1];
        auto same=[&](int t){
            for(int i=0;i<gr.n;i++)if(abs(a[i]-ref[t][i])>1.e-9)return false;
            return true;
        };
        const double force=1.e6;
        if(u->initial){
            double initY=u->p0-u->pm;
            double v=initY*force;
            initial[0]=v+u->stop;
            for(int i=0;i<gr.n;i++)a[i]=gr.y[i+1]<=initY+1.e-7?-force:force;
            for(int t=0;t<T;t++){
                v=shift(t,v,a,b);swap(a,b);
                copy_n(a,gr.n,ref[t]);
                initial[t+1]=v+credit[t]+u->stop;
            }
            initial[T]=finish(v,a);
        }
        for(int s=0;s<T;s++){
            double *row=val[s];
            double v=base[s];
            row[s+1]=v+u->stop;
            fill_n(a,gr.n,force);
            if(!s && !u->initial)copy_n(a,gr.n,ref[s]);
            bool match=false;
            for(int t=s+1;t<T;t++){
                v=shift(t,v,a,b);swap(a,b);
                row[t+1]=v+credit[t]+u->stop;
                if(!s && !u->initial)copy_n(a,gr.n,ref[t]);
                else if(t<T-1 && same(t)){
                    auto refcost=u->initial?initial:val[0];
                    double delta=row[t+1]-refcost[t+1];
                    for(int e=t+2;e<=T;e++)row[e]=delta+refcost[e];
                    match=true;break;
                }
            }
            if(!match)row[T]=finish(v,a);
        }
    }
};
