#pragma once
#include "model.h"
// Bounded-variable dual simplex. The RHS stores the values of the basic
// variables, with nonbasics implicitly at either lower or upper bound.
struct Tableau {
    struct Equation {
        VD a;
        int basis;
        double rhs;
    };
    vector<Equation> eq;
    VD rc,ub;
    VI side;
    int n=0,iters=0;
    double value=0;
    int variable(double cost,double width=INF){
        rc.push_back(cost);ub.push_back(width);
        for(auto &e:eq)e.a.push_back(0.);
        side.push_back(cost<0?-1:1);
        if(cost<0)value+=cost*width;
        return n++;
    }
    VD point()const{
        VD x(n);
        for(int j=0;j<n;j++)if(side[j]<0)x[j]=ub[j];
        for(auto &e:eq)x[e.basis]=e.rhs;
        return x;
    }
    int constraint(VD a,double b,bool equality=false){
        int j=variable(0,equality?0:INF);
        a.push_back(1);side[j]=0;
        for(int k=0;k<n;k++)if(side[k]<0)b-=a[k]*ub[k];
        for(auto &e:eq){
            double y=a[e.basis];
            if(y==0)continue;
            b-=y*e.rhs;
            for(int k=0;k<n;k++)a[k]-=y*e.a[k];
            a[e.basis]=0;
        }
        eq.push_back({move(a),j,b});
        return j;
    }
    bool optimize(int limit=10000){
        for(int iter=0;iter<limit;iter++){
            if((iter&63)==63&&remaining()<1)return false;
            double worst=2e-8;
            int leave=-1,dir=1;
            for(int i=0;i<(int)eq.size();i++){
                auto &e=eq[i];
                if(-e.rhs>worst)worst=-e.rhs,leave=i,dir=1;
                if(e.rhs-ub[e.basis]>worst)worst=e.rhs-ub[e.basis],leave=i,dir=-1;
            }
            if(leave<0)return true;
            iters++;
            auto &r=eq[leave];auto &a=r.a;
            double ratio=INF;
            int enter=-1;
            // Relaxed ratio test followed by a largest pivot tie break.
            for(int j=0;j<n;j++)if(ub[j]>0&&-dir*a[j]*side[j]>1e-10)
                ratio=min(ratio,(rc[j]*side[j]+1e-9)/(-dir*a[j]*side[j]));
            double largest=0;
            for(int j=0;j<n;j++)if(ub[j]>0&&-dir*a[j]*side[j]>1e-10&&abs(a[j])>largest){
                if(rc[j]*side[j]<=ratio*(-dir*a[j]*side[j])){
                    enter=j;largest=abs(a[j]);
                }
            }
            if(enter<0)return false;
            int old=r.basis;
            double pivot=a[enter],delta=-dir*worst/pivot;
            value+=rc[enter]*delta;
            r.rhs=(side[enter]<0?ub[enter]:0.)+delta;
            side[old]=dir;side[enter]=0;
            r.basis=enter;
            double inv=1/pivot;
            for(int j=0;j<n;j++)a[j]*=inv;
            a[enter]=1;
            auto eliminate=[&](VD &v){
                double y=v[enter];if(y==0)return;
                for(int j=0;j<n;j++)v[j]-=y*a[j];
                v[enter]=0;
            };
            eliminate(rc);
            for(auto &e:eq)if(&e!=&r&&e.a[enter]!=0){
                e.rhs-=e.a[enter]*delta;
                eliminate(e.a);
            }
        }
        return false;
    }
};
