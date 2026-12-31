#pragma once
#include "model.h"
// Simplex for the restricted master. Both new schedules (columns) and
// new lower bounds on dispatch cost (rows) are appended to a warm basis.
struct Simplex {
    struct Row {VD a; double b; int base;};
    vector<Row> rows;
    VD rc;
    vector<char> fixed;
    int n=0,pivots=0;
    double value=0;
    int add(double cost=0){
        for(auto &r:rows)r.a.push_back(0);
        fixed.push_back(0);rc.push_back(cost);return n++;
    }
    int row(VD a,double rhs){
        int k=add();
        a.push_back(1);
        for(auto &r:rows){
            double y=a[r.base];
            if(y){
                for(int j=0;j<n;j++)a[j]-=y*r.a[j];
                a[r.base]=0;
                rhs-=y*r.b;
            }
        }
        rows.push_back({move(a),rhs,k});
        return k;
    }
    int column(double c,const vector<pair<int,double>>& terms){
        int j=add(c);
        for(auto [s,y]:terms)rc[j]+=rc[s]*y;
        for(auto &r:rows){
            double v=0;
            for(auto [s,y]:terms)v+=r.a[s]*y;
            r.a[j]=v;
        }
        return j;
    }
    VD point()const{
        VD x(n);
        for(auto &r:rows)x[r.base]=r.b;
        return x;
    }
    void pivot(int leave,int j){
        pivots++;
        auto &p=rows[leave];p.base=j;
        double v=1/p.a[j];p.b*=v;
        for(double &q:p.a)q*=v;
        p.a[j]=1;
        auto elim=[&](VD &a,double y){
            for(int k=0;k<n;k++)a[k]-=p.a[k]*y;
            a[j]=0;
        };
        value+=rc[j]*p.b;
        elim(rc,rc[j]);
        for(auto &r:rows)if(&r!=&p&&r.a[j]!=0){
            r.b-=r.a[j]*p.b;
            elim(r.a,r.a[j]);
        }
    }
    bool primal(int limit=1000){
        for(int it=0;it<limit;it++){
            int enter=-1;
            double worst=-1e-8;
            if((it&63)==63&&remaining()<1)return false;
            bool bland=it>180;
            for(int j=0;j<n;j++)if(!fixed[j]&&rc[j]<worst){
                worst=rc[j];enter=j;
                if(bland)break;
            }
            if(enter<0)return true;
            double hi=INF;
            for(auto &r:rows)if(r.a[enter]>2e-9)hi=min(hi,(max(0.,r.b)+2e-9)/r.a[enter]);
            int leave=-1;
            for(int i=0;i<(int)rows.size();i++){
                auto &r=rows[i];
                if(fixed[r.base]&&abs(r.a[enter])>2e-9&&(leave==-1||abs(r.a[enter])>abs(rows[leave].a[enter])))leave=i;
            }
            if(leave>=0){pivot(leave,enter);continue;}
            double mx=2e-9;
            for(int i=0;i<(int)rows.size();i++){
                double a=rows[i].a[enter];
                if(a>mx&&rows[i].b<=hi*a){
                    if(!bland)leave=i,mx=a;
                    else if(leave<0||rows[i].base<rows[leave].base)leave=i;
                }
            }
            if(leave<0)return false;
            pivot(leave,enter);
        }
        return false;
    }
    bool dual(int limit=1000){
        for(int it=0;it<limit;it++){
            int leave=-1;
            if((it&63)==63&&remaining()<1)return false;
            bool bland=it>180;
            double worst=-5e-9;
            for(int i=0;i<(int)rows.size();i++){
                auto &r=rows[i];
                double v=fixed[r.base]?-abs(r.b):r.b;
                if(v<worst){
                    if(!bland)worst=v,leave=i;
                    else if(leave<0||r.base<rows[leave].base)leave=i;
                }
            }
            if(leave<0)return true;
            auto &r=rows[leave];
            double s=r.b>0?1.:-1.;
            double hi=INF;
            for(int j=0;j<n;j++)if(!fixed[j]&&r.a[j]*s>2e-9)hi=min(hi,(max(0.,rc[j])+2e-9)/(s*r.a[j]));
            int enter=-1;
            double mx=2e-9;
            for(int j=0;j<n;j++)if(!fixed[j]&&s*r.a[j]>mx&&rc[j]<=hi*s*r.a[j]){
                enter=j;mx=s*r.a[j];
                if(bland)break;
            }
            if(enter<0)return false;
            pivot(leave,enter);
        }
        return false;
    }

    // A row whose slack is basic and a column whose value is zero
    // may be discarded by just deleting their entries in the tableau.
    VI shrink(const VI &keep){
        VI index(n,-1);int cnt=0;
        for(int j=0;j<n;j++)if(keep[j]){
            index[j]=cnt;
            rc[cnt]=rc[j];fixed[cnt]=fixed[j];cnt++;
        }
        int nrow=0;
        for(auto &r:rows)if(keep[r.base]){
            r.base=index[r.base];
            for(int j=0;j<n;j++)if(keep[j])r.a[index[j]]=r.a[j];
            r.a.resize(cnt);
            if(&rows[nrow]!=&r)rows[nrow]=move(r);
            nrow++;
        }
        rows.resize(nrow);n=cnt;rc.resize(n);fixed.resize(n);
        return index;
    }
};
