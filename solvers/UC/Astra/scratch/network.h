#pragma once
#include "units.h"
// The bus incidence equations determine tree flows after one free flow
// per chord is chosen. Solve the voltage equations in those coordinates.
struct Network {
    const Data &d;
    const Model &m;
    int nb,nf;
    vector<VD> H;  // bus injections relative to the tree root
    vector<VD> base; // all loads, injection at root
    struct Limit {
        int a=-1,b=-1,o=-1;
        double x=0,y=0,rhs=0;
        double value(const VD &f)const{return x*f[a]+y*f[b];}
        double excess(const VD &f)const{return value(f)-rhs;}
    };
    vector<vector<Limit>> lim;
    Network(const Data &data): d(data),m(d.m),nb(d.nb),nf(d.nf),H(nb,VD(nf)),base(T,VD(nf)),lim(T){
        int n=nf-nb+1;
        VI first(nf,-1),second(nf,-1);
        vector<VI> adj(nb);
        for(int i=0;i<nb;i++){
            for(auto [a,v]:m.terms(m.rows[d.bal[i]]))if(m.vars[v].type=='f'){
                int e=m.vars[v].i;
                (a>0?first:second)[e]=i;
                adj[i].push_back(e);
            }
        }
        int root=max_element(adj.begin(),adj.end(),[](auto &a,auto &b){return a.size()<b.size();})-adj.begin();
        VI par(nb,-1),edge(nb,-1),sign(nb),ord{root},tree(nf);
        par[root]=root;
        for(int k=0;k<(int)ord.size();k++){
            int i=ord[k];
            for(int e:adj[i]){
                int j=first[e]+second[e]-i;
                if(par[j]>=0)continue;
                ord.push_back(j);par[j]=i;edge[j]=e;tree[e]=1;sign[j]=(j==first[e]?1:-1);
            }
        }
        require((int)ord.size()==nb,"connected network");
        vector<vector<pair<int,int>>> cycles(nf);
        VI chord;
        for(int e=0;e<nf;e++)if(!tree[e]){
            int k=chord.size();
            chord.push_back(e);cycles[e].emplace_back(k,1);
            for(int i=first[e];i!=root;i=par[i])cycles[edge[i]].emplace_back(k,-sign[i]);
            for(int i=second[e];i!=root;i=par[i])cycles[edge[i]].emplace_back(k,sign[i]);
        }
        vector<VD> A(n,VD(n*2));
        vector<vector<pair<int,double>>> volt(nf);
        for(int i=0;i<n;i++){
            A[i][n+i]=1;
            for(auto [a,v]:m.terms(m.rows[d.volt[i]])){
                int e=m.vars[v].i;
                for(auto [k,s]:cycles[e])A[i][k]+=s*a;
                volt[e].emplace_back(i,a);
            }
        }
        for(int i=0;i<n;i++){
            int p=i;
            for(int j=i+1;j<n;j++)if(abs(A[j][i])>abs(A[p][i]))p=j;
            swap(A[p],A[i]);
            require(abs(A[i][i])>1e-15,"voltage equations");
            double inv=1/A[i][i];
            for(int k=i;k<2*n;k++)A[i][k]*=inv;
            for(int j=0;j<n;j++)if(j!=i && A[j][i]!=0){
                double factor=A[j][i];
                for(int k=i;k<2*n;k++)A[j][k]-=factor*A[i][k];
            }
        }
        vector<VD> B(n,VD(n));
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)B[i][j]=A[j][i+n];
        VD z(n);
        for(int i:ord)if(i!=root){
            int e=edge[i];
            fill(z.begin(),z.end(),0.);
            for(auto [j,a]:volt[e]){
                double c=-sign[i]*a;
                for(int k=0;k<n;k++)z[k]+=c*B[j][k];
            }
            H[i]=H[par[i]];
            H[i][e]+=sign[i];
            for(int f=0;f<nf;f++){
                double x=0;
                for(auto [k,s]:cycles[f])x+=z[k]*s;
                H[i][f]+=x;
            }
        }
        for(int t=0;t<T;t++){
            for(int r:d.lines[t]){
                auto &row=m.rows[r];
                Limit c; c.rhs=row.b;
                for(auto [a,v]:m.terms(row)){
                    int e=m.vars[v].i;
                    if(m.vars[v].type=='o'){
                        require(a==-1,"overload");c.o=e;
                    }else if(c.a==-1)c.a=e,c.x=a;
                    else {require(c.b==-1,"line");c.b=e;c.y=a;}
                }
                if(c.b<0)c.b=c.a;
                lim[t].push_back(c);
            }
        }
        for(int i=0;i<nb;i++)for(int t=0;t<T;t++){
            double a=-d.demand[t][i];
            if(a)for(int e=0;e<nf;e++)base[t][e]+=a*H[i][e];
        }
        fprintf(stderr,"%.2fs  Network ready, %zu limits in first hour\n",elapsed(),lim[0].size());
    }
    VD flows(int t,const VD &inj)const{
        VD f=base[t];
        for(int i=0;i<nb;i++)if(inj[i]){
            double a=inj[i];
            for(int e=0;e<nf;e++)f[e]+=a*H[i][e];
        }
        return f;
    }
    void fillNetwork(VD &sol) const {
        double shed=0,over=0;
        int cnt=0;
        for(int t=0;t<T;t++){
            VD inj(nb);
            for(auto &g:d.g)inj[g.bus]+=sol[g.h[t].p];
            for(int i=0;i<nb;i++) {
                double x=sol[d.shed[t][i]];
                inj[i]+=x;shed+=x;
            }
            VD f=flows(t,inj);
            for(int e=0;e<nf;e++)sol[d.flow[t][e]]=f[e];
            for(auto &c:lim[t]){
                double &o=sol[d.ov[t][c.o]];
                o=max(o,c.excess(f));
            }
            for(int e=0;e<nf;e++){
                double o=sol[d.ov[t][e]];
                if(o>1e-6)cnt++;
                over+=o;
            }
        }
        fprintf(stderr,"  shed %.4f, overload %.4f across %d lines\n",shed,over,cnt);
    }
};
