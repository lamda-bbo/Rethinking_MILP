#pragma once
#include "screen.h"

// Search across several industrial lines simultaneously. An hourly
// lattice is used in this neighborhood. All starts can subsequently move
// by individual quarter hours during the single-line DP sweeps.
struct LoadBeam {
    static constexpr int Hrs=T/4;
    static constexpr int Smax=16;
    struct Arc{
        int dest,job,phase;
        double base;
    };
    struct State{
        vector<Arc> arcs;
        int mask,busy,step;
        double rest;
    };
    struct Line{
        vector<State> layer[Hrs+1];
        int locate(int h,int mask,int j=-1,int step=0){
            auto &a=layer[h];
            for(int k=0;k<(int)a.size();k++)
                if(a[k].mask==mask&&a[k].busy==j&&a[k].step==step)return k;
            a.push_back({{},mask,j,step,0});return a.size()-1;
        }
        bool build(int z,const Screening &ctx){
            int latest[16];latest[15]=Hrs;
            auto &ids=jobs[z].id;
            for(int m=14;m>=0;--m){
                latest[m]=-1;
                for(int k=0;k<4;k++)if(!(m>>k&1)){
                    auto &b=job[ids[k]];
                    int s=min(b.last/4,latest[m|(1<<k)]-b.len/4);
                    if(4*s>=b.first)latest[m]=max(latest[m],s);
                }
            }
            if(latest[0]<0)return false;
            locate(0,0);
            for(int h=0;h<Hrs;h++){
                double rate=0;
                for(int t=h*4;t<h*4+4;t++)rate+=ctx.jobPrice[z][t].x[0];
                for(auto &q:layer[h]){
                    auto include=[&](int k,int d){
                        int j=ids[k];
                        int to=4*d+4==job[j].len?locate(h+1,q.mask|(1<<k)):locate(h+1,q.mask,k,d+1);
                        q.arcs.push_back({to,j,d,rate*job[j].power[d*4]});
                    };
                    if(q.busy<0){
                        if(h<latest[q.mask])q.arcs.push_back({locate(h+1,q.mask),-1,0,0.});
                        for(int k=0;k<4;k++)if(!(q.mask>>k&1)){
                            auto &b=job[ids[k]];
                            if(b.first<=4*h&&b.last>=4*h&&4*latest[q.mask|(1<<k)]>=4*h+b.len)include(k,0);
                        }
                    }else include(q.busy,q.step);
                }
                if(layer[h+1].empty()||layer[h+1].size()>Smax)return false;
            }
            for(int h=Hrs-1;h>=0;h--)for(auto &q:layer[h]){
                q.rest=Inf;
                for(auto &a:q.arcs){
                    a.base+=layer[h+1][a.dest].rest;
                    q.rest=min(q.rest,a.base);
                }
                for(auto &a:q.arcs)a.base-=q.rest;
            }
            return true;
        }
    } line[Z];
    bool ok=true;
    using St=array<unsigned char,J>;
    struct Node{
        int state;
        double val;
        St starts;
    };
    vector<Node> prev,next;
    vector<int> link;
    array<int,Z> order;
    int k,h;
    int oldStride[Z],newStride[Z];
    vector<State> *arcs[Z];
    struct Hour{
        Costs a[4];
        double excess()const{
            double v=0;
            for(auto &w:a)v+=w.high()-w.x[0];
            return v;
        }
    };
    Hour inc[J][4];
    int old[Z];
    double temp=0;
    const Screening *model;
    double roll[J][Hrs];
    void branch(int i,int idx,double cost,const Hour &sum,St& starts){
        if(i==k){
            cost+=sum.excess();
            int j=link[idx];
            if(j<0){
                link[idx]=next.size();next.push_back({idx,cost,starts});
            }else if(cost<next[j].val){
                next[j].val=cost;next[j].starts=starts;
            }
            return;
        }
        auto &q=(*arcs[i])[old[i]];
        for(auto &a:q.arcs){
            int dest=idx+newStride[i]*a.dest;
            if(a.job<0){branch(i+1,dest,cost+a.base,sum,starts);continue;}
            int j=a.job,w=a.phase;
            double v=cost+a.base;
            auto was=starts[j];
            if(!w){starts[j]=4*h;v+=roll[j][h];}
            Hour y;
            auto &x=inc[j][w];
            for(int t=0;t<4;t++)
                for(int c=0;c<Kp;c++)y.a[t].x[c]=sum.a[t].x[c]+x.a[t].x[c];
            branch(i+1,dest,v,y,starts);
            starts[j]=was;
        }
    }
    void init(const Screening& g){
        for(auto &j:job)if(j.len>16||j.len%4){ok=false;return;}
        for(int z=0;z<Z;z++)if(!line[z].build(z,g))ok=false;
    }
    void search(FastPlan &p,int n,int width,double noise){
        if(!ok)return;
        model=p.weights;temp=noise;k=n;
        iota(order.begin(),order.end(),0);shuffle(order.begin(),order.end(),rng);
        for(int i=0;i<k;i++)for(int j:jobs[order[i]].id){
            p.batch(j,-1);
            for(int t=0;t<Hrs;t++)roll[j][t]=p.noise(temp);
        }
        prev.clear();
        prev.push_back({0,0,{}});
        for(h=0;h<Hrs;h++){
            int a=1,b=1;
            for(int i=0;i<k;i++){
                int z=order[i];
                oldStride[i]=a;newStride[i]=b;
                arcs[i]=&line[z].layer[h];
                a*=arcs[i]->size();b*=line[z].layer[h+1].size();
                for(int j:jobs[z].id)for(int d=0;4*d<job[j].len;d++){
                    for(int t=0;t<4;t++){
                        auto &g=inc[j][d].a[t];
                        auto &v=model->jobPrice[z][h*4+t];
                        for(int c=0;c<Kp;c++)g.x[c]=job[j].power[d*4]*v.x[c];
                    }
                }
            }
            link.assign(b,-1);
            next.clear();
            Hour y;
            for(int t=0;t<4;t++)y.a[t]=p.sum[h*4+t];
            for(auto &q:prev){
                int state=q.state;
                for(int i=k-1;i>=0;i--){
                    old[i]=state/oldStride[i];state-=old[i]*oldStride[i];
                }
                branch(0,0,q.val,y,q.starts);
            }
            if((int)next.size()>width){
                nth_element(next.begin(),next.begin()+width,next.end(),[](auto &left,auto &right){return left.val<right.val;});
                next.resize(width);
            }
            next.swap(prev);
        }
        for(int i=0;i<k;i++)for(int j:jobs[order[i]].id){
            p.p.start[j]=prev.front().starts[j];
            p.batch(j,1);
        }
    }
};
