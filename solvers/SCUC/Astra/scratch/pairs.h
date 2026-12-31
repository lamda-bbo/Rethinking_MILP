#pragma once
#include "screen.h"

// A layered graph of admissible unit statuses, or of the progress of all
// four jobs on a line. The labels determine the terms used in screening.
struct Trajectory {
    struct Node { int state, label, first, last; };
    struct Edge { int src;float cost; };
    struct Layer {
        vector<Node> states;
        vector<Edge> incoming;
        vector<int> labels;
        void build(const vector<tuple<int,int,int,double>>& list){
            auto a=list;
            sort(a.begin(),a.end());
            for(auto [id,label,from,cost]:a){
                if(states.empty()||id!=states.back().state){
                    auto it=find(labels.begin(),labels.end(),label);
                    int h=it-labels.begin();
                    if(it==labels.end())labels.push_back(label);
                    int k=incoming.size();
                    states.push_back({id,h,k,k});
                }
                incoming.push_back({from,float(cost)});
                states.back().last++;
            }
        }
    };
    Series<Layer> layer;
    int i;
    // Nonnegative states are online. The ascending arm is followed by
    // the descending arm when a stop is planned. The last point of the
    // descending arm has output fixed at minimum.
    void unit(){
        auto &g=gen[i];
        int U=g.minup,D=g.mindown,C=g.window;
        int h=int(ceil((g.hi-g.lo)/g.ramp-1e-7));
        int top=max(h,U-h-1);
        for(int t=0;t<T;t++){
            auto &l=layer[t];
            vector<tuple<int,int,int,double>> a;
            auto add=[&](int st,int j,double cost=0){
                int on=int(st>=0);
                if(g.fixed[t]>=0&&g.fixed[t]!=on)return;
                int d=st<0?-1:(st<100?min(st,h):st-100);
                if(st>=100 && (t+d+1>=T||d<0))return;
                if(st>=0&&g.init&&g.prev>(d+t+1)*g.ramp+g.lo+1.e-7)return;
                a.emplace_back(st,d,j,cost);
            };
            if(!t&&g.init){
                add(top,0);
                for(int k=0;k<h;k++)add(100+k,0);
            }else{
                int n=t?int(layer[t-1].states.size()):1;
                for(int j=0;j<n;j++){
                    int q=t?layer[t-1].states[j].state:-C;
                    if(q<0){
                        add(max(q-1,-C),j);
                        if(-q>=D)add(0,j,g.st[-q<C]);
                    }else if(q>=100){
                        if(q==100)add(-1,j,g.stop);
                        else add(q-1,j);
                    }else{
                        add(min(top,q+1),j);
                        for(int d=0;d<h;d++)if(q+d+2>=U&&d<=q+1&&min(q,h)<=d+1)add(100+d,j);
                    }
                }
            }
            l.build(a);
        }
    }
    // States encode the completed set and (for busy intervals) the
    // current task and its progress. latest[mask] prunes dead ends.
    void line(){
        auto &ids=jobs[i-G].id;
        int latest[16];
        latest[15]=T;
        for(int m=14;m>=0;m--){
            latest[m]=-1;
            for(int j=0;j<4;j++)if(!(m>>j&1)){
                auto &b=job[ids[j]];
                int last=min(b.last,latest[m|(1<<j)]-b.len);
                if(last>=b.first)latest[m]=max(latest[m],last);
            }
        }
        for(int t=0;t<T;t++){
            vector<tuple<int,int,int,double>> a;
            int n=t?int(layer[t-1].states.size()):1;
            for(int j=0;j<n;j++){
                int q=t?layer[t-1].states[j].state:0;
                int mask=q%16,busy=q/16;
                if(busy){
                    int k=(busy-1)/T,step=(busy-1)%T+1;
                    if(step<job[ids[k]].len){
                        a.emplace_back(q+16,k*T+step/4,j,0.);
                        continue;
                    }
                    mask|=1<<k;
                }
                if(t<latest[mask])a.emplace_back(mask,-1,j,0.);
                for(int k=0;k<4;k++)if(!(mask>>k&1)){
                    auto &b=job[ids[k]];
                    if(t>=b.first&&t<=b.last&&t+b.len<=latest[mask|(1<<k)])
                        a.emplace_back(mask+16*(1+T*k),k*T,j,0.);
                }
            }
            layer[t].build(a);
        }
    }
    void build(int index){
        i=index;if(i<G)unit();else line();
    }
    void recover(Plan &p,int t,int node)const{
        int q=layer[t].states[node].state;
        if(i<G)p.on[i][t]=(q>=0);
        else if(q>=16){
            int k=(q/16-1)/T,step=(q/16-1)%T;
            if(!step)p.start[jobs[i-G].id[k]]=t;
        }
    }
    void change(FastPlan &s,int sign)const{
        if(i<G)s.unit(i,sign);
        else for(int j:jobs[i-G].id)s.batch(j,sign);
    }
    void costs(const FastPlan& s,int t,Costs *v)const{
        int k=0;
        for(int label:layer[t].labels){
            if(label<0)v[k]={};
            else if(i<G)v[k]=s.weights->thermal[i][t][label];
            else{
                int z=i-G,j=jobs[z].id[label/T];
                v[k]={};v[k].add(s.weights->jobPrice[z][t],job[j].power[4*(label%T)]);
            }
            k++;
        }
    }
};

struct Pairs {
    array<Trajectory,G+Z> path;
    static constexpr int N=128;
    static constexpr int M=20;
    struct Parent {unsigned char u,v;};
    vector<Parent> back;
    vector<double> dist;
    void init(){
        int mx=1,l=0;
        for(int i=0;i<G+Z;i++){
            path[i].build(i);
            for(auto &q:path[i].layer){
                mx=max(mx,(int)q.states.size());l=max(l,(int)q.labels.size());
                if(q.states.empty())throw runtime_error("empty states");
            }
        }
        if(mx>N||l>M)throw runtime_error("transition count");
        back.resize(T*mx*mx);dist.resize(mx*mx*2);
    }
    // Joint best response. The joint state space is constructed only
    // for the two graphs in this neighborhood.
    double optimize(FastPlan& s,int i,int j,double temp=0){
        if(i==j)return 0;
        auto &a=path[i],&b=path[j];
        double initial=s.val();
        a.change(s,-1);b.change(s,-1);
        int np=1;
        double *old=dist.data(),*cur=old+dist.size()/2;old[0]=0;
        Parent *trace[T];
        auto ptr=back.data();
        int last=0;
        for(int t=0;t<T;t++){
            auto &la=a.layer[t];auto &lb=b.layer[t];
            Costs va[M],vb[M];
            a.costs(s,t,va);b.costs(s,t,vb);
            double cost[M][M],noise[M];
            for(int k=0;k<(int)lb.labels.size();k++)noise[k]=s.noise(temp);
            float base=s.sum[t].high();
            for(int x=0;x<(int)la.labels.size();x++){
                Costs v=s.sum[t];v.add(va[x]);
                double w=s.noise(temp);
                for(int y=0;y<(int)lb.labels.size();y++)
                    cost[x][y]=(v.with(vb[y])-base)*s.damping+(1.-s.damping)*(va[x].x[0]+vb[y].x[0])+w+noise[y];
            }
            trace[t]=ptr;
            int m=lb.states.size();
            int next=0;
            for(auto &u:la.states){
                auto &c=cost[u.label];
                for(auto &v:lb.states){
                    double best=Inf;
                    Parent prev{};
                    for(int aa=u.first;aa<u.last;aa++){
                        auto &eu=la.incoming[aa];auto row=old+eu.src*np;
                        for(int bb=v.first;bb<v.last;bb++){
                            auto &ev=lb.incoming[bb];
                            double w=row[ev.src]+eu.cost+ev.cost;
                            if(w<best){
                                best=w;
                                prev.u=eu.src;prev.v=ev.src;
                            }
                        }
                    }
                    *ptr++=prev;
                    cur[next++]=best+c[v.label];
                }
            }
            np=m;last=next;swap(old,cur);
        }
        int idx=min_element(old,old+last)-old;
        for(int t=T-1;t>=0;t--){
            int n=b.layer[t].states.size();
            a.recover(s.p,t,idx/n);b.recover(s.p,t,idx%n);
            auto q=trace[t][idx];
            if(t)idx=q.u*b.layer[t-1].states.size()+q.v;
        }
        a.change(s,1);b.change(s,1);
        return initial-s.val();
    }
};
