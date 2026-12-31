#pragma once
#include "slot.h"

// Recombine two complete schedules. Use one bit for each alternative
// while its periods are being scanned. Once its last contribution has
// been made the bit is minimized out, freeing it for a later decision.
struct Crossover {
    static constexpr int width=11;
    struct Change {int id,l,r,bit;double cost;};
    struct Label{
        double score;
        bitset<G+J> picked;
    };
    Label d[1<<width];
    double price[1<<width];
    Costs delta[width];
    double damping;
    void enumerate(int mask,int rem,const Costs& s){
        if(!rem){price[mask]=s.high()*damping+s.x[0]*(1.-damping);return;}
        int bit=rem&-rem;
        enumerate(mask,rem-bit,s);
        Costs y=s;y.add(delta[__builtin_ctz(bit)]);
        enumerate(mask+bit,rem-bit,y);
    }
    double transition(const Plan &p,int i){
        double v=p.unitCost(i);
        return v-count(p.on[i].begin(),p.on[i].end(),1)*gen[i].cost(gen[i].lo);
    }
    Plan run(const FastPlan& f,const Plan &donor,int cap=10,double noise=0){
        auto &p=f.p;
        auto &s=*f.weights;
        Envelope a,b;
        a.init(p);b.init(donor);
        vector<Change> all,live;
        for(int i=0;i<G;i++)if(p.on[i]!=donor.on[i]){
            int l=0,r=T-1;
            while(a.state[i][l]==b.state[i][l])l++;
            while(a.state[i][r]==b.state[i][r])r--;
            all.push_back({i,l,r,0,transition(donor,i)-transition(p,i)});
        }
        for(int i=0;i<J;i++)if(p.start[i]!=donor.start[i]){
            int l=min(p.start[i],donor.start[i]),r=max(p.start[i],donor.start[i])+job[i].len-1;
            all.push_back({G+i,l,r,0,0});
        }
        shuffle(all.begin(),all.end(),rng);
        int overlap[T]{};
        for(auto c:all){
            if(*max_element(overlap+c.l,overlap+c.r+1)>=cap)continue;
            for(int t=c.l;t<=c.r;t++)++overlap[t];
            c.cost+=noise*(rand01()+rand01()-1.);
            live.push_back(c);
        }
        if(live.empty())return p;
        int active=0,forward[T]{};
        int id[G+J]{};
        for(int t=0;t<T;t++){
            for(auto &q:live)if(q.l==t){
                q.bit=(~active)&(active+1);active|=q.bit;id[q.id]=q.bit;
            }
            forward[t]=active;
            for(auto &q:live)if(q.r==t)active^=q.bit;
        }
        // If the new start of one job overlaps the old start of another,
        // changing the former requires changing the latter too.
        array<vector<pair<int,int>>,T> requiresSwitch;
        for(int j=0;j<J;j++)if(id[G+j])for(int k:jobs[job[j].z].id)if(k!=j){
            int t=max(donor.start[j],p.start[k]);
            if(t<min(donor.start[j]+job[j].len,p.start[k]+job[k].len))
                requiresSwitch[t].emplace_back(id[G+j],id[G+k]);
        }
        d[0]={0,{}};
        damping=f.damping;
        active=0;
        for(int t=0;t<T;t++)if(forward[t]){
            int changed=0;
            for(auto &q:live)if(q.l<=t&&t<=q.r){
                int i=q.id,h=q.bit;
                if(q.l==t){
                    int m=active;
                    while(true){
                        auto v=d[m];
                        v.score+=q.cost;v.picked[i]=1;
                        d[m|h]=v;
                        if(!m)break;
                        m=(m-1)&active;
                    }
                    active|=h;
                }
                auto& dc=delta[__builtin_ctz(h)];
                dc={};
                if(i<G){
                    int x=a.state[i][t],y=b.state[i][t];if(x==y)continue;
                    if(x>=0)dc.add(s.thermal[i][t][x],-1);
                    if(y>=0)dc.add(s.thermal[i][t][y],1);
                }else{
                    i-=G;auto &j=job[i];
                    int x=t-p.start[i],y=t-donor.start[i];
                    double v=(y>=0&&y<j.len?j.power[y]:0.)-(x>=0&&x<j.len?j.power[x]:0.);
                    if(!v)continue;
                    dc.add(s.jobPrice[j.z][t],v);
                }
                changed|=h;
            }
            if(changed){
                enumerate(0,changed,f.sum[t]);
                for(int m=active;m;m=(m-1)&active)d[m].score+=price[m&changed]-price[0];
            }
            for(auto [x,y]:requiresSwitch[t])
                for(int m=active;m;m=(m-1)&active)if((m&x)&&!(m&y))d[m].score=Inf;
            for(auto &q:live)if(q.r==t){
                int h=q.bit;active^=h;
                int m=active;
                while(true){
                    if(d[m+h].score<d[m].score-1.e-7)d[m]=d[m+h];
                    if(!m)break;
                    m=(m-1)&active;
                }
            }
        }
        Plan out=p;
        for(int i=0;i<G;i++)if(d[0].picked[i])out.on[i]=donor.on[i];
        for(int j=0;j<J;j++)if(d[0].picked[G+j])out.start[j]=donor.start[j];
        return out;
    }
};
