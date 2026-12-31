#pragma once
#include "lp.hpp"

extern double bestCost;
void save(Dispatch &d);

// Resolve the disjunctions in a fixed-schedule dispatch. If all conflicts
// are gone, the charge/discharge flags can be recovered from the LP.
struct Finish:Dispatch {
    double stopAt=0;
    int nodes=0;
    struct Conflict{
        double score=0;
        array<int,4> first{},second{};
        int count=0;
    };
    bool visit(){
        if(++nodes>1500 || left()<1. || elapsed()>stopAt || !solve())return false;
        double bound=obj();
        if(bound>=bestCost-.01 || slackSum()>1.e-5)return true;
        const double eps=2.e-7;
        Conflict c;
        auto &a=x();
        for(int z=0;z<Z;z++)for(int h=0;h<T;h+=4){
            double sc=0,sd=0;
            Conflict hour;
            for(int t=h;t<h+4;t++){
                auto &b=battery[z][t];
                double ch=a[b.ch],dis=a[b.dis];
                sc+=ch;sd+=dis;
                dec.mode[z][t]=ch>eps?1:dis>eps?-1:0;
                hour.first[t-h]=b.ch;hour.second[t-h]=b.dis;
                for(int k:{0,1}){
                    int i=k?b.dis:b.ch,j=k?b.dn:b.up;
                    if(min(a[i],a[j])<=eps)continue;
                    double score=1.+min(a[i],a[j]);
                    if(score>c.score){
                        c.score=score;c.count=1;c.first[0]=i;c.second[0]=j;
                        if(a[i]>a[j])swap(c.first[0],c.second[0]);
                    }
                }
            }
            if(min(sc,sd)>eps){
                hour.score=batMax+min(sc,sd);
                hour.count=4;
                if(sc>sd)swap(hour.first,hour.second);
                if(hour.score>c.score)c=hour;
            }
        }
        if(c.count==0){
            save(*this);
            return true;
        }
        for(auto js:{c.first,c.second}){
            double hi[4];
            for(int i=0;i<c.count;i++){
                hi[i]=hs.getLp().col_upper_[js[i]];
                if(hi[i]>0)fix(js[i],0);
            }
            if(!visit())return false;
            for(int i=0;i<c.count;i++)if(hi[i]>0)bounds(js[i],0,hi[i]);
            if(bound>=bestCost-.01)break;
        }
        return true;
    }
    void runFinal(Decisions d,double duration){
        stopAt=elapsed()+duration;
        for(auto&a:d.mode)a.fill(2);
        create(d);
        double old=bestCost;
        for(int j:artificial)lp.col_cost_[j]=1.e5;
        bool closed=visit();
        logmsg("Battery branching %d nodes, gain %.2f, completed %d",nodes,old-bestCost,int(closed));
    }
};
