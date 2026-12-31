#pragma once
#include "heavy.hpp"
#include "residues.hpp"
#include <atomic>
#include <mutex>

inline int countBits(Mask x){
    return popcount(uint64_t(x)) + popcount(uint64_t(x>>64));
}
inline int firstBit(Mask x){
    return uint64_t(x) ? countr_zero(uint64_t(x)) : 64+countr_zero(uint64_t(x>>64));
}

struct Balance {
    const Instance& in;
    Anchor anchor;
    vector<int> ids;
    Mask all=0;
    atomic<double> best{INF};
    vector<Mask> packing;
    mutex writer;
    double scale,floorError=0;
    V avg,slack,target;
    Balance(const Instance& in,const Anchor& a):in(in),anchor(a) {
        Mask used=0;
        for(auto m:a.bins) used|=m;
        for(int i=0;i<in.n;i++) if(!(used&bitFor(i))) {
            ids.push_back(i);
            all|=bitFor(i);
        }
        avg=a.state.remaining/in.m;
        slack=a.state.worst.cmax(avg)-avg;
        target=V(1)-avg;
        scale=in.c.sum()/3;
        if(in.m==5) for(int k=0;k<3;k++) if(slack[k]<1e-6) {
            double cap=minLoadCap(in,ids,k);
            floorError+=max(0.,target[k]-slack[k]-cap)*in.c[k]/scale;
        }
        cerr<<"Grid bound "<<1e6*floorError<<"\n";
    }
    V sum(Mask m) const {
        V s;
        while(m) {
            int i=firstBit(m);
            s+=in.w[i];
            m&=m-1;
        }
        return s;
    }
    // Penalty beyond the divisible lower bound from the total deficit.
    double extra(V x) const {
        V q;
        for(int i=0;i<3;++i) q[i]=avg[i]>=0 ? x[i]-avg[i] : avg[i]-x[i];
        return q.pos().dot(in.p)/scale;
    }
    double error(V mx,double plus) const {
        return (mx-slack).pos().dot(in.c)/scale + plus;
    }
    bool offer(const vector<Mask>& bins) {
        V mx;
        double plus=0;
        for(auto b:bins){
            V x=sum(b)-target;
            mx=mx.cmax(V()-x);
            plus+=extra(x);
        }
        double v=error(mx,plus);
        lock_guard<mutex> lock(writer);
        if(v>=best-1e-13) return false;
        best=v;
        packing=bins;
        cerr.precision(11);
        cerr<<"best "<<anchor.cost+v*scale<<" error "<<1e6*v<<" @ "<<seconds()<<"\n";
        vector<int> index(in.n,-1);
        auto add=[&](Mask b,int j) {
            while(b){
                index[firstBit(b)]=j;
                b&=b-1;
            }
        };
        for(int j=0;j<in.h;j++) add(anchor.bins[j],j);
        for(int j=0;j<in.m;j++) add(bins[j],in.h+j);
        for(int i:index) cout<<i<<' ';
        cout<<endl;
        return true;
    }
    void initial(){
        vector<V> s(in.m);
        vector<Mask> bins(in.m);
        auto ord=ids;
        sort(ord.begin(),ord.end(),[&](int i,int j){return in.w[i].sum()>in.w[j].sum();});
        for(int i:ord){
            int j=0;
            for(int k=1;k<in.m;k++) if(s[k].dot(in.w[i])<s[j].dot(in.w[i])) j=k;
            bins[j]|=bitFor(i);
            s[j]+=in.w[i];
        }
        offer(bins);
    }
};

struct Quant {
    int64_t x,y,z;
    Quant()=default;
    Quant(V v,V scale):x(llround(v[0]*scale[0])),y(llround(v[1]*scale[1])),z(llround(v[2]*scale[2])){}
    Quant(int64_t x,int64_t y,int64_t z):x(x),y(y),z(z){}
    Quant operator+(Quant a) const {return {x+a.x,y+a.y,z+a.z};}
    Quant operator-(Quant a) const {return {x-a.x,y-a.y,z-a.z};}
    uint64_t hash() const {
        return (x>>16)*0xcc319b036d347fcdULL + (y>>16)*0x3710b7e41298f6afULL + (z>>16)*0x94d049bb133111ebULL;
    }
};
inline V makeScale(V size) {
    return {65536/max(1e-12,size[0]),65536/max(1e-12,size[1]),65536/max(1e-12,size[2])};
}
