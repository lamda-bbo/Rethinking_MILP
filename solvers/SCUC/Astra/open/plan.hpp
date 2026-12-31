#pragma once
#include "lp.hpp"

// Coarse scheduling LP for evaluating alternative factory timetables.
// Flexible thermal capacity is pooled by zone, including a stock of
// shutdown capacity available for hot restart.
constexpr int HH=T/4;
template<class A> using Hours=array<A,HH>;
struct Plan:LP {
    Zones<Hours<Aff>> pool;
    Hours<Aff> r,d;
    Zones<Hours<int>> balance;
    Hours<int> ups,dns;
    Zones<Hours<double>> load;
    Hours<double> rup,rdn;
    Zones<Hours<int>> th;
    array<int,G> coal{};
    array<Day<int>,B> startCol;
    Zones<Hours<Aff>> gas;
    bool free;
    // The four blocks have different effects on the provision of reserve.
    void stack(int z,int h,const Unit&u,const Aff&on,const Aff&change,double adj=0){
        double f=1./u.cap;
        double lo=u.pm*f,hi=1.-lo;
        double w=u.res*f,ku=(u.knee-u.pm)*f;
        double width[]={w,ku-w,hi-ku-w,w};
        double q=0;
        pool[z][h].add(on,lo);
        cost(on,f*u.fuel(u.pm));
        r[h].add(on,w).add(change,-.25*w);
        for(int k=0;k<4;k++){
            double startCap=0;
            for(int i=0;i<4;i++)startCap+=.25*clamp(i*u.ramp*f-q,0.,width[k]);
            int j=var((k<2?u.a0:u.a1)+adj);
            le(Aff().term(j).add(on,-width[k]).add(change,width[k]-startCap));
            pool[z][h].term(j);
            if(k==0)d[h].term(j);
            if(k==3)r[h].term(j,-1);
            q+=width[k];
        }
    }
    void base(int z){
        int f=-1;
        double cap=0,a0=0,a1=0,b0=0;
        for(int g=0;g<G;g++)if(gen[g].z==z && gen[g].mint==24){
            auto& u=gen[g];
            if(count(u.fixed.begin(),u.fixed.end(),0)){
                int off=find(u.fixed.begin(),u.fixed.end(),0)-u.fixed.begin(),end=off;
                while(end<T && u.fixed[end]==0)++end;
                double start=(end-off<u.window?u.hot:u.cold);
                lp.offset_+=u.stop;
                int restart=coal[g]=var(start/u.cap,u.cap);
                for(int h=0;h<HH;h++){
                    if(h*4<off)stack(z,h,u,u.cap,(h+1)*4==off?u.cap:0.);
                    else if(h*4>=end)stack(z,h,u,Aff().term(restart),h*4==end?Aff().term(restart):Aff());
                }
            }else{
                cap+=u.cap;a0+=u.cap*u.a0;a1+=u.cap*u.a1;b0+=u.b0;
                f=g;
            }
        }
        if(f<0)return;
        Unit u=gen[f];u.a0=a0/cap;u.a1=a1/cap;u.b0=b0*u.cap/cap;
        for(int h=0;h<HH;h++)stack(z,h,u,cap,0.);
    }
    void flexible(int z){
        int f=-1;
        double cap=0,initial=0,a0=0,a1=0,b0=0;
        for(int g=0;g<G;g++)if(gen[g].z==z && gen[g].mint==12){
            auto &u=gen[g];f=g;
            cap+=u.cap;initial+=u.initial*u.cap;a0+=u.a0*u.cap;a1+=u.a1*u.cap;b0+=u.b0;
        }
        auto u=gen[f];u.a0=a0/cap;u.a1=a1/cap;u.b0=b0*u.cap/cap;
        Hours<Aff> v,w,hot;
        auto &on=gas[z];
        double stop=u.stop/u.cap,cold=u.cold/u.cap,warm=u.hot/u.cap;
        for(int h=0;h<HH;h++){
            on[h]=variable(0,cap);
            v[h]=variable(cold,cap);w[h]=variable(stop,cap);
            if(h>=3){
                hot[h]=variable(warm-cold,cap);
                le(Aff(hot[h]).add(v[h],-1));
                Aff a;
                for(int i=h;i>=3;i--){
                    a.add(hot[i]);
                    if(i>3 && i%4!=0 && h!=i)continue;
                    Aff b(a);
                    for(int j=max(0,i-7);j<=h-3;j++)b.add(w[j],-1);
                    le(move(b));
                }
            }
            Aff logic(on[h]);logic.add(v[h],-1).add(w[h]);
            if(h)logic.add(on[h-1],-1);
            eq(logic,h?0:initial);
            Aff mu,md;
            for(int i=max(0,h-2);i<=h;i++)mu.add(v[i]),md.add(w[i]);
            le(mu.add(on[h],-1));le(md.add(on[h]),cap);
        }
        for(int h=0;h<HH;h++){
            Aff sw(v[h]);if(h+1<HH)sw.add(w[h+1]);
            stack(z,h,u,on[h],sw,-.3);
        }
        // At initial shutdown the generator ramps down over the first
        // two quarter hours.
        pool[z][0].add(w[0],.2575);
        r[0].add(w[0],.032);
        cost(w[0],.5*u.fuel(u.cap*.515)/u.cap);
    }
    void storage(int z){
        double init=batCap*.5;
        Aff prev(init);
        for(int h=0;h<HH;h++){
            int c=var(1,batMax),p=var(1,batMax);
            int e=var(0,batCap,h==HH-1?init:0);
            eq(Aff().term(e).add(prev,-1).term(c,-4*effIn[z]).term(p,4*effOut[z]));
            le(Aff().term(c).term(p),batMax);
            pool[z][h].term(p).term(c,-1);
            int ur=var(0,batMax),dr=var(0,batMax);
            le(Aff().term(ur).term(p),batMax);
            le(Aff().term(dr).term(c),batMax);
            le(Aff().term(ur,effOut[z]).term(e,-1));
            le(Aff().term(dr,effIn[z]).term(e),batCap);
            r[h].term(ur);d[h].term(dr);
            prev=Aff().term(e);
        }
    }
    void jobs(){
        Zones<Hours<Aff>> busy;
        for(int j=0;j<B;j++){
            auto&b=job[j];
            Aff sum;
            startCol[j].fill(-1);
            for(int s=b.first;s<=b.last;s+=4){
                int k=startCol[j][s]=var(0,1);
                sum.term(k);
                for(int t=s;t<s+b.dur;t+=4){
                    double p=b.load[s][t];int h=t/4;
                    busy[b.z][h].term(k);
                    pool[b.z][h].term(k,-p);
                    r[h].term(k,-b.upRate*p);d[h].term(k,-b.downRate*p);
                }
            }
            eq(sum,1);
        }
        for(int z=0;z<Z;z++)for(auto &a:busy[z])if(a.size()>1)le(a,1);
        for(int i=0;i<B;i++)for(int j=0;j<B;j++){
            auto &a=job[i],&b=job[j];if(a.z!=b.z||i==j||b.first+b.dur<=a.last)continue;
            for(int t=b.first;t<a.last+a.dur;t+=4){
                Aff x;
                for(int s=b.first;s<=min(t,b.last);s+=4)x.term(startCol[j][s]);
                for(int s=a.first;s<=min(t-a.dur,a.last);s+=4)x.term(startCol[i][s],-1);
                le(x);
            }
        }
    }
    void create(bool variableJobs,double bias=.36){
        free=variableJobs;
        if(free)jobs();
        coal.fill(-1);
        for(int z=0;z<Z;z++){
            base(z);flexible(z);storage(z);
            for(int h=0;h<HH;h++){
                th[z][h]=var(0,z?3141.59265:0,z?-3141.59265:0);
                double a=0;
                for(int t=h*4;t<h*4+4;t++)a+=.25*curtMax[z][t];
                int q=var(103);
                pool[z][h].term(q).term(var(4*curtCost,a),-1).term(var(80),-1);
                r[h].term(q,.05);d[h].term(q,.08);
            }
        }
        for(int h=0;h<HH;h++){
            array<Aff,L> f;
            for(int l=0;l<L;l++){
                auto &b=net.line[l];
                f[l].term(th[b.u][h],b.gain).term(th[b.v][h],-b.gain);
                pool[b.u][h].add(f[l],-1);pool[b.v][h].add(f[l]);
            }
            for(auto &a:net.security){
                Aff c;
                for(int l=0;l<L;l++)if(a[l])c.add(f[l],a[l]);
                row(move(c),-1000,1000);
            }
            double avg=0,mx=-INF,ru=0,rd=0;
            for(int t=4*h;t<4*h+4;t++){
                double da=0;
                for(int z=0;z<Z;z++)da+=demand[z][t]-hydro[z][t];
                avg+=da*.25;mx=max(mx,da);
                ru+=.25*reqUp[t];rd+=.25*reqDn[t];
            }
            for(int z=0;z<Z;z++){
                double da=0;
                for(int t=h*4;t<h*4+4;t++)da+=.25*(demand[z][t]-hydro[z][t]);
                balance[z][h]=eq(pool[z][h],da);load[z][h]=da-pool[z][h].c;
            }
            ups[h]=ge(r[h].term(var(90)),ru+(mx-avg)*bias);
            dns[h]=ge(d[h].term(var(90)),rd);
            rup[h]=ru+(mx-avg)*bias-r[h].c;rdn[h]=rd-d[h].c;
        }
        build();
    }
    bool set(const Batch &x){
        auto v=load;
        auto ru=rup,rd=rdn;
        for(int j=0;j<B;j++){
            auto &b=job[j];int s=x[j];
            for(int t=s;t<s+b.dur;t++){
                int h=t/4;
                double p=.25*b.load[s][t];
                v[b.z][h]+=p;ru[h]+=b.upRate*p;rd[h]+=b.downRate*p;
            }
        }
        auto& l=hs.getLp();
        for(int h=0;h<HH;h++){
            for(int z=0;z<Z;z++){
                int i=balance[z][h];double p=v[z][h];
                if(abs(p-l.row_lower_[i])>1.e-7)hs.changeRowBounds(i,p,p);
            }
            if(abs(ru[h]-l.row_lower_[ups[h]])>1.e-7)hs.changeRowBounds(ups[h],ru[h],INF);
            if(abs(rd[h]-l.row_lower_[dns[h]])>1.e-7)hs.changeRowBounds(dns[h],rd[h],INF);
        }
        return run();
    }
};
