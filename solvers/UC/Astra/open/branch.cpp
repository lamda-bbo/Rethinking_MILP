#include "bound.hpp"


using Branch=Simplex::Branch;
struct Decisions {
    Branch br;
    int len;
    double score;
};
struct Pseudo {
    double total[2]={};
    int cnt[2]={};
    void update(int k,double d,double frac){
        if(frac<0.01)return;
        total[k]+=max(0.,d)/max(0.1,frac);
        cnt[k]++;
    }
};
struct Tree {
    Problem &P;
    Simplex S;
    vector<Pseudo> pseudo;
    VD scale;
    double best=1e50;
    int count=0,bad=0;
    int nstrong=1,mode=0;
    double deadline=20;
    bool done=false;
    VI latest;
    Tree(Problem& p):P(p),S(p),pseudo(P.G*P.T),scale(P.G){
        for(int a=0;a<P.n;a++)
            for(int k=P.A.ptr[a];k<P.A.ptr[a+1];k++)
                if(P.A.ind[k]<2*P.T) scale[P.group[a]]=max(scale[P.group[a]],P.A.data[k]);
    }
    // Consecutive equal fractional commitments usually represent a single
    // fractional start. Test one representative status for the whole run.
    vector<Decisions> rank(Basis& b){
        auto frac=S.branches(b);
        vector<Decisions> ord;
        for(int i=0;i<(int)frac.size();){
            auto v=frac[i];
            int j=i+1;
            while(j<(int)frac.size() && frac[j].g==v.g && abs(frac[j].value-v.value)<1e-6 && frac[j].t==frac[j-1].t+1)j++;
            if(mode==1)v.t=frac[j-1].t;
            else if(mode!=2)v.t=(v.t+frac[j-1].t)/2;
            auto &ps=pseudo[v.g*P.T+v.t];
            double s=scale[v.g]*sqrt(1.+(j-i)*0.4)*2;
            double down=(s+ps.total[0])/(ps.cnt[0]+1)*v.value;
            double up=(s+ps.total[1])/(ps.cnt[1]+1)*(1-v.value);
            double sc=min(up,down)+0.35*max(up,down);
            if(mode==1)sc=sqrt(up*down+1.)*sqrt(1.+scale[v.g]);
            if(mode==2)sc=(s+1.)*(.15+min(v.value,1.-v.value));
            if(mode==3)sc=(min(up,down)+0.15*max(up,down))*sqrt(1.+j-i);
            ord.push_back({v,j-i,sc});
            i=j;
        }
        sort(ord.begin(),ord.end(),[](auto& x,auto& y){return x.score>y.score;});
        return ord;
    }
    struct Node {
        Basis b;
        vector<Decisions> options;
        double val;
        Node(const Basis& pa):b(pa),val(0){}
    };
    using NP=shared_ptr<Node>;
    NP opt(const Basis& parent,Branch v,int k,int depth){
        if(done)return {};
        NP ch=make_shared<Node>(parent);
        if(v.g>=0&&!S.restrict(ch->b,v.g,Mask(k)<<v.t,Mask(1-k)<<v.t))return {};
        int ret=S.optimize(ch->b,depth?600:2400,best-1e-5);
        if(ret==-3){done=true;return {};}
        if(++count%10==0 && seconds()>deadline)done=true;
        if(ret<0){
            if(bad++<6) logv("lp exception",ret,depth,ch->b.objective(),S.check(ch->b));
            return {};
        }
        double z=ch->val=ch->b.objective();
        if(v.g>=0){
            pseudo[P.T*v.g+v.t].update(k,z-parent.objective(),k?1-v.value:v.value);
        }
        if(!ret || z>=best-1e-5){
            return {};
        }
        if(depth<2 || best-z<20000)S.reduce(ch->b,best-z);
        ch->options=rank(ch->b);
        if(ch->options.empty()){
            VI sol;
            // A reference column may have weight zero at a degenerate
            // optimum. Choose a maximum-weight basic trajectory in each group.
            auto plans=ch->b.ref;
            VD weight(P.G);
            for(int g=0;g<P.G;g++)weight[g]=1.-S.sum[g];
            for(int i=0;i<P.m;i++){
                auto &x=ch->b.extra[i];
                if(x.kind==ALT && S.theta[i]>weight[x.id]){
                    plans[x.id]=x.plan;
                    weight[x.id]=S.theta[i];
                }
            }
            for(auto &p:plans)for(int a:p->arcs)sol.push_back(P.id[a]);
            best=z;
            latest.swap(sol);
            return {};
        }
        return ch;
    }
    pair<NP,NP> children(NP nd,int depth){
        auto &ord=nd->options;
        double score=-1,z=nd->val;
        pair<NP,NP> result;
        int tried=0;
        for(auto &dec:ord){
            Branch br=dec.br;
            auto lo=opt(nd->b,br,0,depth+1);
            auto hi=opt(nd->b,br,1,depth+1);
            if(!lo||!hi)return {lo,hi};
            if(hi->val<lo->val)swap(lo,hi);
            double merit=max(.1,lo->val-z)*max(.1,hi->val-z);
            if(merit>score){result={lo,hi};score=merit;}
            ++tried;
            if(tried>=nstrong || (tried>=1 && dec.score<.35*ord[0].score))break;
        }
        return result;
    }
    void dfs(NP nd,int depth=0){
        if(!nd||nd->val>=best-1e-5||done)return;
        // Keep the depth-first stack within the memory allowance even
        // after many security cuts have been generated.
        if((double)depth*P.m*P.m>90e6 || depth>4000){bad++;return;}
        auto x=children(nd,depth);
        dfs(x.first,depth+1);
        dfs(x.second,depth+1);
    }
    void run(int strong,double limit){
        deadline=seconds()+limit;
        S.deadline=deadline;
        nstrong=max(strong,1);
        mode=max(-strong,0);
        Basis b(P);
        if(!S.begin(b))return;
        auto par=opt(b,{-1,-1,0},0,0);
        if(!par)return;
        dfs(par);
    }
};

extern "C" int solve_tree(void** data, double limit, double cutoff, int strong,
                           int* answer, double* stats){
    try {
        startTime=Clock::now();
        Problem prob;
        prob.init(data);
        Tree tree(prob);
        tree.best=cutoff;
        tree.run(strong,limit);
        for(int i:tree.latest)answer[i]=1;
        stats[0]=tree.best;
        stats[1]=tree.count;
        stats[2]=tree.S.pivots;
        stats[3]=tree.bad;
        return (tree.done || tree.bad || !tree.count)?0:1;
    } catch(const exception &e){
        cerr<<"Search error "<<e.what()<<'\n';
        return -1;
    }
}
