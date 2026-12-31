#pragma once

// For other bin counts, dimensions or asymmetric coefficients, work
// directly with the original loads. Try new greedy orders and improve
// them with single moves and exchanges, penalizing capacity violations.
static void generalSearch(double stop) {
    const auto& a=input;
    vector<int> order(a.n),where(a.n);
    iota(order.begin(),order.end(),0);
    vector<vector<double>> load(a.bins,vector<double>(a.dims)),used=load;
    auto adjust=[&](int b,int i,int sign){
        const auto& t=a.bin[b].item[i];
        for(int d=0;d<a.dims;d++) {
            load[b][d]+=t.load[d]*sign;
            used[b][d]+=t.supply[d]*sign;
        }
    };
    auto energy=[&](double smooth){
        double cost=0;
        for(int d=0;d<a.dims;d++) {
            double peak=0;
            for(int b=0;b<a.bins;b++) {
                const auto& z=a.bin[b];
                double v=z.target[d]-load[b][d];
                peak=max(peak,v);
                cost+=z.price[d]*max(v,0.)+smooth*v*v;
                cost+=1.e6*(max(0.,used[b][d]-z.cap[d])+max(0.,v-z.upper[d]));
            }
            cost+=peak*a.mxprice[d]+1.e6*max(0.,peak-a.mxupper[d]);
        }
        return cost;
    };
    auto submit=[&](){
        Solution s(a.bins);
        for(int i=0;i<a.n;i++) s[where[i]].push_back(i);
        offer(s);
    };
    do {
        shuffle(order.begin(),order.end(),rng);
        for(int b=0;b<a.bins;b++) {
            fill(load[b].begin(),load[b].end(),0.);
            fill(used[b].begin(),used[b].end(),0.);
        }
        for(int i:order) {
            int choice=-1;
            double value=1e100;
            for(int b=0;b<a.bins;b++) {
                const auto& z=a.bin[b];
                const auto& t=z.item[i];
                if(t.name.empty()) continue;
                double delta=0;
                for(int d=0;d<a.dims;d++) {
                    delta+=t.load[d]*(t.load[d]+2*(load[b][d]-z.target[d]));
                    delta+=1.e6*max(0.,used[b][d]+t.supply[d]-z.cap[d]);
                }
                if(delta<value) {value=delta;choice=b;}
            }
            if(choice<0) return;
            adjust(choice,i,1);
            where[i]=choice;
        }
        submit();
        if(a.bins==1) return;
        double temp=1.5;
        for(int epoch=0;epoch<70 && now()<stop;epoch++) {
            double smooth=epoch>=58?0.:temp*120.;
            double current=energy(smooth);
            double low=energy(0.);
            for(int k=0;k<1000;k++) {
                int i=rng()%a.n,j=rng()%a.n;
                int b=where[i],c=where[j];
                bool exchange=rng()%3;
                if(!exchange) c=rng()%a.bins;
                if(b==c || a.bin[c].item[i].name.empty() || (exchange && a.bin[b].item[j].name.empty())) continue;
                auto move=[&](int sign) {
                    adjust(b,i,-sign); adjust(c,i,sign);
                    if(exchange) {adjust(b,j,sign); adjust(c,j,-sign);}
                };
                move(1);
                double cand=energy(smooth);
                if(cand<=current || (cand-current<50*temp && generate_canonical<double,53>(rng)<exp((current-cand)/temp))) {
                    where[i]=c;
                    if(exchange) where[j]=b;
                    current=cand;
                    double obj=energy(0.);
                    if(obj<low-1.e-10) {low=obj; submit();}
                } else move(-1);
            }
            temp*=.88;
        }
    } while(now()<stop && best>1.e-12);
}
