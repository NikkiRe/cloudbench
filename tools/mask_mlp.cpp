// Train a small categorical occupancy predictor on aggregated context counts.
// stdin: depth, parent class, previous class, mask, frequency.
// stdout: little-endian uint16 frequencies summing to 4096 per context.
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <numeric>
#include <random>
#include <vector>
int main() {
    constexpr int C=21*5*4,H=16,K=255,F=21+5+4;
    std::vector<std::array<int,K>> counts(C);
    int d,p,s,m,n;
    while(std::cin>>d>>p>>s>>m>>n) counts.at((d*5+p)*4+s).at(m-1)+=n;
    std::mt19937 rng(31);
    std::normal_distribution<double> init(0,.15);
    double hidden[F][H], output[H][K],bias[K]={};
    for(auto& row:hidden) for(auto& x:row)x=init(rng);
    for(auto& row:output) for(auto& x:row)x=init(rng);
    std::vector<int> order(C);
    std::iota(order.begin(),order.end(),0);
    for(int epoch=0;epoch<=200;++epoch){
        bool emit=epoch==200;
        if(emit)std::sort(order.begin(),order.end());
        else std::shuffle(order.begin(),order.end(),rng);
        for(int c:order){
            int features[]={c/20,21+(c/4)%5,26+c%4};
            int total=std::accumulate(counts[c].begin(),counts[c].end(),0);
            if(!total && !emit)continue;
            double h[H]={},prob[K],grad[H]={};
            for(int j=0;j<H;++j){
                for(auto f:features)h[j]+=hidden[f][j];
                h[j]=std::tanh(h[j]);
            }
            for(int k=0;k<K;++k){
                prob[k]=bias[k];
                for(int j=0;j<H;++j)prob[k]+=h[j]*output[j][k];
            }
            double peak=*std::max_element(prob,prob+K),sum=0;
            for(auto& v:prob){v=std::exp(v-peak);sum+=v;}
            for(auto& v:prob)v/=sum;
            if(emit){
                std::array<int,K> freq,idx;
                std::iota(idx.begin(),idx.end(),0);
                for(int k=0;k<K;++k)freq[k]=1+int(prob[k]*(4096-K));
                std::stable_sort(idx.begin(),idx.end(),[&](int a,int b){
                    return prob[a]*(4096-K)-freq[a]>prob[b]*(4096-K)-freq[b];
                });
                int rest=4096-std::accumulate(freq.begin(),freq.end(),0);
                for(int i=0;i<rest;++i)++freq[idx[i]];
                for(int v:freq){std::cout.put(v&255);std::cout.put(v>>8);}
                continue;
            }
            double rate=.08*std::min(3.,std::sqrt(total/1000.))/(1+epoch*.007);
            for(int k=0;k<K;++k){
                double error=(counts[c][k]+.02)/(total+.02*K)-prob[k];
                bias[k]+=rate*error;
                for(int j=0;j<H;++j){
                    grad[j]+=output[j][k]*error;
                    output[j][k]+=rate*h[j]*error;
                }
            }
            for(auto f:features)for(int j=0;j<H;++j)
                hidden[f][j]+=rate*(1-h[j]*h[j])*grad[j];
        }
    }
}
