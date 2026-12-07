#include "../peak_timing_math.h"
#include <iostream>
#include <random>
using namespace tctscan::timing;
int main(){try{
    std::mt19937 random(1729);std::normal_distribution<double> normal(0,1);
    double sampleSS=0,fitSS=0;int good=0;
    for(int k=0;k<100;++k){double center=5.+k*.001;std::vector<float> v(101);for(int i=0;i<=100;++i)v[i]=.001-.02*std::exp(-.5*std::pow((i*.1-center)/.35,2));
        auto r=analyze(v,0,1e-10,false,{0,2},{3,7});
        tctscan::require(r.fit_ok,"Noiseless fit failed");tctscan::require(std::abs(r.p[2]-center)<.001,"Center bias >0.01dt");tctscan::require(std::abs(r.tmin-center)<=.050001,"Sample quantization");
        for(auto& x:v)x+=normal(random)*.0002;
        r=analyze(v,0,1e-10,false,{0,2},{3,7});if(r.primary){sampleSS+=std::pow(r.tmin-center,2);fitSS+=std::pow(r.p[2]-center,2);++good;}
    }
    tctscan::require(good>90&&fitSS<sampleSS,"Noisy center precision check");
    std::vector<float> flat(101,0);auto r=analyze(flat,0,1e-10,false,{0,2},{3,7});tctscan::require(!r.primary&&r.ties==41,"Flat/tied handling");
    r=analyze(flat,0,1e-10,false,{-1,2},{3,7});tctscan::require(r.reason=="window_outside_record","Outside window");
    std::vector<float> v(101);for(int i=0;i<=100;++i)v[i]=-.02*std::exp(-.5*std::pow((i*.1-5.03)/.35,2));
    r=analyze(v,0,1e-10,true,{0,2},{3,7});tctscan::require(r.fit_ok&&!r.primary,"Clipped exclusion");
    r=analyze(v,0,1e-10,false,{0,2},{5,7});tctscan::require(!r.fit_ok&&r.edge,"Edge handling");
    std::cout<<"PASS 100 phases, fixed seed noise, flat/ties, window, clipped, edge; noisy valid="<<good<<" sample_RMSE_ns="<<std::sqrt(sampleSS/good)<<" fit_RMSE_ns="<<std::sqrt(fitSS/good)<<'\n';return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
