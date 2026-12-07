#include "../average_math.h"
#include <functional>
#include <iostream>
using namespace tctscan;
void near(double got,double want,double tolerance=1e-12) {
    require(std::abs(got-want)<=tolerance,"Expected "+std::to_string(want)+", got "+std::to_string(got));
}
void rejects(const std::function<void()>& f) {
    try { f(); } catch(const std::runtime_error&) { return; }
    throw std::runtime_error("Expected rejection");
}
int main() {
    try {
        Shot one{4.795021738747315e-8,1.000000013351432e-10,{0,1,4,9,16},true};
        for(auto mode:{Alignment::Trigger,Alignment::SampleIndex}) {
            auto a=averageWaveforms({one},mode);require(a.time_s.size()==5,"N=1 endpoint lost");
            for(size_t i=0;i<5;++i) {near(a.time_s[i],one.t0_s+i*one.dt_s,1e-22);near(a.voltage_V[i],one.voltage_V[i],0);}
            require(a.n_used==1&&a.n_clipped==1,"Incorrect counters");
        }
        // Known continuous line V=2*t+3 sampled on two shifted grids.
        Shot a{0,1,{3,5,7,9,11},false},b{0.25,1,{3.5,5.5,7.5,9.5,11.5},true};
        auto line=averageWaveforms({a,b},Alignment::Trigger);
        require(line.time_s.size()==4,"Incorrect common interval");
        for(size_t i=0;i<4;++i) {near(line.time_s[i],0.25+i);near(line.voltage_V[i],2*line.time_s[i]+3);}
        near(line.t0_min_s,0);near(line.t0_max_s,0.25);require(line.n_used==2&&line.n_clipped==1,"Counter mismatch");
        auto indexed=averageWaveforms({a,b},Alignment::SampleIndex);
        require(indexed.time_s.size()==5,"Index averaging lost samples");
        for(size_t i=0;i<5;++i) {near(indexed.time_s[i],0.125+i);near(indexed.voltage_V[i],3.25+2*i);}
        auto constant=averageWaveforms({Shot{0,1,{7,7,7},false},Shot{0.9,1,{7,7,7},false}},Alignment::Trigger);
        for(double v:constant.voltage_V)near(v,7,0);
        rejects([&]{averageWaveforms({},Alignment::Trigger);});
        rejects([&]{averageWaveforms({a,Shot{10,1,{1,2,3,4,5},false}},Alignment::Trigger);});
        rejects([&]{averageWaveforms({a,Shot{0,2,{1,2,3,4,5},false}},Alignment::Trigger);});
        rejects([&]{averageWaveforms({a,Shot{0,1,{1,2},false}},Alignment::Trigger);});
        rejects([&]{averageWaveforms({Shot{0,1,{0,std::numeric_limits<float>::quiet_NaN()},false}},Alignment::Trigger);});
        std::cout<<"PASS: N=1, endpoints, known shifted linear/constant signals, sample-index mean, counters, invalid inputs\n";
        return 0;
    } catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
}
