#include "../scan_amplitude_math.h"
#include <functional>
#include <iostream>
using namespace tctscan;
void near(double a,double b,double eps=1e-11){require(std::abs(a-b)<=eps,"Unexpected numerical result");}
void rejects(const std::function<void()>& f){try{f();}catch(const std::runtime_error&){return;}throw std::runtime_error("Expected rejection");}
Average wave(std::initializer_list<double> mv){Average a;size_t i=0;for(auto v:mv){a.time_s.push_back(i++*1e-9);a.voltage_V.push_back(v*1e-3);}return a;}
int main(){
    try {
        require(scanAxis("/moved/run_1dX")=='X',"X source detection failed");
        require(scanAxis("C:\\data\\run_1dy\\")=='Y',"Windows/case source detection failed");
        require(scanAxis("run_1dZ")=='Z',"Z source detection failed");
        for(auto s:{"run_2dXY","run_2dYX","run_2dXZ","run_1dXY","run_1dX_extra","","/tmp/1dX/run_2dXY"})rejects([&]{scanAxis(s);});
        auto order=sortedScanPositions({{0,-80,0},{-10,-80,1},{-20,-80,2}},'X');
        require(order==std::vector<size_t>({2,1,0}),"Coordinate sort or Z compensation failed");
        require(sortedScanPositions({{0,3,0},{0,2,1}},'Y')==std::vector<size_t>({1,0}),"Y axis failed");
        require(sortedScanPositions({{0,0,1},{0,0,2}},'Z')==std::vector<size_t>({0,1}),"Z axis failed");
        rejects([]{sortedScanPositions({{0,0,0},{1,1,0}},'X');});
        rejects([]{sortedScanPositions({{0,0,0},{1,1,0}},'Y');});
        rejects([]{sortedScanPositions({{0,0,0},{0,0,1}},'X');});
        rejects([]{sortedScanPositions({{0,0,0},{0,1,1}},'Z');});
        auto a=wave({1,1,1,-20,-69,-30,1,-100});
        auto m=measureAmplitude(a,{0,2},{3,6});near(m.baseline_mV,1);near(m.peak_voltage_mV,-69);near(m.amplitude_mV,70);near(m.peak_time_ns,4);
        require(m.n_baseline_samples==3&&m.n_signal_samples==4&&!m.peak_at_window_edge&&!m.negative_amplitude,"Peak/window metadata failed");
        auto tied=measureAmplitude(wave({0,0,-2,-2,0}),{0,1},{2,4});near(tied.peak_time_ns,2);require(tied.peak_at_window_edge,"First tied peak not flagged");
        auto negative=measureAmplitude(wave({0,0,1,2,3}),{0,1},{2,4});near(negative.amplitude_mV,-1);require(negative.negative_amplitude,"Negative amplitude was clamped");
        // Two shifted-in-time pulse shapes: peak of their mean is not mean of peaks.
        Shot s1{0,1e-9,{0,0,-0.010f,0,0},false},s2{0,1e-9,{0,0,0,-0.010f,0},false};
        auto mean=averageWaveforms({s1,s2},Alignment::Trigger);
        near(measureAmplitude(mean,{0,1},{2,4}).amplitude_mV,5,1e-6);
        rejects([&]{measureAmplitude(a,{-1,1},{3,6});});
        rejects([&]{measureAmplitude(a,{0,2},{3,8});});
        rejects([&]{measureAmplitude(a,{0,3},{3,6});});
        rejects([&]{measureAmplitude(a,{0,0},{3,6});});
        rejects([&]{measureAmplitude(a,{0,1},{3.1,3.2});});
        rejects([&]{measureAmplitude(wave({0,0,0,std::numeric_limits<double>::quiet_NaN()}),{0,1},{2,3});});
        std::cout<<"PASS: 1D-only source gate, coordinates/Z compensation, sorting, baseline-minus-peak, peak of mean, windows and flags\n";
        return 0;
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
