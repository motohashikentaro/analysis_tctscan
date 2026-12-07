#include "../scan_xy_math.h"
#include <iostream>
#include <functional>
using namespace tctscan;
void reject(const std::function<void()>& f){bool threw=false;try{f();}catch(const std::exception&){threw=true;}require(threw,"Expected rejection");}
int main(){try{
    require(xy::scanPlane("C:\\data\\run_2dYX\\")=="YX","Windows source");require(xy::scanPlane("/run_2dxy/")=="XY","Case handling");
    for(auto s:{"run_1dX","run_2dXZ","run_2dYZ","run_2dXY_extra","","run_3dXYZ"})reject([&]{xy::scanPlane(s);});
    std::vector<ScanPosition> points={{20,30,2},{0,30,1},{0,10,0},{20,10,1},{20,0,0},{0,0,0}};
    auto g=xy::grid(points);require(g.x==std::vector<double>({0,20})&&g.y==std::vector<double>({0,10,30}),"Non-square grid");
    require(g.order==std::vector<size_t>({5,4,2,3,1,0}),"Y then X order (snake/reversed acquisition)");
    require(g.xe==std::vector<double>({-10,10,30})&&g.ye==std::vector<double>({-5,5,20,40}),"Variable edges");
    points[3].x+=5e-7;g=xy::grid(points);require(g.x.size()==2,"Tolerance grouping");
    auto bad=points;bad[0]=bad[1];reject([&]{xy::grid(bad);});bad=points;bad.pop_back();reject([&]{xy::grid(bad);});
    bad=points;bad[0].z=NAN;reject([&]{xy::grid(bad);});reject([&]{xy::grid({{0,0,0},{1,0,0}});});
    // P ordering deliberately differs from amplitude ordering.
    std::array<AmplitudeMeasurement,4> a{};double raw[]={-10,-30,-20,-5},base[]={100,0,0,0};
    for(int c=0;c<4;++c){a[c].peak_voltage_mV=raw[c];a[c].amplitude_mV=base[c]-raw[c];}
    auto r=xy::rank(a);require(r.order==std::array<int,4>{1,2,0,3}&&r.leading==30&&r.subleading==20&&r.total==165&&r.top2==50&&r.raw_total==-65&&r.raw_top2==-50,"Ranking and sums");
    a[2].peak_voltage_mV=-30;r=xy::rank(a);require(r.leading_tie&&r.subleading_tie&&r.order[0]==1&&r.order[1]==2,"First tie");
    a[2].peak_voltage_mV=-10;r=xy::rank(a);require(!r.leading_tie&&r.subleading_tie&&r.order[1]==0,"Second tie");
    for(auto& m:a)m.peak_voltage_mV=0;
    r=xy::rank(a);require(r.order==std::array<int,4>{0,1,2,3}&&r.leading_tie&&r.subleading_tie,"All ties");
    // Independent minima of pulses at distinct times: peak of sum is different.
    Average c1,c2;for(int i=0;i<=10;++i){c1.time_s.push_back(i*1e-9);c2.time_s.push_back(i*1e-9);c1.voltage_V.push_back(i==4?-.01:0);c2.voltage_V.push_back(i==8?-.02:0);}
    auto m1=measureAmplitude(c1,{0,2},{3,9}),m2=measureAmplitude(c2,{0,2},{3,9});require(std::abs(m1.amplitude_mV+m2.amplitude_mV-30)<1e-12,"Sum independent peaks");
    Average sum=c1;for(size_t i=0;i<sum.voltage_V.size();++i)sum.voltage_V[i]+=c2.voltage_V[i];require(std::abs(measureAmplitude(sum,{0,2},{3,9}).amplitude_mV-20)<1e-12,"Peak of sum differs");
    std::cout<<"PASS XY/YX gate, rectangular/snake orientation, variable edges, tolerance, missing/duplicate/nonfinite positions, Z following, P vs A rank, ties, independent peak sums\n";return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
