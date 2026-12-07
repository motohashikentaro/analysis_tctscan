#ifndef TCTSCAN_SCAN_XY_MATH_H
#define TCTSCAN_SCAN_XY_MATH_H
#include "scan_amplitude_math.h"
#include <array>
#include <map>
#include <climits>
namespace tctscan::xy {
constexpr double tolerance=1e-6;
inline std::string scanPlane(std::string source) {
    std::replace(source.begin(),source.end(),'\\','/');
    while(!source.empty()&&source.back()=='/')source.pop_back();
    source=source.substr(source.find_last_of('/')==std::string::npos?0:source.find_last_of('/')+1);
    std::smatch m;
    require(std::regex_match(source,m,std::regex(R"(^.+_2d(XY|YX)$)",std::regex::icase)),"Only source directories ending in _2dXY or _2dYX are supported");
    auto order=m[1].str();for(auto& c:order)c=std::toupper(static_cast<unsigned char>(c));return order;
}
inline std::vector<double> representatives(std::vector<double> a) {
    std::sort(a.begin(),a.end());std::vector<double> out;
    for(double v:a)if(out.empty()||v-out.back()>tolerance)out.push_back(v);
    require(out.size()>=2,"XY scan requires at least two distinct positions on each axis");return out;
}
inline size_t index(const std::vector<double>& a,double v) {
    auto i=std::upper_bound(a.begin(),a.end(),v);
    require(i!=a.begin(),"Coordinate before grid");--i;
    require(v-*i<=tolerance,"Coordinate outside grid grouping tolerance");return size_t(i-a.begin());
}
inline std::vector<double> edges(const std::vector<double>& a) {
    require(a.size()>=2,"Not enough axis positions");std::vector<double> out{a.front()-(a[1]-a[0])/2};
    for(size_t i=1;i<a.size();++i)out.push_back(a[i-1]+(a[i]-a[i-1])/2);
    out.push_back(a.back()+(a.back()-a[a.size()-2])/2);
    for(size_t i=0;i<a.size();++i)require(std::isfinite(out[i])&&out[i]<a[i]&&a[i]<out[i+1],"Invalid bin edges");
    require(std::isfinite(out.back()),"Nonfinite final bin edge");return out;
}
struct Grid {
    std::vector<double> x,y,xe,ye;
    std::vector<std::pair<size_t,size_t>> bins;
    std::vector<size_t> order;
};
inline Grid grid(const std::vector<ScanPosition>& points) {
    std::vector<double> x,y;for(auto p:points){require(std::isfinite(p.x)&&std::isfinite(p.y)&&std::isfinite(p.z),"Nonfinite coordinate");x.push_back(p.x);y.push_back(p.y);}
    Grid g;g.x=representatives(x);g.y=representatives(y);g.xe=edges(g.x);g.ye=edges(g.y);
    require(g.x.size()<=size_t(INT_MAX)&&g.y.size()<=size_t(INT_MAX)&&g.x.size()<=10000000/g.y.size(),"Grid too large");
    std::map<std::pair<size_t,size_t>,size_t> occupied;
    for(size_t i=0;i<points.size();++i){auto bin=std::make_pair(index(g.x,points[i].x),index(g.y,points[i].y));require(occupied.emplace(bin,i).second,"Duplicate XY position (possibly multiple Z layers)");g.bins.push_back(bin);}
    require(occupied.size()==g.x.size()*g.y.size(),"Incomplete rectangular XY grid");
    for(size_t iy=0;iy<g.y.size();++iy)for(size_t ix=0;ix<g.x.size();++ix)g.order.push_back(occupied.at({ix,iy}));
    return g;
}
struct Ranked {
    std::array<int,4> order;
    bool leading_tie=false,subleading_tie=false;
    double leading,subleading,total,top2,raw_total,raw_top2;
};
inline Ranked rank(const std::array<AmplitudeMeasurement,4>& a) {
    Ranked r;r.order={0,1,2,3};
    for(auto m:a)require(std::isfinite(m.amplitude_mV)&&std::isfinite(m.peak_voltage_mV),"Nonfinite channel measurement");
    std::sort(r.order.begin(),r.order.end(),[&](int c,int d){return a[c].peak_voltage_mV==a[d].peak_voltage_mV?c<d:a[c].peak_voltage_mV<a[d].peak_voltage_mV;});
    auto p=[&](int k){return a[r.order[k]].peak_voltage_mV;};
    r.leading_tie=p(0)==p(1);r.subleading_tie=p(0)==p(1)||p(1)==p(2);
    r.leading=a[r.order[0]].amplitude_mV;r.subleading=a[r.order[1]].amplitude_mV;r.top2=r.leading+r.subleading;r.raw_top2=p(0)+p(1);r.total=0;r.raw_total=0;
    for(auto m:a){r.total+=m.amplitude_mV;r.raw_total+=m.peak_voltage_mV;}return r;
}
}
#endif
