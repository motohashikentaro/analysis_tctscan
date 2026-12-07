#ifndef TCTSCAN_SCAN_AMPLITUDE_MATH_H
#define TCTSCAN_SCAN_AMPLITUDE_MATH_H
#include "average_math.h"
#include <cctype>
#include <regex>
#include <numeric>

namespace tctscan {
struct ScanPosition { double x,y,z; };
inline char scanAxis(const std::string& source) {
    std::string normalized=source;
    std::replace(normalized.begin(),normalized.end(),'\\','/');
    while(!normalized.empty()&&normalized.back()=='/')normalized.pop_back();
    auto slash=normalized.find_last_of('/');
    const auto name=normalized.substr(slash==std::string::npos?0:slash+1);
    std::smatch match;
    require(std::regex_match(name,match,std::regex(R"(^.+_1d([XYZ])$)",std::regex::icase)),
        "Not a supported 1D scan: source_trace_directory = "+source);
    return static_cast<char>(std::toupper(static_cast<unsigned char>(match[1].str()[0])));
}
inline double scanCoordinate(const ScanPosition& p,char axis) {
    require(axis=='X'||axis=='Y'||axis=='Z',"Unknown scan axis");
    return axis=='X'?p.x:axis=='Y'?p.y:p.z;
}
inline std::vector<size_t> sortedScanPositions(const std::vector<ScanPosition>& points,char axis) {
    constexpr double tolerance_um=1e-6;
    require(points.size()>=2,"A 1D scan requires at least two measurement positions");
    require(axis=='X'||axis=='Y'||axis=='Z',"Unknown scan axis");
    double xmin=points[0].x,xmax=xmin,ymin=points[0].y,ymax=ymin;
    for(const auto& p:points) {
        require(std::isfinite(p.x)&&std::isfinite(p.y)&&std::isfinite(p.z),"Nonfinite scan coordinate");
        xmin=std::min(xmin,p.x);xmax=std::max(xmax,p.x);
        ymin=std::min(ymin,p.y);ymax=std::max(ymax,p.y);
    }
    if(axis=='X'||axis=='Z')require(ymax-ymin<=tolerance_um,"Y varies in a scan that requires fixed Y");
    if(axis=='Y'||axis=='Z')require(xmax-xmin<=tolerance_um,"X varies in a scan that requires fixed X");
    std::vector<size_t> order(points.size());std::iota(order.begin(),order.end(),0);
    std::sort(order.begin(),order.end(),[&](size_t a,size_t b){return scanCoordinate(points[a],axis)<scanCoordinate(points[b],axis);});
    for(size_t i=1;i<order.size();++i)
        require(scanCoordinate(points[order[i]],axis)-scanCoordinate(points[order[i-1]],axis)>tolerance_um,
            "Duplicate or indistinguishable positions on scan axis");
    return order;
}
struct TimeWindow { double begin_ns,end_ns; };
inline void validateWindows(TimeWindow baseline,TimeWindow signal) {
    require(std::isfinite(baseline.begin_ns)&&std::isfinite(baseline.end_ns)
        &&std::isfinite(signal.begin_ns)&&std::isfinite(signal.end_ns),"Nonfinite time window");
    require(baseline.begin_ns<=baseline.end_ns&&signal.begin_ns<=signal.end_ns,"Time-window start exceeds end");
    require(baseline.end_ns<signal.begin_ns,"Baseline window must precede and not overlap signal window");
}
struct AmplitudeMeasurement {
    double amplitude_mV,baseline_mV,peak_voltage_mV,peak_time_ns;
    size_t n_baseline_samples,n_signal_samples;
    bool peak_at_window_edge,negative_amplitude;
};
inline AmplitudeMeasurement measureAmplitude(const Average& average,TimeWindow baseline,TimeWindow signal) {
    validateWindows(baseline,signal);
    require(average.time_s.size()==average.voltage_V.size()&&average.time_s.size()>=2,"Invalid averaged waveform");
    const double first=average.time_s.front()*1e9,last=average.time_s.back()*1e9;
    const double eps=32*std::numeric_limits<double>::epsilon()*std::max({1.,std::abs(first),std::abs(last),
        std::abs(baseline.begin_ns),std::abs(baseline.end_ns),std::abs(signal.begin_ns),std::abs(signal.end_ns)});
    for(auto w:{baseline,signal})
        require(w.begin_ns>=first-eps&&w.end_ns<=last+eps,"Requested time window is outside averaged waveform coverage");
    std::vector<size_t> baseline_indices,signal_indices;
    for(size_t i=0;i<average.time_s.size();++i) {
        const double t=average.time_s[i]*1e9,v=average.voltage_V[i];
        require(std::isfinite(t)&&std::isfinite(v),"Nonfinite averaged waveform");
        require(i==0||average.time_s[i]>average.time_s[i-1],"Averaged time grid is not strictly increasing");
        if(t>=baseline.begin_ns-eps&&t<=baseline.end_ns+eps)baseline_indices.push_back(i);
        if(t>=signal.begin_ns-eps&&t<=signal.end_ns+eps)signal_indices.push_back(i);
    }
    require(baseline_indices.size()>=2,"Baseline window needs at least two samples");
    require(!signal_indices.empty(),"Signal window contains no samples");
    long double sum=0;for(auto i:baseline_indices)sum+=average.voltage_V[i];
    const double b=static_cast<double>(sum/baseline_indices.size());
    size_t peak=signal_indices.front();
    for(auto i:signal_indices)if(average.voltage_V[i]<average.voltage_V[peak])peak=i;
    const double amplitude=(b-average.voltage_V[peak])*1e3;
    return {amplitude,b*1e3,average.voltage_V[peak]*1e3,average.time_s[peak]*1e9,
        baseline_indices.size(),signal_indices.size(),peak==signal_indices.front()||peak==signal_indices.back(),amplitude<0};
}
} // namespace tctscan
#endif
