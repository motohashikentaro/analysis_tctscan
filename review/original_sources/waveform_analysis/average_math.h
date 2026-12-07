#ifndef TCTSCAN_AVERAGE_MATH_H
#define TCTSCAN_AVERAGE_MATH_H
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace tctscan {
enum class Alignment { Trigger, SampleIndex };
struct Shot {
    double t0_s=0, dt_s=0;
    std::vector<float> voltage_V;
    bool clipped=false;
};
struct Average {
    std::vector<double> time_s, voltage_V;
    double dt_s=0, t0_min_s=0, t0_max_s=0;
    size_t n_used=0, n_clipped=0;
};
inline void require(bool ok,const std::string& reason) {
    if(!ok)throw std::runtime_error(reason);
}
inline Average averageWaveforms(const std::vector<Shot>& shots,Alignment alignment) {
    require(!shots.empty(),"No shots selected");
    const size_t samples=shots.front().voltage_V.size();
    const double dt=shots.front().dt_s;
    require(samples>=2,"A waveform needs at least two samples");
    require(std::isfinite(dt)&&dt>0,"Invalid sampling interval");
    Average out;out.dt_s=dt;out.n_used=shots.size();
    out.t0_min_s=out.t0_max_s=shots.front().t0_s;
    long double left=-std::numeric_limits<long double>::infinity();
    long double right=std::numeric_limits<long double>::infinity();
    long double t0_sum=0;
    for(const auto& s:shots) {
        require(std::isfinite(s.t0_s),"Nonfinite waveform start time");
        require(s.dt_s==dt,"Sampling intervals differ between selected shots");
        require(s.voltage_V.size()==samples,"Sample counts differ between selected shots");
        for(float v:s.voltage_V)require(std::isfinite(v),"Nonfinite voltage sample");
        out.t0_min_s=std::min(out.t0_min_s,s.t0_s);
        out.t0_max_s=std::max(out.t0_max_s,s.t0_s);
        out.n_clipped+=s.clipped;
        t0_sum+=s.t0_s;
        left=std::max(left,static_cast<long double>(s.t0_s));
        right=std::min(right,static_cast<long double>(s.t0_s)+(samples-1)*static_cast<long double>(dt));
    }
    // Tolerance in units of samples: account only for floating-point roundoff.
    const long double scale=std::max({1.L,static_cast<long double>(samples),
        std::abs(static_cast<long double>(out.t0_min_s)/dt),std::abs(static_cast<long double>(out.t0_max_s)/dt)});
    const long double eps=32*std::numeric_limits<double>::epsilon()*scale;
    require(eps<1.e-6L,"Insufficient floating-point resolution for this time axis");
    size_t count=samples;
    if(alignment==Alignment::Trigger) {
        require(right>=left,"Selected waveforms have no common time range");
        const long double span=(right-left)/dt;
        const long double intervals=std::floor(span+eps);
        require(intervals>=1,"Common time range contains fewer than two points");
        count=std::min(samples,static_cast<size_t>(intervals)+1);
    }
    out.time_s.reserve(count);out.voltage_V.reserve(count);
    for(size_t j=0;j<count;++j) {
        const long double t=alignment==Alignment::Trigger ? left+j*static_cast<long double>(dt)
            : t0_sum/shots.size()+j*static_cast<long double>(dt);
        double sum=0,correction=0;
        for(const auto& s:shots) {
            double value;
            if(alignment==Alignment::SampleIndex) value=s.voltage_V[j];
            else {
                long double u=(t-s.t0_s)/dt;
                const long double nearest=std::round(u);
                if(std::abs(u-nearest)<=eps)u=nearest;
                require(u>=-eps&&u<=samples-1+eps,"Interpolation would extrapolate");
                u=std::clamp(u,0.L,static_cast<long double>(samples-1));
                const size_t i=static_cast<size_t>(std::floor(u));
                if(i==samples-1)value=s.voltage_V.back();
                else {
                    const double fraction=static_cast<double>(u-i);
                    value=(1-fraction)*double(s.voltage_V[i])+fraction*double(s.voltage_V[i+1]);
                }
            }
            const double adjusted=value-correction;
            const double updated=sum+adjusted;
            correction=(updated-sum)-adjusted;sum=updated;
        }
        out.time_s.push_back(static_cast<double>(t));out.voltage_V.push_back(sum/shots.size());
    }
    return out;
}
} // namespace tctscan
#endif
