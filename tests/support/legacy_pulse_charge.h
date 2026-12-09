#ifndef POSITION_CHECK_PULSE_CHARGE_H
#define POSITION_CHECK_PULSE_CHARGE_H

#include "waveform_analyzer.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <string>

namespace position_check {
struct Feature {
    double amplitude = NAN, baseline = NAN, noise = NAN;
    double charge = NAN, above = NAN, pedestal = NAN, left = NAN, right = NAN;
    std::string status = "invalid_waveform", charge_status = "invalid_waveform";
};

// Negative pulses. The provisional charge definition is the area between the
// nearest threshold crossings around the peak, with a rectangular pedestal.
// Interior samples are NOT fitted or resampled: their excess above threshold is
// summed with weight dt. Only the two fractional boundary intervals are linear.
inline Feature Extract(const tctscan::Waveform& w,
                       const tctscan::FeatureCondition& condition, double threshold) {
    Feature out;
    try {
        const auto f = tctscan::ExtractWaveformFeature(w, condition);
        out.amplitude = f.amplitude_mv;
        out.baseline = f.baseline_mv;
        out.noise = f.noise_rms_mv;
        if(w.clipped) {out.status = out.charge_status = "clipped"; return out;}
        if(f.peak_at_window_edge) {out.status = out.charge_status = "peak_at_window_edge"; return out;}
        out.status = "ok";
        if(out.amplitude<=threshold) {
            out.charge = out.above = out.pedestal = 0;
            out.charge_status = "below_threshold"; return out;
        }
        size_t peak = 0;
        double best = -INFINITY;
        for(size_t i=0; i<w.time_s.size(); ++i) {
            const double t=w.time_s[i]*1e9, s=out.baseline-w.voltage_v[i]*1e3;
            if(t>=condition.signal.begin_ns && t<=condition.signal.end_ns && s>best) {best=s; peak=i;}
        }
        auto s = [&](size_t i) {return out.baseline-w.voltage_v[i]*1e3;};
        size_t l=peak, r=peak;
        while(l>0 && s(l)>threshold) --l;
        while(r+1<w.time_s.size() && s(r)>threshold) ++r;
        if(l==peak || r==peak || s(l)>threshold || s(r)>threshold ||
           w.time_s[l]*1e9<condition.baseline.end_ns || w.time_s[r]*1e9>condition.signal.end_ns) {
            out.charge_status="missing_crossing"; return out;
        }
        const double dt=w.dt_s*1e9;
        for(size_t i=l+1; i<=r; ++i) {
            if(!std::isfinite(dt) || dt<=0 || std::abs((w.time_s[i]-w.time_s[i-1])*1e9-dt)>1e-6*dt) {
                out.status=out.charge_status="nonuniform_time_grid"; return out;
            }
        }
        out.left=w.time_s[l]*1e9+(threshold-s(l))/(s(l+1)-s(l))*dt;
        out.right=w.time_s[r-1]*1e9+(s(r-1)-threshold)/(s(r-1)-s(r))*dt;
        // Interior samples each cover dt, except half a sample at either end.
        double area=0;
        for(size_t i=l+1; i<r; ++i) area+=(s(i)-threshold)*dt;
        area-=.5*dt*((s(l+1)-threshold)+(s(r-1)-threshold));
        area+=.5*(w.time_s[l+1]*1e9-out.left)*(s(l+1)-threshold);
        area+=.5*(out.right-w.time_s[r-1]*1e9)*(s(r-1)-threshold);
        out.above=area;
        out.pedestal=threshold*(out.right-out.left);
        out.charge=out.above+out.pedestal;
        out.charge_status=std::isfinite(out.charge) && out.charge>0 ? "ok" : "invalid_charge";
    } catch(const std::exception&) {
        out.status=out.charge_status="invalid_waveform_or_window";
    }
    return out;
}
} // namespace position_check
#endif
