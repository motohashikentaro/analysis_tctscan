#include "event_features.h"
#include "analysis_support.h"

#include <algorithm>
#include <limits>

namespace tctscan{
namespace{
constexpr double kChargeThresholdMv = kFeatureChargeThresholdMv;
constexpr double kCfdFraction = 0.5;

struct Crossings{
    size_t left = 0, right = 0;
    double left_ns = NAN, right_ns = NAN;
    FeatureStatus status = FeatureStatus::kOk;
};

// Same nearest-crossing search and search bounds as the existing pulse_charge.h.
Crossings FindCrossings(const Waveform& w, const FeatureCondition& condition,
                       double baseline, size_t peak, double level){
    auto s = [&](size_t i){return baseline - w.voltage_v[i] * 1e3;};
    Crossings c;
    c.left = c.right = peak;
    while(c.left > 0 && s(c.left) > level) --c.left;
    while(c.right + 1 < w.time_s.size() && s(c.right) > level) ++c.right;
    if(c.left == peak || s(c.left) > level || w.time_s[c.left] * 1e9 < condition.baseline.end_ns){
        c.status = FeatureStatus::kNoLeftCrossing;
        return c;
    }
    const double tl = w.time_s[c.left] * 1e9;
    c.left_ns = tl + (level - s(c.left)) / (s(c.left + 1) - s(c.left)) *
        ((w.time_s[c.left + 1] - w.time_s[c.left]) * 1e9);
    if(c.right == peak || s(c.right) > level || w.time_s[c.right] * 1e9 > condition.signal.end_ns){
        c.status = FeatureStatus::kNoRightCrossing;
        return c;
    }
    c.right_ns = w.time_s[c.right - 1] * 1e9 +
        (s(c.right - 1) - level) / (s(c.right - 1) - s(c.right)) *
        ((w.time_s[c.right] - w.time_s[c.right - 1]) * 1e9);
    if(!std::isfinite(c.left_ns) || !std::isfinite(c.right_ns) || c.right_ns <= c.left_ns)
        c.status = FeatureStatus::kInvalidResult;
    return c;
}
}

ChannelFeatures ExtractEventFeatures(const Waveform& w, const FeatureCondition& condition){
    ValidateFeatureCondition(condition);
    ChannelFeatures out;
    WaveformFeature f;
    try{
        Require(std::isfinite(w.dt_s) && w.dt_s > 0, "Invalid time step");
        f = ExtractWaveformFeature(w, condition);
    }catch(const std::runtime_error&){return out;}
    out.baseline_mv = f.baseline_mv;
    out.noise_mv = f.noise_rms_mv;
    out.snr = f.noise_rms_mv > 0 ? f.amplitude_mv / f.noise_rms_mv : NAN;
    out.peak_height_mv = f.amplitude_mv;
    out.peak_voltage_mv = f.peak_voltage_mv;
    out.peak_time_ns = f.peak_time_ns;
    out.n_baseline_points = int(f.n_baseline_samples);
    out.n_signal_points = int(f.n_signal_samples);
    out.peak_at_window_edge = f.peak_at_window_edge;
    out.feature_status = FeatureStatus::kOk;
    const auto found = std::find_if(w.time_s.begin(), w.time_s.end(),
        [&](double t){return t * 1e9 == f.peak_time_ns;});
    const size_t peak = size_t(found - w.time_s.begin());
    Require(peak < w.time_s.size(), "Peak point not found");
    out.peak_index = int(peak);
    auto s = [&](size_t i){return f.baseline_mv - w.voltage_v[i] * 1e3;};

    // Keep the legacy integration arithmetic, including fractional boundary triangles.
    // Clipping and a peak on the window edge are facts, never rejection criteria here.
    if(f.amplitude_mv <= kChargeThresholdMv){
        out.charge_8mv_mv_ns = out.charge_above_threshold_mv_ns = out.charge_rectangle_mv_ns = 0;
        out.charge_status = out.tot_8mv_status = FeatureStatus::kNoThresholdExcess;
    }else{
        const auto c = FindCrossings(w, condition, f.baseline_mv, peak, kChargeThresholdMv);
        out.charge_left_ns = c.left_ns;
        out.charge_right_ns = c.right_ns;
        out.charge_status = out.tot_8mv_status = c.status;
        if(c.status == FeatureStatus::kOk){
            out.tot_8mv_ns = c.right_ns - c.left_ns;
            const double dt = w.dt_s * 1e9;
            bool uniform = true;
            for(size_t i=c.left + 1; i<=c.right; ++i)
                uniform &= std::abs((w.time_s[i] - w.time_s[i - 1]) * 1e9 - dt) <= 1e-6 * dt;
            if(!uniform){
                out.charge_status = FeatureStatus::kNonuniformTimeGrid;
            }else{
                // Use dt in both the legacy boundary interpolation and the area sum.
                out.charge_left_ns = w.time_s[c.left] * 1e9 +
                    (kChargeThresholdMv - s(c.left)) / (s(c.left + 1) - s(c.left)) * dt;
                out.charge_right_ns = w.time_s[c.right - 1] * 1e9 +
                    (s(c.right - 1) - kChargeThresholdMv) / (s(c.right - 1) - s(c.right)) * dt;
                out.tot_8mv_ns = out.charge_right_ns - out.charge_left_ns;
                double area = 0;
                for(size_t i=c.left + 1; i<c.right; ++i) area += (s(i) - kChargeThresholdMv) * dt;
                area -= .5 * dt * ((s(c.left + 1) - kChargeThresholdMv) + (s(c.right - 1) - kChargeThresholdMv));
                area += .5 * (w.time_s[c.left + 1] * 1e9 - out.charge_left_ns) * (s(c.left + 1) - kChargeThresholdMv);
                area += .5 * (out.charge_right_ns - w.time_s[c.right - 1] * 1e9) * (s(c.right - 1) - kChargeThresholdMv);
                out.charge_above_threshold_mv_ns = area;
                out.charge_rectangle_mv_ns = kChargeThresholdMv * out.tot_8mv_ns;
                out.charge_8mv_mv_ns = area + out.charge_rectangle_mv_ns;
                if(!std::isfinite(out.charge_8mv_mv_ns) || out.charge_8mv_mv_ns <= 0)
                    out.charge_status = FeatureStatus::kInvalidResult;
            }
        }
    }

    out.cfd50_voltage_mv = kCfdFraction * f.amplitude_mv;
    if(f.amplitude_mv <= 0){
        out.cfd50_status = out.tot_cfd50_status = FeatureStatus::kNonpositivePeak;
        return out;
    }
    // Same leading CFD50 convention as AnalyzeCfd, without any performance cuts.
    const double level = out.cfd50_voltage_mv;
    const double eps = 32 * std::numeric_limits<double>::epsilon() *
        std::max({1., std::abs(w.time_s.front() * 1e9), std::abs(w.time_s.back() * 1e9),
                  std::abs(condition.baseline.begin_ns), std::abs(condition.baseline.end_ns),
                  std::abs(condition.signal.begin_ns), std::abs(condition.signal.end_ns)});
    for(size_t i=0; i<peak; ++i){
        if(w.time_s[i] * 1e9 < condition.baseline.end_ns - eps) continue;
        if(s(i) < level && s(i + 1) >= level){
            out.cfd50_time_ns = w.time_s[i] * 1e9 + (level - s(i)) / (s(i + 1) - s(i)) *
                ((w.time_s[i + 1] - w.time_s[i]) * 1e9);
            ++out.cfd50_n_crossings;
        }
    }
    out.cfd50_status = out.cfd50_n_crossings ? FeatureStatus::kOk : FeatureStatus::kNoLeftCrossing;
    out.tot_cfd50_status = out.cfd50_status;
    if(out.cfd50_status == FeatureStatus::kOk){
        // The falling intersection is independent of the leading one (plateaus allowed).
        size_t right = peak;
        while(right + 1 < w.time_s.size() && s(right) > level) ++right;
        if(s(right) > level || w.time_s[right] * 1e9 > condition.signal.end_ns){
            out.tot_cfd50_status = FeatureStatus::kNoRightCrossing;
        }else{
            out.cfd50_right_ns = w.time_s[right - 1] * 1e9 +
                (s(right - 1) - level) / (s(right - 1) - s(right)) *
                ((w.time_s[right] - w.time_s[right - 1]) * 1e9);
            out.tot_cfd50_ns = out.cfd50_right_ns - out.cfd50_time_ns;
            if(!std::isfinite(out.tot_cfd50_ns) || out.tot_cfd50_ns <= 0)
                out.tot_cfd50_status = FeatureStatus::kInvalidResult;
        }
    }
    return out;
}
} // namespace tctscan
