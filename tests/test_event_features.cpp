#include "event_features.h"
#include "propagation_analyzer.h"
#include "test_support.h"
#include "../checks/position_resolution/pulse_charge.h"

#include <algorithm>
#include <iostream>

using namespace tctscan;

Waveform Triangle(double height, double half_width = 1, double baseline = .13, double center = 53){
    std::vector<double> values;
    for(int i=0; i<=120; ++i){
        const double t = 47 + i * .1;
        values.push_back(baseline - height * 1e-3 * std::max(0., 1 - std::abs(t - center) / half_width));
    }
    return MakeWaveform(47e-9, .1e-9, values);
}

int main(){
    try{
        const auto f = ExtractEventFeatures(Triangle(100));
        Require(f.feature_status == FeatureStatus::kOk && f.charge_status == FeatureStatus::kOk,
                "Triangle calculation failed");
        Near(f.baseline_mv, 130, 1e-10); Near(f.peak_height_mv, 100, 1e-10);
        Near(f.cfd50_voltage_mv, 50, 1e-10); Near(f.cfd50_time_ns, 52.5, 1e-10);
        Near(f.cfd50_right_ns, 53.5, 1e-10); Near(f.tot_cfd50_ns, 1, 1e-10);
        Near(f.charge_left_ns, 52.08, 1e-10); Near(f.charge_right_ns, 53.92, 1e-10);
        Near(f.tot_8mv_ns, 1.84, 1e-10);
        Near(f.charge_above_threshold_mv_ns, 84.64, 1e-9);
        Near(f.charge_rectangle_mv_ns, 14.72, 1e-9);
        Near(f.charge_8mv_mv_ns, 99.36, 1e-9);
        Require(f.n_baseline_points == 31 && f.n_signal_points == 51,
                "Shared window endpoints differ");
        Near(f.peak_time_ns, 53, 1e-10);
        Require(f.fit_status == FeatureStatus::kNotApplicable && std::isnan(f.fit_chi2_ndf),
                "Linear condition must not claim fit results");
        const auto linear_condition = SelectFeatureExtractionCondition("linear_cfd50_v1");
        Require(linear_condition.method == FeatureMethod::kLinearCfd50, "Named condition dispatch");
        RequireImplementedFeatureMethod(linear_condition);
        Rejects([]{RequireImplementedFeatureMethod(SelectFeatureExtractionCondition("template_fit_v1"));});
        Rejects([]{SelectFeatureExtractionCondition("unknown");});

        // Offset invariance and compatibility with existing numerical Charge and CFD.
        for(double height: {9., 75., 100.}){
            for(double width: {.1, .8, 1.}){
                const auto w = Triangle(height, width);
                const auto actual = ExtractEventFeatures(w);
                const auto old = position_check::Extract(w, {}, 8);
                Require(old.charge_status == "ok", "Reference Charge failed");
                Near(actual.charge_8mv_mv_ns, old.charge, 1e-10);
                Near(actual.charge_left_ns, old.left, 1e-10);
                Near(actual.charge_right_ns, old.right, 1e-10);
                const auto no_offset = ExtractEventFeatures(Triangle(height, width, 0));
                Near(actual.charge_8mv_mv_ns, no_offset.charge_8mv_mv_ns, 1e-9);
                PropagationCondition condition;
                condition.min_amplitude_mv = condition.min_snr = 0;
                const auto timing = AnalyzeCfd(w, {}, condition);
                Require(timing.valid, "Reference CFD failed");
                Near(actual.cfd50_time_ns, timing.delay_ns, 1e-12);
            }
        }
        for(double height: {0., 4., 8.}){
            const auto low = ExtractEventFeatures(Triangle(height, 1, 0));
            Near(low.charge_8mv_mv_ns, 0);
            Require(low.charge_status == FeatureStatus::kNoThresholdExcess && std::isnan(low.tot_8mv_ns),
                    "Threshold boundary must have zero Charge and undefined ToT");
            if(height > 0) Require(low.cfd50_status == FeatureStatus::kOk, "Low signal was cut");
        }
        auto clipped = Triangle(100); clipped.clipped = true;
        Near(ExtractEventFeatures(clipped).charge_8mv_mv_ns, f.charge_8mv_mv_ns, 1e-10);
        auto edge = ExtractEventFeatures(Triangle(100, .4, .13, 51.5));
        Require(edge.peak_at_window_edge && edge.charge_status == FeatureStatus::kOk,
                "Window-edge event was cut");
        auto missing = Triangle(100);
        for(size_t i=60; i<missing.voltage_v.size(); ++i) missing.voltage_v[i] = .03;
        const auto m = ExtractEventFeatures(missing);
        Require(m.cfd50_status == FeatureStatus::kOk && m.tot_cfd50_status == FeatureStatus::kNoRightCrossing &&
                m.charge_status == FeatureStatus::kNoRightCrossing && std::isnan(m.charge_8mv_mv_ns),
                "Missing falling intersection was not distinguished from CFD success");
        auto invalid = Triangle(100); invalid.voltage_v[10] = NAN;
        Require(ExtractEventFeatures(invalid).feature_status == FeatureStatus::kInvalidWaveformOrWindow,
                "Invalid waveform was not recorded");
        invalid = Triangle(100); invalid.time_s[60] += .01e-9;
        Require(ExtractEventFeatures(invalid).charge_status == FeatureStatus::kNonuniformTimeGrid,
                "Nonuniform Charge grid was accepted");
        invalid = MakeWaveform(0, .1e-9, {0, 0, -.1});
        Require(ExtractEventFeatures(invalid).feature_status == FeatureStatus::kInvalidWaveformOrWindow,
                "Missing window was not recorded");
        auto noisy = Triangle(100);
        for(size_t i=10; i<=40; ++i) noisy.voltage_v[i] += (i % 2 ? .001 : -.001);
        const auto n = ExtractEventFeatures(noisy);
        const auto shared = ExtractWaveformFeature(noisy, {});
        Near(n.noise_mv, shared.noise_rms_mv); Near(n.snr, n.peak_height_mv / n.noise_mv);
        auto multiple = Triangle(100);
        multiple.voltage_v[44] = .07; // early crossing, followed by a return below CFD50.
        const auto multi = ExtractEventFeatures(multiple);
        Require(multi.cfd50_n_crossings == 2, "Multiple CFD crossings were not counted");
        Near(multi.cfd50_time_ns, 52.5, 1e-10);
        std::cout << "PASS event features: analytic integrals/ToT, legacy agreement, no quality cuts, failure states\n";
        return 0;
    }catch(const std::exception& error){std::cerr << error.what() << '\n'; return 1;}
}
