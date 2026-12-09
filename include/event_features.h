#ifndef ANALYSIS_TCTSCAN_EVENT_FEATURES_H_
#define ANALYSIS_TCTSCAN_EVENT_FEATURES_H_

#include "waveform_analyzer.h"
#include "feature_conditions.h"
#include <cmath>
#include <filesystem>

namespace tctscan{

inline constexpr int kFeatureSchemaVersion = 2;

inline constexpr double kFeatureChargeThresholdMv = quality_defaults::kChargeThresholdMv;
static_assert(kFeatureChargeThresholdMv == 8.0, "The feature schema requires an 8 mV threshold");

// Calculation states only: none of these codes selects events for physics analyses.
enum class FeatureStatus : int{
    kOk = 0,
    kInvalidWaveformOrWindow = 1,
    kNoThresholdExcess = 2,
    kNoLeftCrossing = 3,
    kNoRightCrossing = 4,
    kNonuniformTimeGrid = 5,
    kNonpositivePeak = 6,
    kInvalidResult = 7,
    kNotApplicable = 8
};

struct ChannelFeatures{
    double baseline_mv = NAN, noise_mv = NAN, snr = NAN;
    double peak_height_mv = NAN, peak_voltage_mv = NAN, peak_time_ns = NAN;
    int n_baseline_points = 0, n_signal_points = 0;
    bool peak_at_window_edge = false;
    double cfd50_time_ns = NAN, cfd50_voltage_mv = NAN;
    int cfd50_n_crossings = 0;
    double charge_8mv_mv_ns = NAN, charge_above_threshold_mv_ns = NAN, charge_rectangle_mv_ns = NAN;
    double charge_left_ns = NAN, charge_right_ns = NAN;
    double tot_8mv_ns = NAN, tot_cfd50_ns = NAN, cfd50_right_ns = NAN;
    FeatureStatus feature_status = FeatureStatus::kInvalidWaveformOrWindow;
    FeatureStatus cfd50_status = FeatureStatus::kInvalidWaveformOrWindow;
    FeatureStatus charge_status = FeatureStatus::kInvalidWaveformOrWindow;
    FeatureStatus tot_8mv_status = FeatureStatus::kInvalidWaveformOrWindow;
    FeatureStatus tot_cfd50_status = FeatureStatus::kInvalidWaveformOrWindow;
    // Present for every condition. Non-fit methods use NaN, zero counts and not_applicable.
    double fit_chi2_ndf = NAN, fit_residual_rms_mv = NAN;
    int fit_n_points = 0, fit_ndf = 0;
    FeatureStatus fit_status = FeatureStatus::kNotApplicable;
};

ChannelFeatures ExtractEventFeatures(const Waveform& waveform, const FeatureCondition& condition = {});
// max_events=0 means every event, otherwise an explicitly recorded input-entry prefix.
void WriteFeatureRoot(const std::filesystem::path& input, const std::filesystem::path& output,
                      long long max_events = 0, const std::string& condition_name = kDefaultFeatureCondition);

} // namespace tctscan
#endif
