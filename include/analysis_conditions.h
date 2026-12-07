#ifndef ANALYSIS_TCTSCAN_ANALYSIS_CONDITIONS_H_
#define ANALYSIS_TCTSCAN_ANALYSIS_CONDITIONS_H_

#include <vector>
#include "quality_defaults.h"

namespace tctscan{

enum class Alignment{
    kTrigger,
    kSampleIndex
};

struct AverageCondition{
    Alignment alignment = Alignment::kTrigger;
};

struct TimeWindow{
    double begin_ns = 0.0;
    double end_ns = 0.0;
};

struct FeatureCondition{
    TimeWindow baseline{quality_defaults::kBaselineBeginNs, quality_defaults::kBaselineEndNs};
    TimeWindow signal{quality_defaults::kSignalBeginNs, quality_defaults::kSignalEndNs};
};

struct PropagationCondition{
    double cfd_fraction = 0.5;
    double min_amplitude_mv = quality_defaults::kMinAmplitudeMv;
    double min_snr = quality_defaults::kMinSnr;
    int min_valid = quality_defaults::kMinValid;
};

struct SegmentSelection{
    std::vector<int> numbers;
    int start = 0;
    int count = 0; // Zero selects all remaining shots.
};

} // namespace tctscan

#endif
