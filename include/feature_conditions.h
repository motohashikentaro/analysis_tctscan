#ifndef ANALYSIS_TCTSCAN_FEATURE_CONDITIONS_H_
#define ANALYSIS_TCTSCAN_FEATURE_CONDITIONS_H_

#include "analysis_conditions.h"
#include <string>

namespace tctscan{
inline constexpr const char* kDefaultFeatureCondition = "linear_cfd50_v1";
enum class FeatureMethod{ kLinearCfd50, kTemplateFit };

// Named extraction recipes; analysis acceptance cuts do not belong here.
struct FeatureExtractionCondition{
    std::string name;
    FeatureMethod method = FeatureMethod::kLinearCfd50;
    int version = 1;
    FeatureCondition waveform;
};

FeatureExtractionCondition SelectFeatureExtractionCondition(const std::string& name);
std::string FeatureMethodName(FeatureMethod method);
void RequireImplementedFeatureMethod(const FeatureExtractionCondition& condition);
} // namespace tctscan
#endif
