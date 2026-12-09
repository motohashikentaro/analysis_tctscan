#include "feature_conditions.h"
#include "analysis_support.h"
#include <stdexcept>

namespace tctscan{
FeatureExtractionCondition SelectFeatureExtractionCondition(const std::string& name){
    if(name == kDefaultFeatureCondition) return {name, FeatureMethod::kLinearCfd50, 1, {}};
    if(name == "template_fit_v1") return {name, FeatureMethod::kTemplateFit, 1, {}};
    throw std::runtime_error("Unknown feature condition: " + name);
}

std::string FeatureMethodName(FeatureMethod method){
    switch(method){
        case FeatureMethod::kLinearCfd50: return "linear_interpolation";
        case FeatureMethod::kTemplateFit: return "template_fit";
    }
    throw std::runtime_error("Unknown feature method");
}

void RequireImplementedFeatureMethod(const FeatureExtractionCondition& condition){
    Require(condition.method == FeatureMethod::kLinearCfd50,
            "template_fit_v1 is reserved but not implemented: template preparation and fit-only extraction must be defined first; no fallback is performed");
}
} // namespace tctscan
