#include "propagation_analysis.h"
#include "feature_analysis_bridge.h"
#include <iostream>

int main(int argc, char* argv[]){
    try{
        if(auto status = tctscan::TryFeatureAnalysis(argc, argv, "propagation_xy_maps")) return *status;
    }catch(const std::exception& error){std::cerr << error.what() << '\n'; return 1;}
    return tctscan::RunPropagationAnalysis(argc, argv, tctscan::AnalysisKind::kPropagationXYMaps);
}
