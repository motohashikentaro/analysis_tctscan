#include "propagation_analysis.h"

int main(int argc, char* argv[]){
    return tctscan::RunPropagationAnalysis(argc, argv, tctscan::AnalysisKind::kPropagationXYMaps);
}
