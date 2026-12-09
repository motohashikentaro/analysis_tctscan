#include "feature_analysis_bridge.h"
#include <iostream>

int main(int argc,char** argv){
    try { return tctscan::RunFeatureAnalysis(argc,argv,"propagation_xy_maps"); }
    catch(const std::exception& error){ std::cerr << error.what() << '\n'; return 1; }
}
