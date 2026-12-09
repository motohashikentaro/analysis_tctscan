#include "feature_analysis_bridge.h"
#include <iostream>

int main(int argc,char** argv){
    try { return tctscan::RunFeatureAnalysis(argc,argv,"scan_amplitude"); }
    catch(const std::exception& error){ std::cerr << error.what() << '\n'; return 1; }
}
