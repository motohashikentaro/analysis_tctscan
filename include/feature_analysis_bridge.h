#pragma once
#include <string>
#include <vector>
namespace tctscan{
// All ordinary analysis apps use the same feature-only implementation.
int RunPythonScript(const std::string& script, const std::vector<std::string>& arguments);
int RunFeatureAnalysis(int argc, char** argv, const std::string& analysis);
}
