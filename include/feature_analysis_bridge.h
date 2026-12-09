#pragma once
#include <optional>
#include <string>
namespace tctscan{
// Feature files use the new pipeline; raw files retain the legacy comparison path.
std::optional<int> TryFeatureAnalysis(int argc, char** argv, const std::string& analysis);
}
