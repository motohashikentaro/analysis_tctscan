#include "feature_analysis_bridge.h"
#include "analysis_support.h"
#include <cerrno>
#include <filesystem>
#include <spawn.h>
#include <sys/wait.h>
#include <vector>
#include <TFile.h>
#include <TDirectory.h>
extern char** environ;

namespace tctscan{
std::optional<int> TryFeatureAnalysis(int argc, char** argv, const std::string& analysis){
    if(argc < 2 || std::string(argv[1]).rfind("--", 0) == 0 || !std::filesystem::is_regular_file(argv[1]))
        return std::nullopt;
    bool feature = false;
    {
        TDirectory::TContext context;
        TFile input(argv[1], "READ");
        if(!input.IsZombie()) feature = input.GetKey("features") || input.GetKey("feature_schema_version");
    }
    if(!feature) return std::nullopt;
    std::vector<std::string> arguments{"python3", std::string(TCTSCAN_PROJECT_ROOT)+"/tools/analyze_features.py", argv[1], "--analysis", analysis};
    for(int i=2; i<argc; ++i) arguments.emplace_back(argv[i]);
    std::vector<char*> pointers;
    for(auto& arg: arguments) pointers.push_back(arg.data());
    pointers.push_back(nullptr);
    pid_t child;
    Require(posix_spawnp(&child, "python3", nullptr, nullptr, pointers.data(), environ) == 0,
            "Cannot start feature analysis Python interpreter; activate root_env");
    int status = 0;
    pid_t waited;
    do{waited = waitpid(child, &status, 0);}while(waited < 0 && errno == EINTR);
    Require(waited == child, "Cannot wait for feature analysis");
    return WIFEXITED(status) ? WEXITSTATUS(status) : 128 + (WIFSIGNALED(status) ? WTERMSIG(status) : 1);
}
}
