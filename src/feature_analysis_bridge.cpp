#include "feature_analysis_bridge.h"
#include "analysis_support.h"
#include <cerrno>
#include <spawn.h>
#include <sys/wait.h>
#include <vector>
extern char** environ;

namespace tctscan{
int RunFeatureAnalysis(int argc, char** argv, const std::string& analysis){
    std::vector<std::string> arguments{"python3", std::string(TCTSCAN_PROJECT_ROOT)+"/tools/analyze_features.py", "--analysis", analysis};
    for(int i=1;i<argc;++i){
        const std::string argument=argv[i];
        Require(argument != "--analysis" && argument.rfind("--analysis=",0)!=0, "The app selects its own analysis");
        arguments.emplace_back(argv[i]);
    }
    return RunPythonScript("analyze_features.py", std::vector<std::string>(arguments.begin()+2,arguments.end()));
}

int RunPythonScript(const std::string& script, const std::vector<std::string>& values){
    std::vector<std::string> arguments{"python3", std::string(TCTSCAN_PROJECT_ROOT)+"/tools/"+script};
    arguments.insert(arguments.end(),values.begin(),values.end());
    std::vector<char*> pointers;
    for(auto& value:arguments) pointers.push_back(value.data());
    pointers.push_back(nullptr);
    pid_t child;
    Require(posix_spawnp(&child,"python3",nullptr,nullptr,pointers.data(),environ)==0,
            "Cannot start feature analysis; activate root_env");
    int status=0;pid_t waited;
    do{waited=waitpid(child,&status,0);}while(waited<0 && errno==EINTR);
    Require(waited==child,"Cannot wait for feature analysis");
    return WIFEXITED(status)?WEXITSTATUS(status):128+(WIFSIGNALED(status)?WTERMSIG(status):1);
}
}
