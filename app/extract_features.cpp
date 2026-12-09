#include "event_features.h"
#include "analysis_support.h"

#include <iostream>
#include <string>
#include <set>

int main(int argc, char** argv){
    try{
        if(argc == 2 && std::string(argv[1]) == "--help"){
            std::cout << "extract_features INPUT.root OUTPUT.root [--condition NAME] [--max-events N]\n"
                << "One entry per event; four channel arrays; all samples; no quality cuts.\n"
                << "Defaults: shared baseline/signal windows; charge and ToT threshold 8 mV; CFD50.\n"
                << "--condition NAME: linear_cfd50_v1 (default). template_fit_v1 is reserved and fails explicitly until implemented.\n"
                << "--max-events N: extract only the first N input entries (explicit validation subset).\n";
            return 0;
        }
        tctscan::Require(argc >= 3 && (argc - 3) % 2 == 0,
                        "Expected INPUT.root OUTPUT.root [--condition NAME] [--max-events N]");
        long long max_events = 0;
        std::string condition = tctscan::kDefaultFeatureCondition;
        std::set<std::string> seen;
        for(int i=3; i<argc; i+=2){
            const std::string option = argv[i], value = argv[i + 1];
            tctscan::Require(seen.insert(option).second, "Repeated option: " + option);
            if(option == "--condition"){
                condition = value;
                continue;
            }
            tctscan::Require(option == "--max-events", "Unknown option: " + option);
            tctscan::Require(!value.empty() && value.find_first_not_of("0123456789") == std::string::npos,
                             "max-events must be a positive integer");
            max_events = std::stoll(value);
            tctscan::Require(max_events > 0, "max-events must be positive when specified");
        }
        tctscan::WriteFeatureRoot(argv[1], argv[2], max_events, condition);
        return 0;
    }catch(const std::exception& error){
        std::cerr << error.what() << '\n';
        return 1;
    }
}
