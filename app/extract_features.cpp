#include "event_features.h"
#include "analysis_support.h"

#include <iostream>
#include <string>

int main(int argc, char** argv){
    try{
        if(argc == 2 && std::string(argv[1]) == "--help"){
            std::cout << "extract_features INPUT.root OUTPUT.root [--max-events N]\n"
                << "One entry per event; four channel arrays; all samples; no quality cuts.\n"
                << "Defaults: shared baseline/signal windows; charge and ToT threshold 8 mV; CFD50.\n"
                << "--max-events N: extract only the first N input entries (explicit validation subset).\n";
            return 0;
        }
        tctscan::Require(argc == 3 || argc == 5, "Expected INPUT.root OUTPUT.root [--max-events N]");
        long long max_events = 0;
        if(argc == 5){
            tctscan::Require(std::string(argv[3]) == "--max-events", "Unknown option");
            const std::string value = argv[4];
            tctscan::Require(!value.empty() && value.find_first_not_of("0123456789") == std::string::npos,
                             "max-events must be a positive integer");
            max_events = std::stoll(value);
            tctscan::Require(max_events > 0, "max-events must be positive when specified");
        }
        tctscan::WriteFeatureRoot(argv[1], argv[2], max_events);
        return 0;
    }catch(const std::exception& error){
        std::cerr << error.what() << '\n';
        return 1;
    }
}
