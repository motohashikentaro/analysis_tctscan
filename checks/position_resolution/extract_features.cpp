#include "analysis_support.h"
#include "event_selection.h"
#include "rootfile_reader.h"
#include "pulse_charge.h"
#include <TMD5.h>
#include <TROOT.h>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <set>

using namespace tctscan;
namespace fs=std::filesystem;

int main(int argc, char** argv) {
    try {
        if(argc==2 && std::string(argv[1])=="--help") {
            std::cout<<"extract_position_features INPUT.root OUTPUT_DIR [--segments 0:99] [--events IDS] "
                "[--threshold-mv MV] [--baseline-window-ns L:U] [--signal-window-ns L:U]\n"
                "Defaults: config/analysis_quality.json (compiled by make)\n";
            return 0;
        }
        Require(argc>=3,"Expected INPUT.root OUTPUT_DIR");
        FeatureCondition condition; SegmentSelection segments; std::vector<long long> events;
        double threshold=quality_defaults::kChargeThresholdMv;
        std::set<std::string> seen;
        for(int i=3; i<argc; ++i) {
            std::string flag=argv[i];
            Require(seen.insert(flag).second && i+1<argc,"Repeated option or missing value: "+flag);
            std::string value=argv[++i];
            if(flag=="--segments") for(auto n:ParseNumbers(value,1000000)) segments.numbers.push_back(int(n));
            else if(flag=="--events") events=ParseNumbers(value,1000000000);
            else if(flag=="--baseline-window-ns") condition.baseline=ParseTimeWindow(value);
            else if(flag=="--signal-window-ns") condition.signal=ParseTimeWindow(value);
            else if(flag=="--threshold-mv") {
                size_t end=0; threshold=std::stod(value,&end);
                Require(end==value.size() && std::isfinite(threshold) && threshold>0,"Invalid threshold");
            } else Require(false,"Unknown option: "+flag);
        }
        ValidateFeatureCondition(condition);
        const fs::path input=fs::absolute(argv[1]), output=fs::absolute(argv[2]);
        Require(!fs::exists(output),"Output exists: "+output.string());
        RootfileReader reader(input);
        if(events.empty()) for(const auto& p:reader.GetScanPoints()) events.push_back(p.event_number);
        auto selections=SelectEvents(reader,events,segments);
        Require(!selections.empty(),"No measurement points selected");
        std::vector<long long> ids;
        for(const auto& s:selections) ids.push_back(s.point.event_number);
        reader.IndexEvents(ids);
        fs::create_directories(output);
        std::ofstream meta(output/"extraction.json");
        std::unique_ptr<TMD5> digest(TMD5::FileChecksum(input.c_str()));
        Require(bool(digest),"Cannot checksum input");
        meta<<std::setprecision(17)<<"{\"input_root\":"<<JsonQuote(input.string())
            <<",\"input_md5\":"<<JsonQuote(digest->AsString())
            <<",\"source_directory\":"<<JsonQuote(reader.GetSourceDirectory())
            <<",\"root_version\":"<<JsonQuote(gROOT->GetVersion())
            <<",\"quality_profile\":"<<quality_defaults::kProfileJson
            <<",\"threshold_mv\":"<<threshold
            <<",\"baseline_window_ns\":["<<condition.baseline.begin_ns<<','<<condition.baseline.end_ns
            <<"],\"signal_window_ns\":["<<condition.signal.begin_ns<<','<<condition.signal.end_ns<<"]}\n";
        meta.close(); Require(bool(meta),"Failed writing metadata");
        std::ofstream csv(output/"features.csv"); csv<<std::setprecision(17);
        csv<<"event_number,segment_number,x_um,y_um,z_um,channel,amplitude_mv,baseline_mv,noise_mv,"
             "charge_mv_ns,above_mv_ns,pedestal_mv_ns,left_ns,right_ns,status,charge_status\n";
        for(const auto& selection:selections) {
            for(int segment:selection.segments) {
                auto shot=reader.ReadShot(selection.point.event_number,segment);
                for(int ch=0; ch<kNChannels; ++ch) {
                    const auto f=position_check::Extract(shot.waveforms[ch],condition,threshold);
                    csv<<shot.event_number<<','<<segment<<','<<shot.position.x_um<<','<<shot.position.y_um
                        <<','<<shot.position.z_um<<','<<ch+1;
                    for(double v:{f.amplitude,f.baseline,f.noise,f.charge,f.above,f.pedestal,f.left,f.right}) {
                        csv<<','; if(std::isfinite(v)) csv<<v;
                    }
                    csv<<','<<f.status<<','<<f.charge_status<<'\n';
                }
            }
            std::cout<<"Extracted event "<<selection.point.event_number<<" ("<<selection.segments.size()<<" shots)\n";
        }
        csv.close(); Require(bool(csv),"Failed writing features");
        std::ofstream complete(output/"COMPLETE"); complete<<"features only\n";
    } catch(const std::exception& e) {std::cerr<<e.what()<<'\n'; return 1;}
    return 0;
}
