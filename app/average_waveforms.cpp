#include "analysis_support.h"
#include "event_selection.h"
#include "feature_analysis_bridge.h"
#include "rootfile_reader.h"
#include "waveform_analyzer.h"
#include "waveform_plotter.h"
#include "plot_supporter.h"
#include <climits>
#include <algorithm>
#include <cctype>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <optional>
#include <set>
#include <unistd.h>

int main(int argc,char** argv){
    using namespace tctscan;
    namespace fs=std::filesystem;
    fs::path work;
    try{
        if(argc==2 && std::string(argv[1])=="--help"){
            std::cout<<"average_waveforms RAW.root --samples IDS|all [--events IDS|all] [--alignment trigger|sample-index]\n"
                     <<"  --tag NAME | --output-dir PATH; --x-range LOW:HIGH; --y-range LOW:HIGH; --individual-plots\n";
            return 0;
        }
        Require(argc>=4,"Expected RAW.root --samples IDS|all; see --help");
        fs::path input=fs::absolute(argv[1]),output;
        std::string sample_text,event_text="all",tag="standard";
        AverageCondition condition;
        std::optional<std::pair<double,double>> xr,yr;
        bool individual=false;
        std::set<std::string> seen;
        for(int i=2;i<argc;++i){
            const std::string flag=argv[i];Require(seen.insert(flag).second,"Repeated option: "+flag);
            if(flag=="--individual-plots"){individual=true;continue;}
            Require(i+1<argc,"Missing value for "+flag);const std::string value=argv[++i];
            if(flag=="--samples")sample_text=value;
            else if(flag=="--events")event_text=value;
            else if(flag=="--tag")tag=value;
            else if(flag=="--output-dir")output=fs::absolute(value);
            else if(flag=="--x-range")xr=ParseRange(value);
            else if(flag=="--y-range")yr=ParseRange(value);
            else if(flag=="--alignment"){
                Require(value=="trigger" || value=="sample-index","Unknown alignment");
                condition.alignment=value=="trigger"?Alignment::kTrigger:Alignment::kSampleIndex;
            }else Require(false,"Unknown option: "+flag);
        }
        Require(!sample_text.empty(),"Explicit --samples is required");
        Require(!tag.empty() && fs::path(tag).filename()==tag && tag!="." && tag!="..","Invalid tag");
        for(const auto& part:fs::weakly_canonical(input)){
            std::string name=part.string();
            std::transform(name.begin(),name.end(),name.begin(),[](unsigned char c){return std::tolower(c);});
            Require(name!="results","Average input must not come from results");
        }
        RootfileReader reader(input);
        std::vector<long long> samples;
        if(sample_text=="all")for(const auto& p:reader.GetScanPoints())samples.push_back(p.event_number);
        else samples=ParseNumbers(sample_text,LLONG_MAX);
        SegmentSelection events;
        if(event_text!="all"){
            auto ids=ParseNumbers(event_text,INT_MAX);events.numbers.assign(ids.begin(),ids.end());
        }
        auto selections=SelectEvents(reader,samples,events);
        reader.IndexEvents(samples);
        if(output.empty())output=fs::path(TCTSCAN_PROJECT_ROOT)/"results"/input.stem()/"average_waveforms"/tag;
        else if(!seen.count("--tag"))tag=output.filename().string();
        Require(!fs::exists(output),"Output already exists: "+output.string());
        fs::create_directories(output.parent_path());
        work=output.parent_path()/("."+output.filename().string()+".partial_"+std::to_string(getpid()));
        Require(!fs::exists(work),"Partial directory already exists");
        fs::create_directories(work/"waveforms");fs::create_directories(work/".internal");
        const auto size=fs::file_size(input);const auto modified=fs::last_write_time(input);
        PlotSupporter::Initialize();
        std::ofstream report(work/".internal/conditions.json");report<<std::setprecision(17);
        report<<"{\"analysis\":\"average_waveforms\",\"tag\":"<<JsonQuote(tag)<<",\"input\":"<<JsonQuote(input.string())
              <<",\"input_uuid\":"<<JsonQuote(reader.GetInputUuid())<<",\"input_bytes\":"<<size
              <<",\"samples\":"<<JsonQuote(sample_text)<<",\"events\":"<<JsonQuote(event_text)
              <<",\"alignment\":"<<JsonQuote(AlignmentName(condition.alignment))<<",\"individual_plots\":"<<(individual?"true":"false")<<",\"plots\":[";
        bool comma=false;
        for(const auto& selection:selections){
            AveragedEvent average;
            average.point=selection.point;average.segments=selection.segments;
            average.waveforms=AverageWaveforms(reader.ReadShots(selection.point.event_number,selection.segments),condition);
            for(int ch=-1;ch<(individual?4:0);++ch){
                const std::string file="waveforms/sample_"+PaddedNumber(selection.point.event_number)+(ch<0?"":"_C"+std::to_string(ch+1))+".png";
                auto limits=DrawAverageWaveforms(average,input.stem().string(),work/file,xr,yr,ch);
                if(comma)report<<',';
                comma=true;
                report<<"{\"file\":"<<JsonQuote(file)<<",\"sample_id\":"<<selection.point.event_number<<",\"channel\":"<<ch
                      <<",\"n_events\":"<<selection.segments.size()<<",\"position\":["<<selection.point.position.x_um<<','<<selection.point.position.y_um<<','<<selection.point.position.z_um
                      <<"],\"x_range\":["<<limits[0]<<','<<limits[1]<<"],\"y_range\":["<<limits[2]<<','<<limits[3]<<"],\"clipped\":[";
                for(int i=0;i<4;++i){if(i)report<<',';report<<average.waveforms[i].n_clipped;}report<<"]}";
            }
            std::cout<<"sample="<<selection.point.event_number<<"; events="<<selection.segments.size()<<'\n';
        }
        report<<"]}\n";report.close();Require(bool(report),"Failed writing average conditions");
        Require(fs::file_size(input)==size && fs::last_write_time(input)==modified,"Input changed during averaging");
        Require(RunPythonScript("write_average_report.py",{work.string()})==0,"Average report generation failed");
        Require(!fs::exists(output),"Output appeared during averaging");fs::rename(work,output);
        std::cout<<"Saved "<<output<<'\n';return 0;
    }catch(const std::exception& error){
        if(!work.empty() && fs::is_directory(work/".internal")){
            std::ofstream failure(work/".internal/failure.json");failure<<"{\"error\":"<<JsonQuote(error.what())<<"}\n";
        }
        std::cerr<<error.what()<<'\n';return 1;
    }
}
