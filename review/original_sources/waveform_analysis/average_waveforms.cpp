#include "waveform_io.h"
#include <TFile.h>
#include <TTree.h>
#include <TBranch.h>
#include <TGraph.h>
#include <TColor.h>
#include <TLine.h>
#include <TLatex.h>
#include <TCanvas.h>
#include <TPad.h>
#include <TAxis.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>
#include <array>
#include <charconv>
#include <climits>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <string_view>
namespace fs=std::filesystem;
using tctscan::require;
using tctscan::Shot;
using tctscan::Average;
using tctscan::Alignment;
using namespace tctscan::io;

struct Options {
    fs::path input,output;
    std::vector<Long64_t> events;
    std::vector<int> segments;
    int start=0,count=0; // count=0 means all remaining segments
    bool explicit_segments=false,range_options=false;
    Alignment alignment=Alignment::Trigger;
};
void help(const char* program) {
    std::cout<<"Usage: "<<program<<" INPUT.root [options]\n"
        "  --events IDS            Required measurement-point/event_number IDs,\n"
        "                          e.g. 0,84,168.\n"
        "  --segments IDS|all      Shot/segment_number IDs, e.g. 0:1999 or 0,10,50.\n"
        "                          Ranges are inclusive; default all.\n"
        "  --segment-start S       Alternative: start at S (default 0).\n"
        "  --nsegments N|all       Alternative: use N consecutive shots from S.\n"
        "  --alignment MODE        trigger (default) or sample-index.\n"
        "  --output-dir PATH       Default results/average_waveforms/<run>.\n"
        "One PNG per measurement point: four panels C1..C4, averaged over the\n"
        "selected shots at that same point. Different points are not averaged.\n";
}
Options arguments(int argc,char** argv) {
    require(argc>=2,"Input ROOT file is required; use --help");
    Options o;o.input=argv[1];std::set<std::string> used;
    for(int i=2;i<argc;++i) {
        std::string flag=argv[i];require(used.insert(flag).second,"Repeated option: "+flag);
        require(i+1<argc,"Missing value for "+flag);std::string value=argv[++i];
        if(flag=="--events")o.events=parseNumbers(value,std::numeric_limits<Long64_t>::max());
        else if(flag=="--segments") {
            o.explicit_segments=true;
            if(value!="all") {auto numbers=parseNumbers(value,INT_MAX);o.segments.assign(numbers.begin(),numbers.end());std::sort(o.segments.begin(),o.segments.end());}
        } else if(flag=="--segment-start") {auto n=nonnegative(value);require(n<=INT_MAX,"Segment start too large");o.start=int(n);o.range_options=true;}
        else if(flag=="--nsegments") {
            o.range_options=true;
            if(value!="all") {auto n=nonnegative(value);require(n>0&&n<=INT_MAX,"nsegments must be positive");o.count=int(n);}
        } else if(flag=="--alignment") {
            require(value=="trigger"||value=="sample-index","Alignment must be trigger or sample-index");
            o.alignment=value=="trigger"?Alignment::Trigger:Alignment::SampleIndex;
        } else if(flag=="--output-dir")o.output=value;
        else require(false,"Unknown option: "+flag);
    }
    require(!(o.explicit_segments&&o.range_options),"Use either --segments or --segment-start/--nsegments");
    require(!o.events.empty(),"Measurement points must be specified with --events, e.g. --events 0,84,168");
    o.input=fs::absolute(o.input).lexically_normal();require(fs::is_regular_file(o.input),"Input ROOT not found: "+o.input.string());
    if(o.output.empty())o.output=fs::path("results/average_waveforms")/o.input.stem();
    o.output=fs::absolute(o.output).lexically_normal();return o;
}
std::string padded(Long64_t number,int width) {std::ostringstream s;s<<std::setw(width)<<std::setfill('0')<<number;return s.str();}
std::string safeTag(const std::string& text) {
    std::string s=text;std::replace(s.begin(),s.end(),':','-');std::replace(s.begin(),s.end(),',','_');
    if(s.size()<=64)return s;
    uint64_t hash=14695981039346656037ULL;for(unsigned char c:text){hash^=c;hash*=1099511628211ULL;}
    std::ostringstream out;out<<s.substr(0,40)<<'_'<<std::hex<<hash;return out.str();
}
struct Output {
    Selection selection;
    std::array<Average,4> means;
    fs::path png,csv;
};
std::string basename(const Selection& s,Alignment mode) {
    std::string name="event_"+padded(s.point.id,5)+"_seg"+padded(s.segments.front(),4)+"_n"+std::to_string(s.segments.size())+"_"+modeName(mode);
    if(s.segments.size()>1&&size_t(s.segments.back()-s.segments.front()+1)!=s.segments.size())name+="_sel"+safeTag(selectionText(s.segments));
    return name;
}
void plot(const Output& output,const Options& options,const fs::path& path) {
    const auto& p=output.selection.point;
    // Match the visual conventions of analysis_caenv1742's PlotSupporter:
    // white pads, compact margins and in-pad ROOT annotations.
    // All drawing objects stay alive until the canvas has been saved/destroyed.
    std::array<std::unique_ptr<TGraph>,4> graphs;
    std::array<std::unique_ptr<TLine>,4> zero_lines;
    gStyle->SetOptTitle(0);
    TCanvas canvas("average_canvas","",1600,1200);canvas.SetCanvasSize(1600,1200);
    canvas.SetFillColor(kWhite);canvas.SetBorderMode(0);
    canvas.Divide(2,2,0.008,0.008);
    const std::string run_label="Run: "+options.input.stem().string();
    std::ostringstream position_label;
    position_label<<"(x,y,z) = ("<<p.x<<", "<<p.y<<", "<<p.z<<") #mum";
    auto segment_label="Segments: "+selectionText(output.selection.segments)
        +"; N = "+std::to_string(output.selection.segments.size());
    if(segment_label.size()>58)segment_label="Selected shots: "
        +std::to_string(output.selection.segments.size())+" (IDs in summary)";
    double xmin=std::numeric_limits<double>::infinity(),xmax=-xmin;
    double low=0,high=0;
    for(const auto& mean:output.means) {
        xmin=std::min(xmin,mean.time_s.front()*1e9);
        xmax=std::max(xmax,mean.time_s.back()*1e9);
        const auto limits=std::minmax_element(mean.voltage_V.begin(),mean.voltage_V.end());
        low=std::min(low,*limits.first*1e3);
        high=std::max(high,*limits.second*1e3);
    }
    // Common voltage scale for C1..C4 at this measurement point.
    // Include zero and reserve the same metadata space on every pad.
    const double span=std::max(high-low,1e-3);
    const double ymin=low-0.10*span,ymax=high+0.60*span;
    const std::array<int,4> colors={
        TColor::GetColor("#0072B2"),TColor::GetColor("#D55E00"),
        TColor::GetColor("#009E73"),TColor::GetColor("#CC79A7")
    };
    for(int ch=0;ch<4;++ch) {
        const auto& mean=output.means[ch];require(mean.time_s.size()<=INT_MAX,"Too many plot points");
        canvas.cd(ch+1);
        gPad->SetFillColor(kWhite);gPad->SetFrameFillColor(kWhite);gPad->SetBorderMode(0);
        gPad->SetGrid(0,0);gPad->SetTicks(1,1);
        gPad->SetLeftMargin(0.13);gPad->SetRightMargin(0.03);
        gPad->SetBottomMargin(0.12);gPad->SetTopMargin(0.03);
        auto& graph=graphs[ch];graph=std::make_unique<TGraph>(int(mean.time_s.size()));
        for(size_t i=0;i<mean.time_s.size();++i)graph->SetPoint(int(i),mean.time_s[i]*1e9,mean.voltage_V[i]*1e3);
        graph->SetTitle(";Time relative to trigger [ns];Mean voltage [mV]");
        graph->SetLineColor(colors[ch]);graph->SetLineWidth(2);
        graph->SetMinimum(ymin);graph->SetMaximum(ymax);
        graph->Draw("AL");graph->GetXaxis()->SetLimits(xmin,xmax);
        for(auto* axis:{graph->GetXaxis(),graph->GetYaxis()}) {
            axis->SetTitleFont(42);axis->SetLabelFont(42);
            axis->SetTitleSize(0.045);axis->SetLabelSize(0.04);
            axis->SetNdivisions(510);
        }
        graph->GetXaxis()->SetTitleOffset(1.0);graph->GetYaxis()->SetTitleOffset(1.1);
        zero_lines[ch]=std::make_unique<TLine>(xmin,0,xmax,0);
        zero_lines[ch]->SetLineColor(kGray+1);zero_lines[ch]->SetLineStyle(2);zero_lines[ch]->Draw();
        graph->Draw("L SAME");
        TLatex label;label.SetNDC();label.SetTextFont(42);label.SetTextSize(0.04);
        label.SetTextColor(colors[ch]);
        label.DrawLatex(0.17,0.925,("#bf{C"+std::to_string(ch+1)+"}").c_str());
        label.SetTextColor(kBlack);label.SetTextSize(0.033);
        label.DrawLatex(0.31,0.925,("Event: "+std::to_string(p.id)).c_str());
        const double run_size=std::min(0.033,1.15/std::max(size_t(1),run_label.size()));
        label.SetTextSize(run_size);label.DrawLatex(0.17,0.875,run_label.c_str());
        label.SetTextSize(0.033);
        label.DrawLatex(0.17,0.825,position_label.str().c_str());
        label.DrawLatex(0.17,0.775,segment_label.c_str());
        const auto clipped_label="Clipped shots: "+std::to_string(mean.n_clipped)
            +" / "+std::to_string(mean.n_used);
        label.DrawLatex(0.17,0.725,clipped_label.c_str());
    }
    canvas.Modified();canvas.Update();canvas.SaveAs(path.c_str());
    require(fs::is_regular_file(path)&&fs::file_size(path)>8,"PNG output failed: "+path.string());
    std::ifstream png(path,std::ios::binary);std::array<unsigned char,8> signature{};png.read(reinterpret_cast<char*>(signature.data()),8);
    require(signature==std::array<unsigned char,8>{137,80,78,71,13,10,26,10},"Output is not a PNG");
}
void saveMeans(const Output& output,const fs::path& path) {
    std::ofstream csv(path);require(bool(csv),"Cannot create average CSV");csv<<std::setprecision(17);
    csv<<"event_number,channel,sample_index,time_s,mean_voltage_V,n_used,n_clipped\n";
    for(int ch=0;ch<4;++ch) {
        const auto& m=output.means[ch];
        for(size_t i=0;i<m.time_s.size();++i)csv<<output.selection.point.id<<','<<ch+1<<','<<i<<','<<m.time_s[i]<<','<<m.voltage_V[i]<<','<<m.n_used<<','<<m.n_clipped<<'\n';
    }
    csv.close();require(bool(csv),"Average CSV write failed");
}
void saveSummary(const std::vector<Output>& outputs,const Options& options,const fs::path& path) {
    std::ofstream csv(path);require(bool(csv),"Cannot create summary CSV");csv<<std::setprecision(17);
    csv<<"input_root,run,event_number,x_um,y_um,z_um,channel,alignment,segments,n_used,n_clipped,dt_s,t0_min_s,t0_max_s,time_min_s,time_max_s,n_output_samples,png,average_csv\n";
    for(const auto& output:outputs)for(int ch=0;ch<4;++ch) {
        const auto& p=output.selection.point;const auto& m=output.means[ch];
        csv<<csvQuote(options.input.string())<<','<<csvQuote(options.input.stem().string())<<','<<p.id<<','<<p.x<<','<<p.y<<','<<p.z<<','<<ch+1<<','<<modeName(options.alignment)<<','<<csvQuote(selectionText(output.selection.segments))<<','<<m.n_used<<','<<m.n_clipped<<','<<m.dt_s<<','<<m.t0_min_s<<','<<m.t0_max_s<<','<<m.time_s.front()<<','<<m.time_s.back()<<','<<m.time_s.size()<<','<<csvQuote(output.png.string())<<','<<csvQuote(output.csv.string())<<'\n';
    }
    csv.close();require(bool(csv),"Summary CSV write failed");
}
struct StagingDirectory {
    fs::path path;
    explicit StagingDirectory(const fs::path& output):path(output/(".average_waveforms_tmp_"+std::to_string(gSystem->GetPid()))) {
        require(fs::create_directory(path),"Cannot create staging directory: "+path.string());
    }
    ~StagingDirectory(){std::error_code ec;fs::remove_all(path,ec);}
};
int main(int argc,char** argv) {
    try {
        for(int i=1;i<argc;++i)if(std::string(argv[i])=="--help"){help(argv[0]);return 0;}
        auto options=arguments(argc,argv);gROOT->SetBatch(kTRUE);gStyle->SetOptStat(0);gStyle->SetTitleFontSize(0.04);
        TFile input(options.input.c_str(),"READ");require(!input.IsZombie()&&!input.TestBit(TFile::kRecovered),"Invalid/recovered ROOT file");
        auto* info=input.Get<TTree>("scan_info");auto* wave=input.Get<TTree>("waveforms");require(info&&wave,"Missing scan_info or waveforms TTree");
        auto selected=choose(readPoints(*info),options);indexEntries(*wave,selected);
        std::vector<Long64_t> ids;for(const auto& s:selected)ids.push_back(s.point.id);
        std::string segment_tag=options.explicit_segments?(options.segments.empty()?"all":selectionText(options.segments))
            : "start"+std::to_string(options.start)+"_n"+(options.count?std::to_string(options.count):"all");
        const auto summary=options.output/("summary_events_"+safeTag(selectionText(ids))+"_segments_"+safeTag(segment_tag)+"_"+modeName(options.alignment)+".csv");
        require(!fs::exists(summary),"Output already exists: "+summary.string());
        std::vector<Output> outputs;
        for(auto& s:selected) {
            Output out;out.selection=std::move(s);auto name=basename(out.selection,options.alignment);
            out.png=options.output/(name+".png");out.csv=options.output/(name+".csv");
            require(!fs::exists(out.png)&&!fs::exists(out.csv),"Output already exists for "+name+"; choose a different --output-dir");outputs.push_back(std::move(out));
        }
        for(auto& out:outputs) {
            out.means=readAndAverage(*wave,out.selection,options.alignment);
            std::cout<<"event="<<out.selection.point.id<<", segments="<<selectionText(out.selection.segments)<<", N="<<out.selection.segments.size()<<", points C1..C4=";
            for(const auto& m:out.means)std::cout<<m.time_s.size()<<' ';
            std::cout<<std::endl;
        }
        fs::create_directories(options.output);StagingDirectory staging(options.output);
        for(const auto& out:outputs){plot(out,options,staging.path/out.png.filename());saveMeans(out,staging.path/out.csv.filename());}
        saveSummary(outputs,options,staging.path/summary.filename());
        // Exclusive copies refuse overwrite even if another process creates a target.
        for(const auto& out:outputs) {
            fs::copy_file(staging.path/out.png.filename(),out.png,fs::copy_options::none);
            fs::copy_file(staging.path/out.csv.filename(),out.csv,fs::copy_options::none);
            std::cout<<"PNG: "<<out.png<<'\n';
        }
        fs::copy_file(staging.path/summary.filename(),summary,fs::copy_options::none);std::cout<<"Summary: "<<summary<<std::endl;return 0;
    } catch(const std::exception& e) {std::cerr<<"ERROR: "<<e.what()<<'\n';return 1;}
}
