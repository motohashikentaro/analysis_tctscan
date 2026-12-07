#include "waveform_io.h"
#include "scan_amplitude_math.h"
#include <TFile.h>
#include <TNamed.h>
#include <TGraph.h>
#include <TMultiGraph.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TColor.h>
#include <TAxis.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
namespace fs=std::filesystem;
using namespace tctscan;
using namespace tctscan::io;
struct Options {
    fs::path input,output;
    std::vector<Long64_t> events;
    std::vector<int> segments;
    int start=0,count=0;
    bool explicit_segments=false,range_options=false;
    Alignment alignment=Alignment::Trigger;
    TimeWindow baseline{},signal{};
};
void help(const char* name) {
    std::cout<<"Usage: "<<name<<" INPUT.root --baseline-window-ns A:B --signal-window-ns C:D [options]\n"
        "Only source_trace_directory names ending in _1dX, _1dY or _1dZ are accepted.\n"
        "All positions are analyzed; height = baseline(mean waveform) - its signal minimum.\n"
        "  --segments IDS|all      Inclusive shot IDs/ranges, e.g. 0:1999; default all\n"
        "  --segment-start S       Alternative consecutive selection, default 0\n"
        "  --nsegments N|all       Alternative shot count from S, default all\n"
        "  --alignment MODE        trigger (default) or sample-index\n"
        "  --output-dir PATH       Default results/scan_amplitude/<run>\n"
        "Both time windows are mandatory and measured relative to trigger in ns.\n";
}
double number(const std::string& s) {
    size_t used=0;double value=std::stod(s,&used);
    require(used==s.size()&&std::isfinite(value),"Invalid finite number: "+s);return value;
}
TimeWindow timeWindow(const std::string& text) {
    auto colon=text.find(':');require(colon!=std::string::npos,"Window must have form START:END");
    return {number(text.substr(0,colon)),number(text.substr(colon+1))};
}
Options arguments(int argc,char** argv) {
    require(argc>=2,"Input ROOT is required; see --help");Options o;o.input=argv[1];std::set<std::string> seen;
    for(int i=2;i<argc;++i) {
        std::string flag=argv[i];require(seen.insert(flag).second,"Repeated option: "+flag);
        require(i+1<argc,"Missing value for "+flag);std::string value=argv[++i];
        if(flag=="--baseline-window-ns")o.baseline=timeWindow(value);
        else if(flag=="--signal-window-ns")o.signal=timeWindow(value);
        else if(flag=="--segments") {
            o.explicit_segments=true;
            if(value!="all") {auto values=parseNumbers(value,INT_MAX);o.segments.assign(values.begin(),values.end());std::sort(o.segments.begin(),o.segments.end());}
        } else if(flag=="--segment-start") {
            auto n=nonnegative(value);require(n<=INT_MAX,"Segment start too large");o.start=int(n);o.range_options=true;
        } else if(flag=="--nsegments") {
            o.range_options=true;
            if(value!="all"){auto n=nonnegative(value);require(n>0&&n<=INT_MAX,"nsegments must be positive");o.count=int(n);}
        } else if(flag=="--alignment") {
            require(value=="trigger"||value=="sample-index","Unknown alignment");o.alignment=value=="trigger"?Alignment::Trigger:Alignment::SampleIndex;
        } else if(flag=="--output-dir")o.output=value;
        else require(false,"Unknown option: "+flag);
    }
    require(seen.count("--baseline-window-ns")&&seen.count("--signal-window-ns"),"Both --baseline-window-ns and --signal-window-ns are required");
    validateWindows(o.baseline,o.signal);
    require(!(o.explicit_segments&&o.range_options),"Use either --segments or --segment-start/--nsegments");
    o.input=fs::absolute(o.input).lexically_normal();require(fs::is_regular_file(o.input),"Input ROOT not found");
    if(o.output.empty())o.output=fs::path("results/scan_amplitude")/o.input.stem();
    o.output=fs::absolute(o.output).lexically_normal();return o;
}
std::string jsonQuote(const std::string& text) {
    std::ostringstream out;out<<'"';
    for(unsigned char c:text) {
        switch(c) {
            case '"':out<<"\\\"";break;case '\\':out<<"\\\\";break;
            case '\n':out<<"\\n";break;case '\r':out<<"\\r";break;case '\t':out<<"\\t";break;
            default:if(c<32)out<<"\\u"<<std::hex<<std::setw(4)<<std::setfill('0')<<int(c)<<std::dec;else out<<char(c);
        }
    }
    return out.str()+'"';
}
struct Result {
    Point point;
    std::array<AmplitudeMeasurement,4> channels;
    std::array<size_t,4> clipped;
};
struct RunResult {
    char axis;
    std::string source;
    std::vector<int> segments;
    std::vector<Result> points;
};
RunResult inspectSource(TFile& input) {
    auto* source=input.Get<TNamed>("source_trace_directory");
    require(source&&std::string(source->GetTitle()).size(),"Missing source_trace_directory metadata; cannot establish 1D scan");
    RunResult run;run.source=source->GetTitle();run.axis=scanAxis(run.source);
    return run;
}
RunResult analyze(TFile& input,Options& options,RunResult run) {
    // The dimensionality gate above intentionally precedes waveform/tree access.
    auto* info=input.Get<TTree>("scan_info");require(info,"Missing scan_info TTree");
    auto points=readPoints(*info);std::vector<ScanPosition> coordinates;
    for(const auto& p:points)coordinates.push_back({p.x,p.y,p.z});
    auto order=sortedScanPositions(coordinates,run.axis);
    std::vector<Point> sorted;for(auto i:order)sorted.push_back(points[i]);
    for(const auto& p:sorted)options.events.push_back(p.id);
    auto selections=choose(sorted,options);run.segments=selections.front().segments;
    for(const auto& s:selections)require(s.segments==run.segments,"All positions must use the same shot IDs; specify a common explicit selection");
    auto* wave=input.Get<TTree>("waveforms");require(wave,"Missing waveforms TTree");indexEntries(*wave,selections);
    size_t done=0;
    for(const auto& selection:selections) {
        auto means=readAndAverage(*wave,selection,options.alignment);
        Result result;result.point=selection.point;
        for(int ch=0;ch<4;++ch) {
            try {result.channels[ch]=measureAmplitude(means[ch],options.baseline,options.signal);}
            catch(const std::exception& e) {throw std::runtime_error("event "+std::to_string(selection.point.id)+", C"+std::to_string(ch+1)+": "+e.what());}
            result.clipped[ch]=means[ch].n_clipped;
        }
        run.points.push_back(result);++done;
        if(done%20==0||done==selections.size())std::cout<<done<<'/'<<selections.size()<<" positions, axis "<<run.axis<<", N="<<run.segments.size()<<std::endl;
    }
    return run;
}
void draw(const RunResult& run,const Options& options,const fs::path& target) {
    TMultiGraph curves;TLegend legend(0.82,0.76,0.95,0.96);legend.SetBorderSize(0);legend.SetFillStyle(0);legend.SetTextFont(42);legend.SetTextSize(0.034);
    TCanvas canvas("scan_amplitude_canvas","",1200,800);canvas.SetCanvasSize(1200,800);
    canvas.SetFillColor(kWhite);canvas.SetBorderMode(0);canvas.SetTicks(1,1);
    canvas.SetLeftMargin(0.12);canvas.SetRightMargin(0.03);canvas.SetBottomMargin(0.13);canvas.SetTopMargin(0.03);
    const std::array<int,4> colors={TColor::GetColor("#0072B2"),TColor::GetColor("#D55E00"),TColor::GetColor("#009E73"),TColor::GetColor("#CC79A7")};
    const int markers[4]={20,21,22,23};double low=0,high=0;std::array<size_t,4> clips{};
    require(run.points.size()<=INT_MAX,"Too many positions to plot");
    for(int ch=0;ch<4;++ch) {
        auto graph=std::make_unique<TGraph>(int(run.points.size()));graph->SetName(("amplitude_C"+std::to_string(ch+1)).c_str());
        graph->SetMarkerColor(colors[ch]);graph->SetMarkerStyle(markers[ch]);graph->SetMarkerSize(0.55);
        for(size_t i=0;i<run.points.size();++i) {
            const auto& p=run.points[i];double value=p.channels[ch].amplitude_mV;
            graph->SetPoint(int(i),scanCoordinate({p.point.x,p.point.y,p.point.z},run.axis),value);
            low=std::min(low,value);high=std::max(high,value);clips[ch]+=p.clipped[ch];
        }
        legend.AddEntry(graph.get(),("C"+std::to_string(ch+1)).c_str(),"p");curves.Add(graph.release(),"P");
    }
    const double span=std::max(high-low,1e-3);
    curves.SetMinimum(low-0.07*span);curves.SetMaximum(high+0.60*span);
    std::string title=";"+std::string(1,run.axis)+" position [#mum];Amplitude [mV]";
    curves.SetTitle(title.c_str());curves.Draw("A");
    for(auto* axis:{curves.GetXaxis(),curves.GetYaxis()}) {axis->SetTitleFont(42);axis->SetLabelFont(42);axis->SetTitleSize(0.045);axis->SetLabelSize(0.04);axis->SetNdivisions(510);}
    curves.GetXaxis()->SetTitleOffset(1.1);curves.GetYaxis()->SetTitleOffset(1.1);
    curves.GetXaxis()->SetLimits(scanCoordinate({run.points.front().point.x,run.points.front().point.y,run.points.front().point.z},run.axis),
        scanCoordinate({run.points.back().point.x,run.points.back().point.y,run.points.back().point.z},run.axis));
    TLatex label;label.SetNDC();label.SetTextFont(42);label.SetTextSize(0.029);
    std::ostringstream info;info<<"Run: "<<options.input.stem().string()<<"  |  1d"<<run.axis<<"  |  positions: "<<run.points.size();label.DrawLatex(0.15,0.93,info.str().c_str());
    auto shots="Shots / position: "+std::to_string(run.segments.size())+"  |  segments: "+selectionText(run.segments);
    if(shots.size()>95)shots="Shots / position: "+std::to_string(run.segments.size())+" (selected IDs in conditions.json)";
    label.DrawLatex(0.15,0.885,shots.c_str());
    std::ostringstream windows;windows<<"Baseline: "<<options.baseline.begin_ns<<".."<<options.baseline.end_ns<<" ns  |  Signal: "<<options.signal.begin_ns<<".."<<options.signal.end_ns<<" ns";label.DrawLatex(0.15,0.84,windows.str().c_str());
    std::ostringstream clip;clip<<"Clipped shots: C1="<<clips[0]<<", C2="<<clips[1]<<", C3="<<clips[2]<<", C4="<<clips[3];label.DrawLatex(0.15,0.795,clip.str().c_str());
    legend.Draw();canvas.Modified();canvas.Update();canvas.SaveAs(target.c_str());
    require(fs::is_regular_file(target)&&fs::file_size(target)>8,"PNG write failed");
    std::ifstream png(target,std::ios::binary);std::array<unsigned char,8> signature{};png.read(reinterpret_cast<char*>(signature.data()),8);
    require(signature==std::array<unsigned char,8>{137,80,78,71,13,10,26,10},"Invalid PNG output");
}
void saveCsv(const RunResult& run,const fs::path& target) {
    std::ofstream csv(target);require(bool(csv),"Cannot create amplitudes CSV");csv<<std::setprecision(17);
    csv<<"event_number,x_um,y_um,z_um,scan_axis,position_um,channel,amplitude_mV,baseline_mV,peak_voltage_mV,peak_time_ns,n_used,n_clipped,segments,n_baseline_samples,n_signal_samples,peak_at_window_edge,negative_amplitude\n";
    for(const auto& p:run.points)for(int ch=0;ch<4;++ch) {
        const auto& m=p.channels[ch];
        csv<<p.point.id<<','<<p.point.x<<','<<p.point.y<<','<<p.point.z<<','<<run.axis<<','<<scanCoordinate({p.point.x,p.point.y,p.point.z},run.axis)<<','<<ch+1<<','
            <<m.amplitude_mV<<','<<m.baseline_mV<<','<<m.peak_voltage_mV<<','<<m.peak_time_ns<<','<<run.segments.size()<<','<<p.clipped[ch]<<','<<csvQuote(selectionText(run.segments))<<','
            <<m.n_baseline_samples<<','<<m.n_signal_samples<<','<<m.peak_at_window_edge<<','<<m.negative_amplitude<<'\n';
    }
    csv.close();require(bool(csv),"Amplitudes CSV write failed");
}
void saveConditions(const RunResult& run,const Options& o,const fs::path& target,int argc,char** argv) {
    size_t edge=0,negative=0;for(const auto& p:run.points)for(const auto& m:p.channels){edge+=m.peak_at_window_edge;negative+=m.negative_amplitude;}
    std::ofstream json(target);require(bool(json),"Cannot create conditions JSON");json<<std::setprecision(17);
    json<<"{\n  \"input_root\": "<<jsonQuote(o.input.string())<<",\n  \"source_trace_directory\": "<<jsonQuote(run.source)<<",\n  \"scan_axis\": "<<jsonQuote(std::string(1,run.axis))
        <<",\n  \"amplitude_definition\": \"baseline_mean_of_average_waveform_minus_signal_minimum\",\n  \"polarity\": \"negative\",\n  \"amplitude_unit\": \"mV\",\n  \"position_unit\": \"um\",\n  \"time_unit\": \"ns\",\n  \"alignment\": "<<jsonQuote(modeName(o.alignment))
        <<",\n  \"baseline_window_ns\": ["<<o.baseline.begin_ns<<','<<o.baseline.end_ns<<"],\n  \"signal_window_ns\": ["<<o.signal.begin_ns<<','<<o.signal.end_ns<<"],\n  \"segments\": "<<jsonQuote(selectionText(run.segments))
        <<",\n  \"n_used_per_position\": "<<run.segments.size()<<",\n  \"n_positions\": "<<run.points.size()<<",\n  \"peak_at_window_edge_channel_points\": "<<edge<<",\n  \"negative_amplitude_channel_points\": "<<negative
        <<",\n  \"output_directory\": "<<jsonQuote(o.output.string())<<",\n  \"argv\": [";
    for(int i=0;i<argc;++i){if(i)json<<',';json<<jsonQuote(argv[i]);}
    json<<"]\n}\n";json.close();require(bool(json),"Conditions JSON write failed");
    std::cout<<"Peak at signal-window edge: "<<edge<<" channel-points; negative amplitude: "<<negative<<std::endl;
}
struct StagingDirectory {
    fs::path path;
    explicit StagingDirectory(const fs::path& output):path(output/(".scan_amplitude_tmp_"+std::to_string(gSystem->GetPid()))) {require(fs::create_directory(path),"Cannot create staging directory");}
    ~StagingDirectory(){std::error_code ec;fs::remove_all(path,ec);}
};
int main(int argc,char** argv) {
    try {
        for(int i=1;i<argc;++i)if(std::string(argv[i])=="--help"){help(argv[0]);return 0;}
        auto options=arguments(argc,argv);gROOT->SetBatch(kTRUE);gStyle->SetOptStat(0);gStyle->SetOptTitle(0);
        TFile input(options.input.c_str(),"READ");require(!input.IsZombie()&&!input.TestBit(TFile::kRecovered),"Invalid/recovered ROOT input");
        // No output is created until the dimensionality, coordinates and all averages pass.
        auto run=inspectSource(input);
        const std::array<std::string,3> names={"amplitude_vs_"+std::string(1,char(std::tolower(run.axis)))+".png","amplitudes.csv","conditions.json"};
        for(const auto& name:names)require(!fs::exists(options.output/name),"Output already exists: "+(options.output/name).string());
        run=analyze(input,options,std::move(run));
        fs::create_directories(options.output);StagingDirectory staging(options.output);
        draw(run,options,staging.path/names[0]);saveCsv(run,staging.path/names[1]);saveConditions(run,options,staging.path/names[2],argc,argv);
        for(const auto& name:names)fs::copy_file(staging.path/name,options.output/name,fs::copy_options::none);
        std::cout<<"PNG: "<<options.output/names[0]<<"\nCSV: "<<options.output/names[1]<<std::endl;return 0;
    } catch(const std::exception& e){std::cerr<<"ERROR: "<<e.what()<<std::endl;return 1;}
}
