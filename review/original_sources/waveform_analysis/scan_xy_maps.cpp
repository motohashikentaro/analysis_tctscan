#include "waveform_io.h"
#include "scan_xy_math.h"
#include <TFile.h>
#include <TNamed.h>
#include <TH2D.h>
#include <TCanvas.h>
#include <TPad.h>
#include <TLatex.h>
#include <TColor.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TPaletteAxis.h>
#include <TGaxis.h>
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
        "Only source_trace_directory names ending in _2dXY or _2dYX are accepted.\n"
        "All positions are analyzed; height = baseline(mean waveform) - its signal minimum.\n"
        "  --segments IDS|all      Inclusive shot IDs/ranges, e.g. 0:1999; default all\n"
        "  --segment-start S       Alternative consecutive selection, default 0\n"
        "  --nsegments N|all       Alternative shot count from S, default all\n"
        "  --alignment MODE        trigger (default) or sample-index\n"
        "  --output-dir PATH       Default results/scan_xy_maps/<run>\n"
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
    if(o.output.empty())o.output=fs::path("results/scan_xy_maps")/o.input.stem();
    o.output=fs::weakly_canonical(o.output);
    auto project=fs::canonical(fs::current_path());
    require(fs::is_regular_file(project/"waveform_analysis/scan_xy_maps.cpp"),"Run from analysis_tctscan project root");
    auto rel=o.output.lexically_relative(project);
    require(!rel.empty()&&rel!="."&&*rel.begin()!="..","Output must be inside analysis_tctscan");
    require(!fs::exists(o.output),"Output directory already exists; choose another --output-dir");return o;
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
struct PositionResult {
    Point point;
    size_t ix,iy;
    std::array<AmplitudeMeasurement,4> channels;
    std::array<size_t,4> clipped{};
    xy::Ranked ranked;
    bool any_clipped=false,any_edge=false,any_negative=false;
};
struct Run {
    std::string source,acquisition;
    xy::Grid grid;
    std::vector<int> segments;
    std::vector<PositionResult> points;
    double zmin=INFINITY,zmax=-INFINITY;
};
Run analyze(TFile& input,Options& o) {
    auto source=input.Get<TNamed>("source_trace_directory");require(source&&*source->GetTitle(),"Missing source_trace_directory");
    Run r;r.source=source->GetTitle();r.acquisition=xy::scanPlane(r.source);
    auto info=input.Get<TTree>("scan_info"),wave=input.Get<TTree>("waveforms");require(info&&wave,"Missing input trees");
    auto points=readPoints(*info);std::vector<ScanPosition> coords;
    for(auto p:points)coords.push_back({p.x,p.y,p.z});
    r.grid=xy::grid(coords);
    for(auto i:r.grid.order)o.events.push_back(points[i].id);
    auto selected=choose(points,o);r.segments=selected.front().segments;
    for(auto& s:selected)require(s.segments==r.segments,"All positions must use identical segment IDs; select a common explicit range");
    indexEntries(*wave,selected);
    for(size_t j=0;j<selected.size();++j){auto& s=selected[j];auto means=readAndAverage(*wave,s,o.alignment);
        PositionResult p;p.point=s.point;auto [ix,iy]=r.grid.bins[r.grid.order[j]];p.ix=ix;p.iy=iy;
        for(int c=0;c<4;++c){try{p.channels[c]=measureAmplitude(means[c],o.baseline,o.signal);}catch(const std::exception& e){throw std::runtime_error("event "+std::to_string(p.point.id)+" C"+std::to_string(c+1)+": "+e.what());}
            p.clipped[c]=means[c].n_clipped;p.any_clipped|=p.clipped[c]>0;p.any_edge|=p.channels[c].peak_at_window_edge;p.any_negative|=p.channels[c].negative_amplitude;}
        p.ranked=xy::rank(p.channels);r.zmin=std::min(r.zmin,p.point.z);r.zmax=std::max(r.zmax,p.point.z);r.points.push_back(p);
        if((j+1)%20==0||j+1==selected.size())std::cout<<j+1<<'/'<<selected.size()<<" positions; N="<<r.segments.size()<<std::endl;
    }return r;
}
const std::array<std::string,11> names={"leading_amplitude_xy","subleading_amplitude_xy","total_amplitude_xy","leading_subleading_amplitude_xy","leading_channel_xy","subleading_channel_xy","leading_tie_xy","subleading_tie_xy","clipped_xy","peak_at_window_edge_xy","negative_amplitude_xy"};
const std::array<std::string,6> titles={"Leading amplitude [mV]","Subleading amplitude [mV]","Total amplitude [mV]","Leading + subleading amplitude [mV]","Leading channel","Subleading channel"};
using Maps=std::array<std::unique_ptr<TH2D>,11>;
Maps makeMaps(const Run& r){
    Maps maps;
    for(size_t i=0;i<maps.size();++i){maps[i]=std::make_unique<TH2D>(names[i].c_str(),";X position [#mum];Y position [#mum]",int(r.grid.x.size()),r.grid.xe.data(),int(r.grid.y.size()),r.grid.ye.data());maps[i]->SetDirectory(nullptr);if(i<6)maps[i]->GetZaxis()->SetTitle(titles[i].c_str());}
    for(auto& p:r.points){auto a=p.ranked;std::array<double,11> values={a.leading,a.subleading,a.total,a.top2,double(a.order[0]+1),double(a.order[1]+1),double(a.leading_tie),double(a.subleading_tie),double(p.any_clipped),double(p.any_edge),double(p.any_negative)};
        for(size_t i=0;i<maps.size();++i)maps[i]->SetBinContent(int(p.ix)+1,int(p.iy)+1,values[i]);}
    for(int first:{0,2}){double low=0,high=0;for(int k=first;k<first+2;++k)for(auto& p:r.points){double v=maps[k]->GetBinContent(p.ix+1,p.iy+1);low=std::min(low,v);high=std::max(high,v);}if(low==high)high=low+1e-3;for(int k=first;k<first+2;++k){maps[k]->SetMinimum(low);maps[k]->SetMaximum(high);maps[k]->SetContour(100);}}
    for(int k:{4,5}){double levels[]={.5,1.5,2.5,3.5};maps[k]->SetMinimum(.5);maps[k]->SetMaximum(4.5);maps[k]->SetContour(4,levels);}
    return maps;
}
void text(double x,double y,const std::string& s,double size=.030){TLatex t;t.SetNDC();t.SetTextFont(42);t.SetTextSize(size);t.DrawLatex(x,y,s.c_str());}
std::string format(double v){std::ostringstream s;s<<std::setprecision(5)<<v;return s.str();}
void drawMap(TH2D& h,int kind,const Run& r,double width,double height){
    gPad->SetFillColor(kWhite);gPad->SetFrameFillColor(kWhite);gPad->SetBorderMode(0);gPad->SetTicks(1,1);
    double left=.13,right=.19,bottom=.13,top=.09;
    // Preserve equal physical scales in X/Y, reserving space above the map for metadata.
    double desired=(r.grid.xe.back()-r.grid.xe.front())/(r.grid.ye.back()-r.grid.ye.front());
    double available=(1-left-right)*width/((1-bottom-top)*height);
    if(available>desired){double extra=(1-left-right)-(1-bottom-top)*height*desired/width;left+=extra/2;right+=extra/2;}
    else {double extra=(1-bottom-top)-(1-left-right)*width/(height*desired);bottom+=extra/2;top+=extra/2;}
    gPad->SetLeftMargin(left);gPad->SetRightMargin(right);gPad->SetBottomMargin(bottom);gPad->SetTopMargin(top);
    int palette[]={TColor::GetColor("#0072B2"),TColor::GetColor("#D55E00"),TColor::GetColor("#009E73"),TColor::GetColor("#CC79A7")};
    if(kind>=4)gStyle->SetPalette(4,palette);else gStyle->SetPalette(kViridis);
    for(auto axis:{h.GetXaxis(),h.GetYaxis(),h.GetZaxis()}){axis->SetTitleFont(42);axis->SetLabelFont(42);axis->SetTitleSize(.045);axis->SetLabelSize(.04);axis->SetNdivisions(510);}
    h.GetZaxis()->SetTitle(kind<4?"Amplitude [mV]":"Channel");
    h.GetXaxis()->SetTitleOffset(1.0);h.GetYaxis()->SetTitleOffset(1.1);h.GetZaxis()->SetTitleOffset(1.25);
    h.Draw("COLZ");gPad->Update();
    auto bar=dynamic_cast<TPaletteAxis*>(h.GetListOfFunctions()->FindObject("palette"));
    if(bar){bar->SetX1NDC(1-right+.018);bar->SetX2NDC(1-right+.048);bar->SetY1NDC(bottom);bar->SetY2NDC(1-top);
        if(kind>=4){bar->SetLabelSize(0);bar->SetNdivisions(0);for(int c=0;c<4;++c)text(1-right+.06,bottom+(c+.5)*(1-bottom-top)/4-.008,"C"+std::to_string(c+1),.032);}}
    text(left,.955,titles[kind],.040);
    gPad->Modified();gPad->Update();
}
void checkPng(const fs::path& p){std::ifstream f(p,std::ios::binary);std::array<unsigned char,8> sig{};f.read(reinterpret_cast<char*>(sig.data()),8);require(sig==std::array<unsigned char,8>{137,80,78,71,13,10,26,10},"PNG save failed: "+p.string());}
// Shared metadata belongs to the canvas header, outside the map pads.
void drawHeader(const Run& r,const Options& o){
    text(.055,.967,"Run: "+o.input.stem().string()+"  |  XY positions: "+std::to_string(r.points.size())+"  |  acquisition: "+r.acquisition,.027);
    text(.055,.934,"Shots / position: "+std::to_string(r.segments.size())+"; segments: "+selectionText(r.segments),.025);
    text(.055,.901,"Baseline: "+format(o.baseline.begin_ns)+".."+format(o.baseline.end_ns)+" ns; signal: "+format(o.signal.begin_ns)+".."+format(o.signal.end_ns)+" ns",.025);
    text(.055,.868,"Z = "+format(r.zmin)+".."+format(r.zmax)+" #mum",.025);
}
void draw(Maps& maps,const Run& r,const Options& o){
    constexpr double contentTop=.84;
    for(int i=0;i<6;++i){
        TCanvas canvas("xy_single","",1200,1000);canvas.SetCanvasSize(1200,1000);canvas.SetFillColor(kWhite);canvas.SetBorderMode(0);
        drawHeader(r,o);
        TPad content("xy_content","",0,0,1,contentTop);content.SetBorderMode(0);content.Draw();content.cd();
        drawMap(*maps[i],i,r,1200,1000*contentTop);
        canvas.cd();auto path=o.output/(names[i]+".png");canvas.SaveAs(path.c_str());checkPng(path);
    }
    TCanvas canvas("xy_overview","",1600,1200);canvas.SetCanvasSize(1600,1200);canvas.SetFillColor(kWhite);canvas.SetBorderMode(0);
    drawHeader(r,o);
    TPad content("xy_overview_content","",0,0,1,contentTop);content.SetBorderMode(0);content.Draw();content.Divide(2,2,.008,.008);
    for(int i=0;i<4;++i){content.cd(i+1);drawMap(*maps[i],i,r,800*.984,600*contentTop*.984);}
    canvas.cd();auto path=o.output/"amplitude_maps_xy.png";canvas.SaveAs(path.c_str());checkPng(path);
}
void saveCsv(const Run& r,const Options& o){
    std::ofstream ch(o.output/"channel_values.csv"),pos(o.output/"position_values.csv");ch<<std::setprecision(17);pos<<std::setprecision(17);
    ch<<"event_number,x_um,y_um,z_um,ix,iy,channel,baseline_mV,peak_voltage_mV,amplitude_mV,peak_time_ns,rank,n_used,n_clipped,segments,n_baseline_samples,n_signal_samples,peak_at_window_edge,negative_amplitude\n";
    pos<<"event_number,x_um,y_um,z_um,grid_x_um,grid_y_um,ix,iy,leading_channel,subleading_channel,leading_amplitude_mV,subleading_amplitude_mV,total_amplitude_mV,leading_subleading_amplitude_mV,leading_peak_voltage_mV,subleading_peak_voltage_mV,total_peak_voltage_mV,leading_subleading_peak_voltage_mV,leading_tie,subleading_tie,any_clipped,any_peak_at_window_edge,any_negative_amplitude\n";
    for(auto& p:r.points){auto& a=p.ranked;
        for(int c=0;c<4;++c){auto& m=p.channels[c];int rank=1+int(std::find(a.order.begin(),a.order.end(),c)-a.order.begin());ch<<p.point.id<<','<<p.point.x<<','<<p.point.y<<','<<p.point.z<<','<<p.ix+1<<','<<p.iy+1<<','<<c+1<<','<<m.baseline_mV<<','<<m.peak_voltage_mV<<','<<m.amplitude_mV<<','<<m.peak_time_ns<<','<<rank<<','<<r.segments.size()<<','<<p.clipped[c]<<','<<csvQuote(selectionText(r.segments))<<','<<m.n_baseline_samples<<','<<m.n_signal_samples<<','<<m.peak_at_window_edge<<','<<m.negative_amplitude<<'\n';}
        pos<<p.point.id<<','<<p.point.x<<','<<p.point.y<<','<<p.point.z<<','<<r.grid.x[p.ix]<<','<<r.grid.y[p.iy]<<','<<p.ix+1<<','<<p.iy+1<<','<<a.order[0]+1<<','<<a.order[1]+1<<','<<a.leading<<','<<a.subleading<<','<<a.total<<','<<a.top2<<','<<p.channels[a.order[0]].peak_voltage_mV<<','<<p.channels[a.order[1]].peak_voltage_mV<<','<<a.raw_total<<','<<a.raw_top2<<','<<a.leading_tie<<','<<a.subleading_tie<<','<<p.any_clipped<<','<<p.any_edge<<','<<p.any_negative<<'\n';
    }ch.close();pos.close();require(bool(ch)&&bool(pos),"CSV write failed");
}
std::string sourceHash(const fs::path& path){std::ifstream f(path,std::ios::binary);require(bool(f),"Cannot fingerprint source: "+path.string());uint64_t hash=14695981039346656037ULL;char c;while(f.get(c)){hash^=static_cast<unsigned char>(c);hash*=1099511628211ULL;}require(f.eof(),"Source fingerprint read failed");std::ostringstream s;s<<std::hex<<std::setw(16)<<std::setfill('0')<<hash;return s.str();}
void conditions(const Run& r,const Options& o,const Maps& maps,int argc,char** argv){
    size_t clips=0,edge=0,negative=0,lt=0,st=0;std::array<size_t,4> clipped{};
    for(auto& p:r.points){clips+=p.any_clipped;edge+=p.any_edge;negative+=p.any_negative;lt+=p.ranked.leading_tie;st+=p.ranked.subleading_tie;for(int c=0;c<4;++c)clipped[c]+=p.clipped[c];}
    std::ofstream j(o.output/"conditions.json");j<<std::setprecision(17);
    j<<"{\n\"input_root\":"<<jsonQuote(o.input.string())<<",\n\"input_size\":"<<fs::file_size(o.input)<<",\n\"input_mtime_ticks\":"<<fs::last_write_time(o.input).time_since_epoch().count()<<",\n\"source_trace_directory\":"<<jsonQuote(r.source)<<",\n\"acquisition_order\":"<<jsonQuote(r.acquisition)<<",\n\"display_axes\":[\"X\",\"Y\"],\n\"coordinate_tolerance_um\":"<<xy::tolerance<<",\n\"n_positions\":"<<r.points.size()<<",\n\"nx\":"<<r.grid.x.size()<<",\n\"ny\":"<<r.grid.y.size()<<",\n\"z_range_um\":["<<r.zmin<<','<<r.zmax<<"],\n\"z_varies\":"<<(r.zmax-r.zmin>xy::tolerance?"true":"false")<<",\n\"alignment\":"<<jsonQuote(modeName(o.alignment))<<",\n\"segments\":"<<jsonQuote(selectionText(r.segments))<<",\n\"n_used_per_position\":"<<r.segments.size()<<",\n\"baseline_window_ns\":["<<o.baseline.begin_ns<<','<<o.baseline.end_ns<<"],\n\"signal_window_ns\":["<<o.signal.begin_ns<<','<<o.signal.end_ns<<"],\n\"rank_definition\":\"ascending raw minimum voltage; exact ties: lower channel number first\",\n\"amplitude_definition\":\"baseline(mean waveform)-minimum(mean waveform), mV\",\n\"total_definition\":\"sum of independent channel amplitudes\",\n\"clipped_policy\":\"included in averages\",\n\"positions_with_clipped\":"<<clips<<",\n\"positions_with_window_edge\":"<<edge<<",\n\"positions_with_negative_amplitude\":"<<negative<<",\n\"leading_tie_positions\":"<<lt<<",\n\"subleading_tie_positions\":"<<st<<",\n\"clipped_channel_shots\":[";
    for(int c=0;c<4;++c){if(c)j<<',';j<<clipped[c];}j<<"],\n\"x_edges_um\":[";for(size_t i=0;i<r.grid.xe.size();++i){if(i)j<<',';j<<r.grid.xe[i];}j<<"],\n\"y_edges_um\":[";for(size_t i=0;i<r.grid.ye.size();++i){if(i)j<<',';j<<r.grid.ye[i];}
    j<<"],\n\"amplitude_palette\":\"ROOT kViridis\",\n\"channel_palette\":[\"#0072B2\",\"#D55E00\",\"#009E73\",\"#CC79A7\"],\n\"color_ranges_mV\":[["<<maps[0]->GetMinimum()<<','<<maps[0]->GetMaximum()<<"],["<<maps[2]->GetMinimum()<<','<<maps[2]->GetMaximum()<<"]],\n\"root_version\":"<<jsonQuote(gROOT->GetVersion())<<",\n\"source_hash_algorithm\":\"FNV-1a-64\",\n\"source_hashes\":{";
    const std::vector<std::string> sources={"waveform_analysis/scan_xy_maps.cpp","waveform_analysis/scan_xy_math.h","waveform_analysis/waveform_io.h","waveform_analysis/average_math.h","waveform_analysis/scan_amplitude_math.h","waveform_analysis/Makefile"};
    for(size_t i=0;i<sources.size();++i){if(i)j<<',';j<<jsonQuote(sources[i])<<':'<<jsonQuote(sourceHash(sources[i]));}j<<"},\n\"argv\":[";for(int i=0;i<argc;++i){if(i)j<<',';j<<jsonQuote(argv[i]);}j<<"],\n\"output_directory\":"<<jsonQuote(o.output.string())<<"\n}\n";j.close();require(bool(j),"Conditions write failed");
    std::cout<<"Positions with clipped="<<clips<<", signal-edge="<<edge<<", negative amplitude="<<negative<<", leading ties="<<lt<<", subleading ties="<<st<<std::endl;
}
int main(int argc,char** argv){try{
    for(int i=1;i<argc;++i)if(std::string(argv[i])=="--help"){help(argv[0]);return 0;}
    auto o=arguments(argc,argv);gROOT->SetBatch(true);gStyle->SetOptStat(0);gStyle->SetOptTitle(0);TH1::AddDirectory(false);
    TFile input(o.input.c_str(),"READ");require(!input.IsZombie()&&!input.TestBit(TFile::kRecovered),"Invalid/recovered input ROOT");
    auto run=analyze(input,o);auto maps=makeMaps(run);
    require(!fs::exists(o.output),"Output appeared during analysis; refusing overwrite");fs::create_directories(o.output);
    saveCsv(run,o);draw(maps,run,o);
    {TFile output((o.output/"maps.root").c_str(),"CREATE");require(!output.IsZombie(),"Cannot create maps.root");for(auto& h:maps)require(h->Write()>0,"Histogram write failed");TNamed source("source_trace_directory",run.source.c_str());require(source.Write()>0,"Metadata write failed");output.Close();require(!output.TestBit(TFile::kWriteError),"ROOT write error");}
    conditions(run,o,maps,argc,argv);std::ofstream done(o.output/"COMPLETE");done<<"XY map analysis completed\n";done.close();require(bool(done),"Completion marker write failed");std::cout<<"Output: "<<o.output<<std::endl;return 0;
}catch(const std::exception& e){std::cerr<<"ERROR: "<<e.what()<<std::endl;return 1;}}
