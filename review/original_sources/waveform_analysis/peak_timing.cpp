// Match average_waveforms canvas, axes, palette, and metadata conventions.
#include "waveform_io.h"
#include <TFile.h>
#include <TGraph.h>
#include <TColor.h>
#include <TLine.h>
#include <TLatex.h>
#include <TCanvas.h>
#include <TPad.h>
#include <TAxis.h>
#include <TROOT.h>
#include <TStyle.h>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
namespace fs=std::filesystem;
using tctscan::require;
using namespace tctscan::io;
struct Options {
    fs::path input,output;
    std::vector<Long64_t> events;
    std::vector<int> segments;
    int start=0,count=0;
    bool explicit_segments=false,range_options=false;
};
std::string padded(Long64_t number,int width) {
    std::ostringstream s;s<<std::setw(width)<<std::setfill('0')<<number;return s.str();
}
#include "peak_timing_math.h"
#include <TH1D.h>
#include <TLegend.h>
using tctscan::timing::Result;
struct TimingOptions:Options {
    std::pair<double,double> bw{NAN,NAN},sw{NAN,NAN},hr{-500,500};
    std::set<int> channels{0,1,2,3},plots;
    bool plotall=true;
    int bins=100;
};
std::pair<double,double> window(const std::string& s) {
    auto pos=s.find(':');require(pos!=std::string::npos,"Window requires L:U");
    size_t a=0,b=0;double l=std::stod(s.substr(0,pos),&a),u=std::stod(s.substr(pos+1),&b);
    require(a==pos&&b==s.size()-pos-1&&std::isfinite(l)&&std::isfinite(u)&&l<u,"Invalid window");return {l,u};
}
TimingOptions timingArgs(int argc,char** argv) {
    TimingOptions o;require(argc>=2,"Input ROOT required");o.input=argv[1];std::set<std::string> used;
    for(int i=2;i<argc;++i){std::string f=argv[i];require(used.insert(f).second&&i+1<argc,"Repeated option or missing value: "+f);std::string v=argv[++i];
        if(f=="--events")o.events=parseNumbers(v,LLONG_MAX);
        else if(f=="--segments"){o.explicit_segments=true;if(v!="all"){auto n=parseNumbers(v,INT_MAX);o.segments.assign(n.begin(),n.end());std::sort(o.segments.begin(),o.segments.end());}}
        else if(f=="--segment-start"||f=="--nsegments"){o.range_options=true;auto n=v=="all"&&f=="--nsegments"?0:nonnegative(v);require(n<=INT_MAX&&(f!="--nsegments"||v=="all"||n>0),"Invalid segment count");if(f=="--segment-start")o.start=n;else o.count=n;}
        else if(f=="--channels"){o.channels.clear();for(auto c:parseNumbers(v,4)){require(c>=1,"Channel must be 1..4");o.channels.insert(c-1);}}
        else if(f=="--plot-segments"){o.plotall=v=="all";if(v!="all"&&v!="none")for(auto n:parseNumbers(v,INT_MAX))o.plots.insert(n);}
        else if(f=="--baseline-window-ns")o.bw=window(v);
        else if(f=="--signal-window-ns")o.sw=window(v);
        else if(f=="--hist-range-ps")o.hr=window(v);
        else if(f=="--hist-bins"){auto n=nonnegative(v);require(n>0&&n<=100000,"Invalid bins");o.bins=n;}
        else if(f=="--output-dir")o.output=v;
        else require(false,"Unknown option: "+f);
    }
    require(!o.events.empty()&&std::isfinite(o.bw.first)&&std::isfinite(o.sw.first)&&o.bw.second<o.sw.first,"Specify events and nonoverlapping baseline/signal windows");
    require(o.hr.first<0&&o.hr.second>0,"Histogram must include zero");
    require(!(o.explicit_segments&&o.range_options),"Conflicting segment selectors");
    o.input=fs::absolute(o.input);require(fs::is_regular_file(o.input),"Missing input");
    if(o.output.empty())o.output=fs::path("results/peak_timing")/o.input.stem();
    o.output=fs::weakly_canonical(o.output);
    auto root=fs::canonical(fs::path(__FILE__).is_absolute()?fs::path(__FILE__).parent_path().parent_path():fs::current_path());
    // Execution is restricted to the authorized project, including outputs.
    require(fs::exists(root/"waveform_analysis"),"Run from analysis_tctscan project root");
    auto rel=o.output.lexically_relative(root);require(!rel.empty()&&*rel.begin()!=".."&&rel!=".","Output must be inside analysis_tctscan");
    require(!fs::exists(o.output),"Output exists; select a new --output-dir");return o;
}
void padStyle(){gPad->SetFillColor(kWhite);gPad->SetFrameFillColor(kWhite);gPad->SetBorderMode(0);gPad->SetTicks(1,1);gPad->SetLeftMargin(.13);gPad->SetRightMargin(.03);gPad->SetBottomMargin(.12);gPad->SetTopMargin(.03);}
const std::array<int,4> palette={TColor::GetColor("#0072B2"),TColor::GetColor("#D55E00"),TColor::GetColor("#009E73"),TColor::GetColor("#CC79A7")};
void axes(TAxis* x,TAxis* y){for(auto a:{x,y}){a->SetTitleFont(42);a->SetLabelFont(42);a->SetTitleSize(.045);a->SetLabelSize(.04);a->SetNdivisions(510);}x->SetTitleOffset(1);y->SetTitleOffset(1.1);}
void label(double y,const std::string& s,int color=kBlack){TLatex t;t.SetNDC();t.SetTextFont(42);t.SetTextSize(.030);t.SetTextColor(color);t.DrawLatex(.17,y,s.c_str());}
std::string num(double x){if(!std::isfinite(x))return "N/A";std::ostringstream s;s<<std::setprecision(5)<<x;return s.str();}
void waveformPlot(const TimingOptions& o,const Selection& s,int seg,const std::array<std::vector<float>,4>& v,const double* t0,const double* dt,const std::array<Result,4>& r,const fs::path& dir,bool zoom){
    std::vector<std::unique_ptr<TGraph>> graphs;std::vector<std::unique_ptr<TLine>> lines;
    TCanvas canvas("timing_wave","",1600,1200);canvas.SetCanvasSize(1600,1200);canvas.SetFillColor(kWhite);canvas.SetBorderMode(0);canvas.Divide(2,2,.008,.008);
    double low=0,high=0;for(int c:o.channels)for(auto a:v[c]){low=std::min(low,double(a)*1000);high=std::max(high,double(a)*1000);}
    for(int c:o.channels)if(r[c].fit_ok)for(int j=0;j<=200;++j){double y=tctscan::timing::model(r[c].lo+j*.005,r[c].p.data())*1000;low=std::min(low,y);high=std::max(high,y);}
    double span=std::max(high-low,.001),yl=low-.1*span,yh=high+.8*span;
    for(int c=0;c<4;++c){canvas.cd(c+1);padStyle();if(!o.channels.count(c)){label(.9,"C"+std::to_string(c+1)+" not selected");continue;}
        auto& z=r[c];double xmin=t0[c]*1e9,xmax=(t0[c]+(v[c].size()-1)*dt[c])*1e9;
        if(zoom&&z.imin>=0){xmin=std::max(xmin,z.tmin-.5-2*dt[c]*1e9);xmax=std::min(xmax,z.tmin+.5+2*dt[c]*1e9);}
        auto g=std::make_unique<TGraph>();for(size_t i=0;i<v[c].size();++i)g->SetPoint(i,(t0[c]+i*dt[c])*1e9,v[c][i]*1000);
        g->SetTitle(";Time relative to trigger [ns];Voltage [mV]");g->SetLineColor(palette[c]);g->SetMarkerColor(palette[c]);g->SetMarkerStyle(20);g->SetMarkerSize(.5);g->SetLineWidth(2);g->SetMinimum(yl);g->SetMaximum(yh);g->Draw("ALP");g->GetXaxis()->SetLimits(xmin,xmax);axes(g->GetXaxis(),g->GetYaxis());graphs.push_back(std::move(g));
        auto line=[&](double x1,double y1,double x2,double y2,int color,int style){auto l=std::make_unique<TLine>(x1,y1,x2,y2);l->SetLineColor(color);l->SetLineStyle(style);l->Draw();lines.push_back(std::move(l));};
        line(xmin,0,xmax,0,kGray+1,2);
        for(double x:{o.sw.first,o.sw.second})if(x>=xmin&&x<=xmax)line(x,yl,x,high,kGray+1,3);
        if(z.imin>=0){line(z.tmin,yl,z.tmin,high,kRed+1,2);for(double x:{z.lo,z.hi})if(x>=xmin&&x<=xmax)line(x,yl,x,high,kGray+2,3);
            auto m=std::make_unique<TGraph>();m->SetPoint(0,z.tmin,z.vmin*1000);m->SetMarkerColor(kRed+1);m->SetMarkerStyle(29);m->SetMarkerSize(1.5);m->Draw("P SAME");graphs.push_back(std::move(m));
            auto points=std::make_unique<TGraph>();for(size_t i=0;i<v[c].size();++i){double t=(t0[c]+i*dt[c])*1e9;if(t>=z.lo-1e-7&&t<=z.hi+1e-7)points->SetPoint(points->GetN(),t,v[c][i]*1000);}points->SetMarkerStyle(24);points->SetMarkerColor(kBlack);points->SetMarkerSize(.9);points->Draw("P SAME");graphs.push_back(std::move(points));}
        if(z.fit_ok){auto fit=std::make_unique<TGraph>();for(int i=0;i<=200;++i){double t=z.lo+i*.005;fit->SetPoint(i,t,tctscan::timing::model(t,z.p.data())*1000);}fit->SetLineColor(kBlack);fit->SetLineWidth(2);fit->Draw("L SAME");graphs.push_back(std::move(fit));line(z.p[2],yl,z.p[2],high,kBlack,7);}
        label(.925,"#bf{C"+std::to_string(c+1)+"}   Event: "+std::to_string(s.point.id)+"; Segment: "+std::to_string(seg),palette[c]);
        label(.88,"Run: "+o.input.stem().string());label(.835,"(x,y,z) = ("+num(s.point.x)+", "+num(s.point.y)+", "+num(s.point.z)+") #mum");
        label(.79,"t_{min} = "+num(z.tmin)+" ns; #mu = "+num(z.p[2])+" ns; #Delta t = "+num(z.delta)+" ps");
        label(.745,"Fit: t_{min} #pm 0.5 ns; dt = "+num(dt[c]*1e12)+" ps; N = "+std::to_string(z.nfit));
        label(.70,z.reason+"; clipped="+std::to_string(z.clipped)+"; ties="+std::to_string(z.ties)+"; primary="+std::to_string(z.primary));
        label(.655,"Red: sample minimum; black: Gaussian center/fit");
    }
    auto path=dir/("segment_"+padded(seg,5)+(zoom?"_zoom.png":".png"));canvas.SaveAs(path.c_str());require(fs::is_regular_file(path),"PNG write failed");
}
struct Group{int total=0,ok=0,clip=0,tied=0,edge=0,excluded=0;std::map<std::string,int> reasons;std::vector<Result> rows;};
double quantile(const std::vector<double>& x,double p){if(x.empty())return NAN;double a=p*(x.size()-1);size_t i=size_t(a);return x[i]+(a-i)*(x[std::min(i+1,x.size()-1)]-x[i]);}
void number(std::ostream& out,double x){if(std::isfinite(x))out<<x;}
void distributions(const TimingOptions& o,Long64_t event,const std::array<Group,4>& groups,const fs::path& dir,std::ostream& summary){
    for(bool samples:{false,true}){
        std::vector<std::unique_ptr<TH1D>> hist;
        TCanvas canvas("timing_dist","",1600,1200);canvas.SetCanvasSize(1600,1200);canvas.Divide(2,2,.008,.008);
        for(int c=0;c<4;++c){canvas.cd(c+1);padStyle();if(!o.channels.count(c)){label(.9,"Not selected");continue;}auto& group=groups[c];
            std::vector<double> values;for(auto& r:group.rows)if(r.primary)values.push_back(samples?r.dsample:r.delta);std::sort(values.begin(),values.end());
            double lo=samples?-5:o.hr.first,hi=samples?5:o.hr.second;
            auto primary=std::make_unique<TH1D>(("h"+std::to_string(c)).c_str(),samples?";t_{min} - #mu [samples];Waveforms":";t_{min} - #mu [ps];Waveforms",samples?100:o.bins,lo,hi);primary->SetDirectory(nullptr);primary->SetLineColor(palette[c]);primary->SetLineWidth(2);
            auto all=std::unique_ptr<TH1D>(static_cast<TH1D*>(primary->Clone(("all"+std::to_string(c)).c_str())));all->SetDirectory(nullptr);all->SetLineColor(kGray+2);all->SetLineStyle(2);
            auto clipped=std::unique_ptr<TH1D>(static_cast<TH1D*>(primary->Clone(("clip"+std::to_string(c)).c_str())));clipped->SetDirectory(nullptr);clipped->SetLineColor(kRed+1);clipped->SetLineStyle(3);
            for(auto& r:group.rows)if(r.fit_ok){double d=samples?r.dsample:r.delta;all->Fill(d);if(r.clipped)clipped->Fill(d);if(r.primary)primary->Fill(d);}
            primary->SetMaximum(std::max(1.,all->GetMaximum()*1.9));primary->Draw("HIST");axes(primary->GetXaxis(),primary->GetYaxis());all->Draw("HIST SAME");clipped->Draw("HIST SAME");primary->Draw("HIST SAME");
            double mean=NAN,sd=NAN,ma=NAN;int beyond=0;if(!values.empty()){mean=0;ma=0;for(double d:values){mean+=d;ma+=std::abs(d);}mean/=values.size();ma/=values.size();if(values.size()>1){double ss=0;for(double d:values)ss+=(d-mean)*(d-mean);sd=std::sqrt(ss/(values.size()-1));}}
            for(auto& r:group.rows)if(r.primary&&std::abs(r.dsample)>.5)++beyond;
            label(.925,"#bf{C"+std::to_string(c+1)+"}   Event: "+std::to_string(event),palette[c]);label(.88,"Run: "+o.input.stem().string());label(.835,"Primary N = "+std::to_string(values.size())+" / "+std::to_string(group.total)+"; fit OK = "+std::to_string(group.ok));
            label(.79,"Mean = "+num(mean)+"; SD = "+num(sd)+"; median = "+num(quantile(values,.5)));label(.745,"Color: primary; gray dashed: all fit OK; red: clipped");label(.70,"Under/overflow = "+num(primary->GetBinContent(0))+" / "+num(primary->GetBinContent(primary->GetNbinsX()+1)));if(values.empty())label(.655,"No eligible waveforms");
            if(!samples){summary<<event<<','<<c+1<<','<<group.total<<','<<group.ok<<','<<values.size()<<','<<group.excluded<<','<<group.clip<<','<<group.tied<<','<<group.edge<<','<<primary->GetBinContent(0)<<','<<primary->GetBinContent(primary->GetNbinsX()+1);for(double d:{mean,sd,quantile(values,.5),quantile(values,.16),quantile(values,.84),ma}){summary<<',';number(summary,d);}summary<<','<<beyond<<',';number(summary,values.empty()?NAN:double(beyond)/values.size());summary<<'\n';}
            hist.push_back(std::move(primary));hist.push_back(std::move(all));hist.push_back(std::move(clipped));
        }canvas.SaveAs((dir/(samples?"delta_t_samples.png":"delta_t.png")).c_str());
    }
    for(int kind=0;kind<3;++kind){std::vector<std::unique_ptr<TGraph>> graphs;TCanvas cv("diagnostic","",1600,1200);cv.SetCanvasSize(1600,1200);cv.Divide(2,2,.008,.008);
        for(int c=0;c<4;++c){cv.cd(c+1);padStyle();auto g=std::make_unique<TGraph>();for(auto& r:groups[c].rows)if(r.primary){double x=kind==0?r.amp*1000:kind==1?r.snr:r.rms*1000;if(std::isfinite(x))g->SetPoint(g->GetN(),x,r.dsample);}g->SetTitle(kind==0?";Amplitude [mV];t_{min} - #mu [samples]":kind==1?";SNR;t_{min} - #mu [samples]":";Residual RMS [mV];t_{min} - #mu [samples]");g->SetMarkerStyle(20);g->SetMarkerSize(.5);g->SetMarkerColor(palette[c]);if(g->GetN()){g->Draw("AP");axes(g->GetXaxis(),g->GetYaxis());}label(.925,"C"+std::to_string(c+1)+"; Event "+std::to_string(event)+"; primary N="+std::to_string(g->GetN()),palette[c]);graphs.push_back(std::move(g));}cv.SaveAs((dir/(std::string("delta_vs_")+(kind==0?"amplitude":kind==1?"snr":"residual")+".png")).c_str());
    }
}
int main(int argc,char** argv){try{
    for(int i=1;i<argc;++i)if(std::string(argv[i])=="--help"){std::cout<<"Usage: peak_timing INPUT.root --events IDS --baseline-window-ns L:U --signal-window-ns L:U [--segments IDS|all] [--segment-start S --nsegments N|all] [--channels 1,2,3,4] [--plot-segments IDS|all|none] [--hist-range-ps L:U] [--hist-bins N] [--output-dir PATH]\nFit interval is fixed to t_min +/- 0.5 ns. Run from analysis_tctscan.\n";return 0;}
    auto o=timingArgs(argc,argv);gROOT->SetBatch(true);gStyle->SetOptStat(0);gStyle->SetOptTitle(0);TH1::AddDirectory(false);
    TFile file(o.input.c_str(),"READ");require(!file.IsZombie()&&!file.TestBit(TFile::kRecovered),"Invalid ROOT");auto info=file.Get<TTree>("scan_info"),wave=file.Get<TTree>("waveforms");require(info&&wave,"Missing trees");auto selected=choose(readPoints(*info),o);indexEntries(*wave,selected);
    size_t plots=0;for(auto& s:selected){for(int n:o.plots)require(std::find(s.segments.begin(),s.segments.end(),n)!=s.segments.end(),"Plot segment outside analysis selection");for(int n:s.segments)if(o.plotall||o.plots.count(n))++plots;}
    std::cout<<"Waveform PNGs: "<<plots*2<<"; fit interval +/- 0.5 ns\n";
    fs::create_directories(o.output);
    std::ofstream cond(o.output/"conditions.json");cond<<std::setprecision(17)<<"{\n\"input\": "<<std::quoted(o.input.string())<<",\n\"input_size\": "<<fs::file_size(o.input)<<",\n\"input_mtime_ticks\": "<<fs::last_write_time(o.input).time_since_epoch().count()<<",\n\"root_version\": "<<std::quoted(gROOT->GetVersion())<<",\n\"fit_half_window_ns\": 0.5,\n\"baseline_window_ns\": ["<<o.bw.first<<','<<o.bw.second<<"],\n\"signal_window_ns\": ["<<o.sw.first<<','<<o.sw.second<<"],\n\"hist_range_ps\": ["<<o.hr.first<<','<<o.hr.second<<"],\n\"hist_bins\": "<<o.bins<<",\n\"model\": \"b-A*exp(-0.5*((t-mu)/sigma)^2)\",\n\"optimizer\": \"Minuit2 Migrad; equal-weight SSE in mV; relative ns\",\n\"initial\": \"b=baseline, A=baseline-min, mu=t_min, sigma=0.25ns\",\n\"limits\": \"A>0; mu=t_min+-0.5ns; sigma=dt/2..1ns\",\n\"boundary_tolerance_ns\": 1e-5,\n\"minimizer_tolerance\": 1e-6,\n\"max_function_calls\": 10000,\n\"fit_ok\": \"status=0,cov=3,finite,positive A/sigma,no boundary\",\n\"primary\": \"fit_ok and not clipped/tied/signal_edge\",\n\"error_scaling\": \"sqrt(SSE_mV2/ndf)\",\n\"argv\": [";for(int i=0;i<argc;++i){if(i)cond<<',';cond<<std::quoted(argv[i]);}cond<<"],\n\"resolved_selection\": [";for(size_t i=0;i<selected.size();++i){if(i)cond<<',';cond<<"{\"event\":"<<selected[i].point.id<<",\"segments\":"<<std::quoted(selectionText(selected[i].segments))<<'}';}cond<<"]\n}\n";cond.close();require(bool(cond),"Conditions write failed");
    std::ofstream csv(o.output/"peak_timing.csv"),summary(o.output/"summary.csv"),fail(o.output/"failure_counts.csv");csv<<std::setprecision(17);summary<<std::setprecision(17);
    csv<<"run,event_number,segment_number,channel,x_um,y_um,z_um,nsamples,dt_s,t0_s,n_baseline,baseline_V,noise_rms_V,amplitude_V,snr,i_min,v_min_V,t_min_s,minimum_ties,minimum_at_signal_edge,clipped,n_fit,fit_low_s,fit_high_s,b_V,A_V,mu_s,sigma_s,b_error_V,A_error_V,mu_error_s,sigma_error_s,sse_V2,ndf,residual_rms_V,minuit_status,cov_quality,boundary,fit_ok,primary_eligible,delta_t_ps,delta_t_samples,reason\n";
    summary<<"event_number,channel,n_requested,n_fit_ok,n_primary,n_excluded,n_clipped,n_tied,n_signal_edge,underflow,overflow,mean_ps,stddev_ps,median_ps,p16_ps,p84_ps,mean_abs_ps,n_abs_gt_half_sample,fraction_abs_gt_half_sample\n";fail<<"event_number,channel,reason,count\n";
    Long64_t event;Int_t segment,ns[4];Double_t dt[4],t0[4],x,y,z;Bool_t clip[4];std::array<std::vector<float>,4> v;std::array<std::vector<float>*,4> ptr;
    ResetBranches reset{*wave};wave->SetBranchStatus("*",0);bindBranch(*wave,"event_number",&event);bindBranch(*wave,"segment_number",&segment);bindBranch(*wave,"nsamples",ns);bindBranch(*wave,"dt_s",dt);bindBranch(*wave,"t0_s",t0);bindBranch(*wave,"clipped",clip);bindBranch(*wave,"x_um",&x);bindBranch(*wave,"y_um",&y);bindBranch(*wave,"z_um",&z);
    for(int c=0;c<4;++c){ptr[c]=&v[c];auto name="voltage_c"+std::to_string(c+1);bindBranch(*wave,name.c_str(),&ptr[c]);wave->GetBranch(name.c_str())->SetAutoDelete(false);}
    for(auto& s:selected){auto dir=o.output/("event_"+padded(s.point.id,5));fs::create_directory(dir);std::array<Group,4> groups;
        for(size_t j=0;j<s.entries.size();++j){require(wave->GetEntry(s.entries[j])>0,"Read failed");require(event==s.point.id&&segment==s.segments[j]&&x==s.point.x&&y==s.point.y&&z==s.point.z,"Identity/coordinates mismatch");std::array<Result,4> results;
            for(int c:o.channels){require(ptr[c]==&v[c]&&ns[c]>=2&&size_t(ns[c])==v[c].size(),"Vector length mismatch");auto r=tctscan::timing::analyze(v[c],t0[c],dt[c],clip[c],o.bw,o.sw);results[c]=r;auto& g=groups[c];++g.total;g.ok+=r.fit_ok;g.clip+=r.clipped;g.tied+=r.ties>1;g.edge+=r.edge;g.excluded+=!r.primary;++g.reasons[r.reason];g.rows.push_back(r);
                csv<<csvQuote(o.input.stem().string())<<','<<event<<','<<segment<<','<<c+1<<','<<x<<','<<y<<','<<z<<','<<ns[c]<<','<<dt[c]<<','<<t0[c]<<','<<r.nbase;
                for(double d:{r.base,r.noise,r.amp,r.snr}){csv<<',';number(csv,d);}csv<<',';if(r.imin>=0)csv<<r.imin;
                for(double d:{r.vmin,r.tmin*1e-9}){csv<<',';number(csv,d);}csv<<','<<r.ties<<','<<r.edge<<','<<r.clipped<<','<<r.nfit;
                for(double d:{r.lo*1e-9,r.hi*1e-9,r.p[0],r.p[1],r.p[2]*1e-9,r.p[3]*1e-9,r.err[0],r.err[1],r.err[2]*1e-9,r.err[3]*1e-9,r.sse}){csv<<',';number(csv,d);}csv<<','<<r.ndf<<',';number(csv,r.rms);csv<<','<<r.status<<','<<r.cov<<','<<r.boundary<<','<<r.fit_ok<<','<<r.primary<<',';number(csv,r.delta);csv<<',';number(csv,r.dsample);csv<<','<<r.reason<<'\n';
            }if(o.plotall||o.plots.count(segment))for(bool zoom:{false,true})waveformPlot(o,s,segment,v,t0,dt,results,dir,zoom);
        }
        distributions(o,s.point.id,groups,dir,summary);for(int c:o.channels){auto& g=groups[c];require(g.total==int(s.segments.size()),"Count mismatch");for(auto& [reason,n]:g.reasons)fail<<s.point.id<<','<<c+1<<','<<reason<<','<<n<<'\n';std::cout<<"event="<<s.point.id<<" C"<<c+1<<" total="<<g.total<<" fit_ok="<<g.ok<<" primary="<<g.total-g.excluded<<'\n';}
    }
    csv.close();summary.close();fail.close();require(bool(csv)&&bool(summary)&&bool(fail),"CSV write failure");std::ofstream done(o.output/"COMPLETE");done<<"Analysis completed\n";done.close();require(bool(done),"Completion write failure");return 0;
}catch(const std::exception& e){std::cerr<<"Error: "<<e.what()<<'\n';return 1;}}
