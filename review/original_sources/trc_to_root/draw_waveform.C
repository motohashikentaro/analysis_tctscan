// root -l 'draw_waveform.C("/path/scan_20261021_154341.root",0,0,1)'
#include <TFile.h>
#include <TTree.h>
#include <TGraph.h>
#include <TCanvas.h>
#include <TString.h>
#include <memory>
#include <vector>
#include <iostream>
void draw_waveform(const char* path, Long64_t event=0, Int_t segment=0, Int_t channel=1) {
    if(channel<1 || channel>4) {std::cerr<<"channel must be 1..4\n";return;}
    std::unique_ptr<TFile> f(TFile::Open(path));
    if(!f || f->IsZombie())return;
    auto* t=f->Get<TTree>("waveforms");if(!t)return;
    Long64_t ev;Int_t seg;Double_t dt[4],t0[4];std::vector<float>* v=nullptr;
    t->SetBranchStatus("*",0);
    for(auto name:{"event_number","segment_number","dt_s","t0_s"})t->SetBranchStatus(name,1);
    TString branch=TString::Format("voltage_c%d",channel);t->SetBranchStatus(branch,1);
    t->SetBranchAddress("event_number",&ev);t->SetBranchAddress("segment_number",&seg);
    t->SetBranchAddress("dt_s",dt);t->SetBranchAddress("t0_s",t0);t->SetBranchAddress(branch,&v);
    for(Long64_t i=0;i<t->GetEntries();++i) {
        t->GetEntry(i);if(ev!=event || seg!=segment)continue;
        auto* graph=new TGraph(static_cast<int>(v->size()));
        for(size_t j=0;j<v->size();++j)graph->SetPoint(j,(t0[channel-1]+j*dt[channel-1])*1e9,(*v)[j]*1e3);
        graph->SetTitle(TString::Format("event=%lld, segment=%d, C%d;Time relative to trigger [ns];Voltage [mV]",event,segment,channel));
        new TCanvas("waveform_canvas","Waveform",900,600);graph->Draw("AL");
        t->ResetBranchAddresses();delete v;return;
    }
    t->ResetBranchAddresses();delete v;std::cerr<<"Requested event/segment not found\n";
}
