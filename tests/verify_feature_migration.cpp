// Independent raw-to-feature numerical comparison; writes one small JSON, no event tables.
#include "rootfile_reader.h"
#include "waveform_analyzer.h"
#include "propagation_analyzer.h"
#include "analysis_support.h"
#include "../checks/position_resolution/pulse_charge.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <TFile.h>
#include <TParameter.h>
#include <TTree.h>
#include <TLeaf.h>

int main(int argc, char** argv){
    using namespace tctscan;
    try{
        Require(argc == 4, "Expected RAW.root FEATURE.root REPORT.json");
        Require(!std::filesystem::exists(argv[3]), "Verification report already exists");
        RootfileReader raw(argv[1]);
        TFile file(argv[2], "READ");
        auto* tree = file.Get<TTree>("features");
        auto* schema = file.Get<TParameter<int>>("feature_schema_version");
        Require(tree && schema && schema->GetVal() == 2, "Not schema 2");
        Long64_t sample_id, source_entry;
        Int_t event_id, cfd_status[4], charge_status[4];
        Double_t height[4], noise[4], baseline[4], peak[4], peak_time[4], toa[4], charge[4], left[4], right[4], tot8[4];
        auto bind = [&](const char* name, auto* value, int length=4){
            auto* leaf = tree->GetLeaf(name);
            Require(leaf && !leaf->GetLeafCount() && leaf->GetLenStatic() == length, "Unexpected branch shape");
            Require(tree->SetBranchAddress(name, value) == 0, "Unexpected branch type");
        };
        bind("sample_id", &sample_id, 1); bind("event_id", &event_id, 1); bind("source_entry", &source_entry, 1);
        bind("peak_height_mv", height); bind("noise_mv", noise); bind("baseline_mv", baseline);
        bind("peak_voltage_mv", peak); bind("peak_time_ns", peak_time); bind("cfd50_time_ns", toa);
        bind("charge_8mv_mv_ns", charge); bind("charge_left_ns", left); bind("charge_right_ns", right);
        bind("tot_8mv_ns", tot8); bind("cfd50_status", cfd_status); bind("charge_status", charge_status);
        FeatureCondition windows;
        PropagationCondition selection;
        selection.min_amplitude_mv = 8; selection.min_snr = 5;
        long long channels=0, cfd_comparisons=0, charge_comparisons=0, below_old15=0;
        double max_feature=0, max_charge=0, max_cfd=0;
        auto near = [](double actual, double expected, double& maximum){
            Require(std::isfinite(actual) && std::isfinite(expected), "Undefined comparison value");
            const double diff = std::abs(actual-expected);
            maximum = std::max(maximum, diff);
            Require(diff <= 1e-9 * std::max(1., std::abs(expected)), "Feature numerical mismatch");
        };
        for(Long64_t entry=0; entry<tree->GetEntries(); ++entry){
            Require(tree->GetEntry(entry) > 0, "Cannot read feature");
            const auto event = raw.ReadEventEntry(source_entry);
            Require(sample_id == event.sample_id && event_id == event.event_id, "Event identity mismatch");
            for(int ch=0; ch<4; ++ch){
                ++channels;
                const auto& w = event.waveforms[ch];
                const auto f = ExtractWaveformFeature(w, windows);
                near(height[ch], f.amplitude_mv, max_feature); near(noise[ch], f.noise_rms_mv, max_feature);
                near(baseline[ch], f.baseline_mv, max_feature); near(peak[ch], f.peak_voltage_mv, max_feature);
                near(peak_time[ch], f.peak_time_ns, max_feature);
                const auto old = AnalyzeCfd(w, windows, selection);
                const bool valid = cfd_status[ch] == 0 && !w.clipped && !f.peak_at_window_edge &&
                    height[ch] >= 8 && std::isfinite(noise[ch]) && noise[ch] >= 0 && height[ch] >= 5*noise[ch];
                Require(old.valid == valid, "Raw/feature selection mismatch at 8 mV");
                if(valid){near(toa[ch], old.delay_ns, max_cfd); ++cfd_comparisons; below_old15 += height[ch] < 15;}
                const auto q = position_check::Extract(w, windows, 8);
                if(q.charge_status == "ok" || q.charge_status == "below_threshold"){
                    Require(charge_status[ch] == (q.charge_status == "ok" ? 0 : 2), "Charge calculation state mismatch");
                    near(charge[ch], q.charge, max_charge); ++charge_comparisons;
                    if(q.charge_status == "ok"){
                        near(left[ch], q.left, max_feature); near(right[ch], q.right, max_feature);
                        near(tot8[ch], q.right-q.left, max_feature);
                    }
                }
            }
        }
        std::ofstream report(argv[3]);
        report << std::setprecision(17) << "{\"result\":\"passed\",\"events\":" << tree->GetEntries()
            << ",\"channels\":" << channels << ",\"cfd_comparisons\":" << cfd_comparisons
            << ",\"charge_comparisons\":" << charge_comparisons << ",\"accepted_between_8_and_15_mv\":" << below_old15
            << ",\"max_feature_difference\":" << max_feature << ",\"max_charge_difference_mv_ns\":" << max_charge
            << ",\"max_cfd_difference_ns\":" << max_cfd << "}\n";
        report.close(); Require(bool(report), "Failed writing verification");
        tree->ResetBranchAddresses();
        std::cout << "PASS raw/feature migration: " << channels << " waveforms\n";
        return 0;
    }catch(const std::exception& error){std::cerr << error.what() << '\n'; return 1;}
}
