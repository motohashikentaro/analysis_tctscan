#include "event_features.h"
#include "rootfile_reader.h"
#include "analysis_support.h"
#include "source_revision.h"
#include "feature_build_info.h"

#include <algorithm>
#include <ctime>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <vector>

#include <TFile.h>
#include <TNamed.h>
#include <TObjString.h>
#include <TParameter.h>
#include <TROOT.h>
#include <TSystem.h>
#include <TTree.h>

namespace tctscan{
namespace{
struct FeatureRow{
    Long64_t sample_id = 0, source_entry = 0;
    Int_t event_id = 0;
    Double_t x_um = 0, y_um = 0, z_um = 0;
    Double_t baseline_mv[4], noise_mv[4], snr[4];
    Double_t peak_height_mv[4], peak_voltage_mv[4], peak_time_ns[4];
    Int_t n_baseline_points[4], n_signal_points[4];
    Bool_t clipped[4], peak_at_window_edge[4];
    Double_t cfd50_time_ns[4], cfd50_voltage_mv[4], cfd50_right_ns[4];
    Int_t cfd50_n_crossings[4];
    Double_t charge_8mv_mv_ns[4], charge_above_threshold_mv_ns[4], charge_rectangle_mv_ns[4];
    Double_t charge_left_ns[4], charge_right_ns[4], tot_8mv_ns[4], tot_cfd50_ns[4];
    Double_t t0_ns[4], dt_ns[4], trigger_elapsed_s[4];
    Int_t n_points[4], feature_status[4], cfd50_status[4], charge_status[4], tot_8mv_status[4], tot_cfd50_status[4];
    Double_t fit_chi2_ndf[4], fit_residual_rms_mv[4];
    Int_t fit_n_points[4], fit_ndf[4], fit_status[4];

    void Bind(TTree& tree){
#define SCALAR(name, code) tree.Branch(#name, &name, #name "/" code)
#define ARRAY(name, code) tree.Branch(#name, name, #name "[4]/" code)
        SCALAR(sample_id, "L"); SCALAR(event_id, "I"); SCALAR(source_entry, "L");
        SCALAR(x_um, "D"); SCALAR(y_um, "D"); SCALAR(z_um, "D");
        ARRAY(baseline_mv, "D"); ARRAY(noise_mv, "D"); ARRAY(snr, "D");
        ARRAY(peak_height_mv, "D"); ARRAY(peak_voltage_mv, "D"); ARRAY(peak_time_ns, "D");
        ARRAY(n_baseline_points, "I"); ARRAY(n_signal_points, "I");
        ARRAY(clipped, "O"); ARRAY(peak_at_window_edge, "O");
        ARRAY(cfd50_time_ns, "D"); ARRAY(cfd50_voltage_mv, "D"); ARRAY(cfd50_right_ns, "D");
        ARRAY(cfd50_n_crossings, "I");
        ARRAY(charge_8mv_mv_ns, "D"); ARRAY(charge_above_threshold_mv_ns, "D"); ARRAY(charge_rectangle_mv_ns, "D");
        ARRAY(charge_left_ns, "D"); ARRAY(charge_right_ns, "D");
        ARRAY(tot_8mv_ns, "D"); ARRAY(tot_cfd50_ns, "D");
        ARRAY(t0_ns, "D"); ARRAY(dt_ns, "D"); ARRAY(n_points, "I"); ARRAY(trigger_elapsed_s, "D");
        ARRAY(feature_status, "I"); ARRAY(cfd50_status, "I"); ARRAY(charge_status, "I");
        ARRAY(tot_8mv_status, "I"); ARRAY(tot_cfd50_status, "I");
        ARRAY(fit_chi2_ndf, "D"); ARRAY(fit_residual_rms_mv, "D");
        ARRAY(fit_n_points, "I"); ARRAY(fit_ndf, "I"); ARRAY(fit_status, "I");
#undef SCALAR
#undef ARRAY
    }

    void SetChannel(int ch, const EventData& event, const ChannelFeatures& f){
#define COPY(name) name[ch] = f.name
        COPY(baseline_mv); COPY(noise_mv); COPY(snr);
        COPY(peak_height_mv); COPY(peak_voltage_mv); COPY(peak_time_ns);
        COPY(n_baseline_points); COPY(n_signal_points); COPY(peak_at_window_edge);
        COPY(cfd50_time_ns); COPY(cfd50_voltage_mv); COPY(cfd50_right_ns); COPY(cfd50_n_crossings);
        COPY(charge_8mv_mv_ns); COPY(charge_above_threshold_mv_ns); COPY(charge_rectangle_mv_ns);
        COPY(charge_left_ns); COPY(charge_right_ns); COPY(tot_8mv_ns); COPY(tot_cfd50_ns);
        COPY(fit_chi2_ndf); COPY(fit_residual_rms_mv); COPY(fit_n_points); COPY(fit_ndf);
#undef COPY
        feature_status[ch] = int(f.feature_status); cfd50_status[ch] = int(f.cfd50_status);
        charge_status[ch] = int(f.charge_status); tot_8mv_status[ch] = int(f.tot_8mv_status);
        tot_cfd50_status[ch] = int(f.tot_cfd50_status);
        fit_status[ch] = int(f.fit_status);
        const auto& w = event.waveforms[ch];
        clipped[ch] = w.clipped;
        t0_ns[ch] = w.time_s.front() * 1e9;
        dt_ns[ch] = w.dt_s * 1e9;
        n_points[ch] = int(w.voltage_v.size());
        trigger_elapsed_s[ch] = event.trigger_elapsed_s[ch];
    }
};

std::string ExtractionConfig(const FeatureExtractionCondition& recipe){
    const auto& condition = recipe.waveform;
    std::ostringstream json;
    json << std::setprecision(17)
         << "{\"schema_version\":" << kFeatureSchemaVersion << ",\"channel_order\":[1,2,3,4],"
         << "\"condition_name\":" << JsonQuote(recipe.name) << ','
         << "\"condition_version\":" << recipe.version << ','
         << "\"method\":" << JsonQuote(FeatureMethodName(recipe.method)) << ','
         << "\"baseline_window_ns\":[" << condition.baseline.begin_ns << ',' << condition.baseline.end_ns << "],"
         << "\"signal_window_ns\":[" << condition.signal.begin_ns << ',' << condition.signal.end_ns << "],"
         << "\"charge_threshold_mv\":" << kFeatureChargeThresholdMv << ','
         << R"json("cfd_fraction":0.5,
"defaults_source":"config/analysis_quality.json (build snapshot)",
"units":{"voltage":"mV","time":"ns","charge":"mV ns","position":"um","trigger_elapsed":"s"},
"voltage_definition":"baseline - original_waveform_voltage",
"baseline_method":"arithmetic mean; shared ExtractWaveformFeature inclusive window tolerance",
"noise_method":"baseline sample standard deviation, N-1",
"snr_method":"peak_height / noise; NaN for zero noise",
"peak_method":"first minimum of original waveform within signal window; no peak interpolation",
"cfd50_voltage_definition":"baseline-corrected positive level = 0.5 * peak_height",
"cfd50_leading_method":"last rising crossing before peak; a < level <= b; linear interpolation; left point >= baseline end with shared CFD roundoff tolerance",
"cfd50_falling_method":"first falling crossing after peak; bounding right point <= signal end; linear interpolation",
"charge_crossing_method":"nearest 8 mV intersections around peak; bounding left point >= baseline end and right point <= signal end; linear interpolation",
"charge_integration_method":"legacy pulse_charge: sum (voltage-threshold)*dt at interior points, half-point end corrections and fractional boundary triangles; add threshold*(right-left)",
"charge_grid_requirement":"positive uniform dt; interval error <= 1e-6*dt",
"charge_no_threshold_excess":"peak_height <= threshold: total/above/rectangle = 0; intersections and ToT = NaN",
"tot_8mv_method":"charge_right - charge_left",
"tot_cfd50_method":"cfd50_right - cfd50_time",
"undefined_values":"NaN for unavailable numeric estimates; counts 0 and status not_applicable for non-fit methods",
"schema_contract":"same tree names, branch names, types and C1-C4 array shapes for every condition; method estimates occupy the common fields, without duplicate raw features",
"fit_diagnostics":"fit_chi2_ndf, fit_residual_rms_mv, fit_n_points, fit_ndf and fit_status are always present; fit acceptance cuts belong to downstream analysis",
"event_selection":"all input events unless explicit max-events; no amplitude, SNR, clipping or window-edge cuts",
"status_scope":"calculation only; no analysis acceptance decision",
"status_codes":{"0":"ok","1":"invalid_waveform_or_window","2":"no_threshold_excess","3":"no_left_crossing","4":"no_right_crossing","5":"nonuniform_time_grid","6":"nonpositive_peak","7":"invalid_result","8":"not_applicable"},
"identity_mapping":{"sample_id":"raw waveforms.event_number","event_id":"raw waveforms.segment_number","source_entry":"raw waveforms entry index"}
})json";
    return json.str();
}

void WriteJson(const char* name, const std::string& json){
    TObjString object(json.c_str());
    Require(object.Write(name) > 0, std::string("Failed writing metadata: ") + name);
}
}

void WriteFeatureRoot(const std::filesystem::path& input_path, const std::filesystem::path& output_path,
                      long long max_events, const std::string& condition_name){
    namespace fs = std::filesystem;
    Require(max_events >= 0, "max-events must be nonnegative");
    const auto recipe = SelectFeatureExtractionCondition(condition_name);
    RequireImplementedFeatureMethod(recipe);
    const auto input = fs::absolute(input_path).lexically_normal();
    const auto output = fs::absolute(output_path).lexically_normal();
    Require(!fs::exists(output), "Output already exists: " + output.string());
    RootfileReader reader(input);
    const auto input_size = fs::file_size(input);
    const auto input_mtime = fs::last_write_time(input);
    const Long64_t input_events = reader.GetEventCount();
    const Long64_t count = max_events ? std::min<Long64_t>(max_events, input_events) : input_events;
    std::map<long long, std::vector<bool>> seen;
    Long64_t expected = 0;
    for(const auto& p: reader.GetScanPoints()){
        seen[p.event_number] = std::vector<bool>(p.nsegments, false);
        expected += p.nsegments;
    }
    Require(expected == input_events, "Event counts disagree between input TTrees");
    fs::create_directories(output.parent_path());
    const fs::path partial = output.string() + ".partial_" + std::to_string(gSystem->GetPid());
    Require(!fs::exists(partial), "Staging file already exists: " + partial.string());
    bool created = false;
    try{
        TFile file(partial.c_str(), "CREATE");
        Require(!file.IsZombie(), "Cannot create output ROOT file");
        created = true;
        file.SetCompressionLevel(4);
        {
            TTree features("features", "One entry per event; channel arrays C1,C2,C3,C4; no quality cuts");
            FeatureRow row;
            row.Bind(features);
            features.SetAutoFlush(-16 * 1024 * 1024);
            const auto& condition = recipe.waveform;
            for(Long64_t entry=0; entry<count; ++entry){
                const auto event = reader.ReadEventEntry(entry);
                auto& ids = seen.at(event.sample_id);
                Require(!ids.at(event.event_id), "Duplicate event ID within sample");
                ids[event.event_id] = true;
                row.sample_id = event.sample_id; row.event_id = event.event_id; row.source_entry = entry;
                row.x_um = event.position.x_um; row.y_um = event.position.y_um; row.z_um = event.position.z_um;
                for(int ch=0; ch<kNChannels; ++ch)
                    row.SetChannel(ch, event, ExtractEventFeatures(event.waveforms[ch], condition));
                Require(features.Fill() > 0, "Failed writing feature event");
                if((entry + 1) % 100000 == 0) std::cout << "Extracted " << entry + 1 << '/' << count << " events\n";
            }
            Require(features.Write() > 0, "Failed writing feature TTree");
            TTree samples("samples", "One entry per input sample; input and written event counts");
            Long64_t sample_id = 0;
            Int_t n_events_input = 0, n_events_written = 0;
            Double_t x_um = 0, y_um = 0, z_um = 0;
            samples.Branch("sample_id", &sample_id); samples.Branch("n_events_input", &n_events_input);
            samples.Branch("n_events_written", &n_events_written);
            samples.Branch("x_um", &x_um); samples.Branch("y_um", &y_um); samples.Branch("z_um", &z_um);
            for(const auto& p: reader.GetScanPoints()){
                sample_id = p.event_number; n_events_input = p.nsegments;
                n_events_written = int(std::count(seen.at(sample_id).begin(), seen.at(sample_id).end(), true));
                if(count == input_events) Require(n_events_written == n_events_input, "Missing event within sample");
                x_um = p.position.x_um; y_um = p.position.y_um; z_um = p.position.z_um;
                Require(samples.Fill() > 0, "Failed writing sample metadata");
            }
            Require(samples.Write() > 0, "Failed writing samples TTree");
            WriteJson("extraction_config", ExtractionConfig(recipe));
            TNamed condition_metadata("feature_condition", recipe.name.c_str());
            Require(condition_metadata.Write() > 0, "Failed writing feature condition name");
            TParameter<int> schema_metadata("feature_schema_version", kFeatureSchemaVersion);
            Require(schema_metadata.Write() > 0, "Failed writing feature schema version");
            std::time_t now = std::time(nullptr);
            std::ostringstream timestamp;
            timestamp << std::put_time(std::gmtime(&now), "%Y-%m-%dT%H:%M:%SZ");
            std::ostringstream provenance;
            provenance << "{\"schema_version\":1,\"input_root\":" << JsonQuote(input.string())
                << ",\"input_uuid\":" << JsonQuote(reader.GetInputUuid()) << ",\"input_bytes\":" << input_size
                << ",\"input_mtime_ticks\":" << input_mtime.time_since_epoch().count()
                << ",\"source_trace_directory\":" << JsonQuote(reader.GetSourceDirectory())
                << ",\"created_utc\":" << JsonQuote(timestamp.str())
                << ",\"root_version\":" << JsonQuote(gROOT->GetVersion())
                << ",\"build\":" << TCTSCAN_FEATURE_BUILD_JSON
                << ",\"source_sha256\":" << JsonQuote(TCTSCAN_SOURCE_SHA256)
                << ",\"input_events\":" << input_events << ",\"written_events\":" << count
                << ",\"requested_max_events\":" << max_events
                << ",\"all_input_events\":" << (count == input_events ? "true" : "false")
                << ",\"trigger_elapsed_present\":" << (reader.HasTriggerElapsed() ? "true" : "false") << '}';
            WriteJson("provenance", provenance.str());
            Require(fs::file_size(input) == input_size && fs::last_write_time(input) == input_mtime,
                    "Input changed during extraction");
            TParameter<int> complete("complete", 1);
            Require(complete.Write() > 0, "Failed writing completion marker");
        }
        file.Close();
        Require(!file.TestBit(TFile::kWriteError), "ROOT output write failed");
        // Publish without overwriting a file that appeared during extraction.
        fs::create_hard_link(partial, output);
        fs::remove(partial);
        std::cout << "Wrote " << count << " events to " << output << '\n';
    }catch(...){
        if(created){std::error_code error; fs::remove(partial, error);}
        throw;
    }
}
} // namespace tctscan
