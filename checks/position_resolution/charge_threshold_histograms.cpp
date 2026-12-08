#include "analysis_support.h"
#include "event_selection.h"
#include "rootfile_reader.h"
#include "pulse_charge.h"
#include <TMD5.h>
#include <TROOT.h>
#include <array>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>

using namespace tctscan;

// Aggregate in memory: no per-shot CSV or intermediate event table is written.
int main(int argc, char** argv) {
    try {
        Require(argc >= 3, "Usage: charge_threshold_histograms INPUT.root AUDIT.json [THRESHOLD_MV ...] (default: 8 10 15)");
        const std::filesystem::path input = std::filesystem::absolute(argv[1]), output = argv[2];
        Require(!std::filesystem::exists(output), "Audit output exists");
        RootfileReader reader(input);
        FeatureCondition condition;
        ValidateFeatureCondition(condition);
        std::vector<long long> events;
        for(const auto& p: reader.GetScanPoints()) events.push_back(p.event_number);
        const auto selections = SelectEvents(reader, events, {});
        reader.IndexEvents(events);
        // Explicit values requested for this comparison, not new global defaults.
        std::vector<double> thresholds{8, 10, 15};
        if(argc > 3) {
            thresholds.clear();
            for(int i = 3; i < argc; ++i) {
                size_t end = 0;
                const std::string value = argv[i];
                const double threshold = std::stod(value, &end);
                Require(end == value.size() && std::isfinite(threshold) && threshold > 0,
                        "Threshold must be finite and positive");
                thresholds.push_back(threshold);
            }
            std::sort(thresholds.begin(), thresholds.end());
            Require(std::adjacent_find(thresholds.begin(), thresholds.end()) == thresholds.end(),
                    "Thresholds must be distinct");
        }
        constexpr double bin_width = .5; // mV ns; rebinned for display in Python.
        struct Histogram {
            std::map<long long, long long> counts;
            std::map<std::string, long long> statuses;
            long long total = 0, finite = 0, zero = 0;
            double maximum = 0;
        };
        std::vector<std::array<Histogram, 4>> histograms(thresholds.size());
        long long shots = 0;
        for(const auto& selection: selections) {
            for(int segment: selection.segments) {
                const auto shot = reader.ReadShot(selection.point.event_number, segment);
                ++shots;
                for(int ch = 0; ch < 4; ++ch) {
                    for(size_t t = 0; t < thresholds.size(); ++t) {
                        const auto f = position_check::Extract(shot.waveforms[ch], condition, thresholds[t]);
                        auto& h = histograms[t][ch];
                        ++h.total;
                        ++h.statuses[f.charge_status];
                        if(std::isfinite(f.charge)) {
                            Require(f.charge >= 0, "Unexpected negative charge");
                            Require((f.charge_status == "below_threshold" && f.charge == 0) ||
                                    (f.charge_status == "ok" && f.charge > 0), "Charge status mismatch");
                            ++h.finite;
                            if(f.charge == 0) ++h.zero;
                            h.maximum = std::max(h.maximum, f.charge);
                            ++h.counts[static_cast<long long>(std::floor(f.charge/bin_width))];
                        }
                    }
                }
            }
            std::cout << "Processed event " << selection.point.event_number << " (" << shots << " shots)" << std::endl;
        }
        std::unique_ptr<TMD5> digest(TMD5::FileChecksum(input.c_str()));
        Require(bool(digest), "Input checksum failed");
        std::ofstream out(output);
        out << std::setprecision(17)
            << "{\"analysis\":\"charge_threshold_comparison\",\"input_root\":" << JsonQuote(input.string())
            << ",\"input_md5\":" << JsonQuote(digest->AsString())
            << ",\"source_directory\":" << JsonQuote(reader.GetSourceDirectory())
            << ",\"root_version\":" << JsonQuote(gROOT->GetVersion())
            << ",\"quality_profile\":" << quality_defaults::kProfileJson
            << ",\"n_positions\":" << selections.size() << ",\"n_shots_per_channel\":" << shots
            << ",\"base_bin_width_mv_ns\":" << bin_width << ",\"histograms\":[";
        bool comma = false;
        for(size_t t = 0; t < thresholds.size(); ++t) for(int ch = 0; ch < 4; ++ch) {
            const auto& h = histograms[t][ch];
            long long sum = 0;
            for(const auto& [bin, n]: h.counts) { (void)bin; sum += n; }
            Require(h.total == shots && sum == h.finite, "Histogram count mismatch");
            if(comma) out << ',';
            comma = true;
            out << "{\"threshold_mv\":" << thresholds[t] << ",\"channel\":" << ch+1
                << ",\"total\":" << h.total << ",\"finite\":" << h.finite << ",\"zero\":" << h.zero
                << ",\"undefined\":" << h.total-h.finite << ",\"maximum_mv_ns\":" << h.maximum
                << ",\"statuses\":{";
            bool sep = false;
            for(const auto& [status, n]: h.statuses) {
                if(sep) out << ',';
                sep = true;
                out << JsonQuote(status) << ':' << n;
            }
            out << "},\"counts\":[";
            sep = false;
            for(const auto& [bin, n]: h.counts) {
                if(sep) out << ',';
                sep = true;
                out << '[' << bin << ',' << n << ']';
            }
            out << "]}";
        }
        out << "]}\n";
        out.close();
        Require(bool(out), "Failed writing histogram audit");
    } catch(const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
