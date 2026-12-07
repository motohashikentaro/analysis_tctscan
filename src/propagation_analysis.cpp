#include "propagation_analysis.h"
#include "plot_supporter.h"
#include "propagation_output.h"
#include "result_writer.h"

#include <iostream>

namespace tctscan{
int RunPropagationAnalysis(int argc, char* argv[], AnalysisKind kind){
    try{
        using namespace tctscan;
        const bool xy = kind == AnalysisKind::kPropagationXYMaps;
        const auto options = ParseAnalysisOptions(argc, argv, kind);
        if(options.help) return 0;
        RootfileReader reader(options.input);
        // Reuse waveform averaging, feature extraction, grid validation and event indexing.
        const auto scan = AnalyzeScan(reader, options, xy);
        ResultWriter output(options.output);
        auto rows = output.OpenCsv("propagation_delay.csv");
        auto summary = output.OpenCsv("position_values.csv");
        auto failures = output.OpenCsv("failure_counts.csv");
        rows << "event_number,segment_number,channel,x_um,y_um,z_um,t0_s,dt_s,baseline_mV,amplitude_mV,noise_rms_mV,snr,delay_ns,clipped,n_crossings,valid,reason\n";
        summary << "event_number,x_um,y_um,z_um,ix,iy,leading_channel,subleading_channel,leading_amplitude_mV,subleading_amplitude_mV,amplitude_gap_mV,leading_tie,n_leading_clipped_in_average,n_requested,n_valid,valid_fraction,mean_delay_ns,median_delay_ns,stddev_ns,stderr_ns,map_valid\n";
        failures << "event_number,channel,reason,count\n";
        std::ofstream all_rows, all_summary, all_failures;
        {
            all_rows = output.OpenCsv("all_channels_delay.csv");
            all_summary = output.OpenCsv("channel_position_values.csv");
            all_failures = output.OpenCsv("all_channels_failure_counts.csv");
            all_rows << "event_number,segment_number,channel,x_um,y_um,z_um,t0_s,dt_s,baseline_mV,amplitude_mV,noise_rms_mV,snr,delay_ns,clipped,n_crossings,valid,reason\n";
            all_summary << "event_number,channel,x_um,y_um,z_um,amplitude_mV,n_requested,n_valid,valid_fraction,mean_delay_ns,median_delay_ns,stddev_ns,stderr_ns,graph_valid\n";
            all_failures << "event_number,channel,reason,count\n";
        }
        std::vector<PropagationPointResult> results;
        for(const auto& p: scan.points){
            PropagationPointResult result;
            result.amplitude_order = RankAmplitudeChannels(p.features);
            int channel = result.amplitude_order[0];
            std::array<std::vector<CfdResult>, kNChannels> timings;
            for(int segment: scan.segments){
                const auto shot = reader.ReadShot(p.point.event_number, segment);
                for(int ch=0; ch<kNChannels; ++ch){
                    auto timing = AnalyzeCfd(shot.waveforms[ch], options.feature, options.propagation);
                    if(ch == channel) WritePropagationRow(rows, shot, ch, timing);
                    WritePropagationRow(all_rows, shot, ch, timing);
                    timings[ch].push_back(timing);
                }
            }
            for(int ch=0; ch<kNChannels; ++ch){
                auto& s = result.channel_summaries[ch];
                s = SummarizePropagation(timings[ch], options.propagation.min_valid);
                {
                    all_summary << p.point.event_number << ',' << ch + 1 << ',' << p.point.position.x_um
                                << ',' << p.point.position.y_um << ',' << p.point.position.z_um << ',';
                    WriteNumber(all_summary, p.features[ch].amplitude_mv);
                    all_summary << ',' << s.n_requested << ',' << s.n_valid;
                    for(double v: {s.n_requested ? double(s.n_valid)/s.n_requested : NAN,
                                   s.mean_ns, s.median_ns, s.stddev_ns, s.stderr_ns}){
                        all_summary << ',';
                        WriteNumber(all_summary, v);
                    }
                    all_summary << ',' << s.map_valid << '\n';
                    for(const auto& [reason, count]: s.reasons){
                        if(reason != "ok") all_failures << p.point.event_number << ',' << ch + 1 << ',' << reason << ',' << count << '\n';
                    }
                }
            }
            result.summary = result.channel_summaries[channel];
            WritePropagationSummary(summary, p, result);
            for(const auto& [reason, count]: result.summary.reasons){
                if(reason != "ok") failures << p.point.event_number << ',' << channel + 1 << ',' << reason << ',' << count << '\n';
            }
            results.push_back(result);
        }
        CloseOutput(rows);
        CloseOutput(summary);
        CloseOutput(failures);
        {
            CloseOutput(all_rows);
            CloseOutput(all_summary);
            CloseOutput(all_failures);
        }
        PlotSupporter::Initialize();
        if(xy) WritePropagationMaps(scan, results, options, output.Path(""));
        else WritePropagationScan(scan, results, options, output.Path(""));
        output.WriteConditions(options, kind, scan.source_directory, ScanSelections(scan));
        output.Finish();
        return 0;
    }catch(const std::exception& error){
        std::cerr << "Error: " << error.what() << '\n';
        return 1;
    }
}

} // namespace tctscan
