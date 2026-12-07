#include "propagation_output.h"
#include "analysis_support.h"
#include "plot_supporter.h"
#include "scan_plotter.h"

#include <algorithm>
#include <TCanvas.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1.h>
#include <TLegend.h>
#include <TNamed.h>

namespace tctscan{

void WritePropagationScan(const ScanResult& scan, const std::vector<PropagationPointResult>& results,
                          const AnalysisOptions& options, const std::filesystem::path& directory){
    Require(scan.points.size() == results.size(), "Propagation point count mismatch");
    auto bands = std::filesystem::path(TCTSCAN_PROJECT_ROOT) / "config/electrodes" /
                 (options.input.stem().string() + ".csv");
    if(std::filesystem::is_regular_file(bands)){
        std::filesystem::copy_file(bands, directory / "electrode_bands.csv");
    }else bands.clear();

    TFile root((directory / "graphs.root").c_str(), "CREATE");
    Require(!root.IsZombie(), "Cannot create propagation graphs ROOT file");
    TNamed("source_trace_directory", scan.source_directory.c_str()).Write();
    for(bool all_channels: {false, true}){
        for(bool voltage: {true, false}){
            const std::string name = std::string(voltage ? "propagation_delay_vs_voltage" : "propagation_delay_vs_stage_position") +
                                     (all_channels ? "_all_channels" : "");
            const std::string x_title = voltage ? (all_channels ? "Channel mean-waveform Voltage [mV]" : "Leading mean-waveform Voltage [mV]") :
                                                 std::string(1, scan.axis) + " stage position [#mum]";
            TGraphErrors graph;
            graph.SetName(name.c_str());
            graph.SetTitle((";" + x_title + ";Propagation delay [ns]").c_str());
            std::array<TGraphErrors, kNChannels> channels;
            double xmin = INFINITY, xmax = -INFINITY, ymin = INFINITY, ymax = -INFINITY;
            for(size_t i=0; i<results.size(); ++i){
                const auto& p = scan.points[i];
                const auto& r = results[i];
                for(int ch=0; ch<kNChannels; ++ch){
                    if(!all_channels && ch != r.amplitude_order[0]) continue;
                    const auto& s = all_channels ? r.channel_summaries[ch] : r.summary;
                    double x = voltage ? p.features[ch].amplitude_mv : ScanCoordinate(p.point.position, scan.axis);
                    xmin = std::min(xmin, x);
                    xmax = std::max(xmax, x);
                    if(!s.map_valid) continue;
                    // With min_valid=1 the mean exists, but a sample standard error does not.
                    double error = std::isfinite(s.stderr_ns) ? s.stderr_ns : 0;
                    int n = graph.GetN(), nc = channels[ch].GetN();
                    graph.SetPoint(n, x, s.mean_ns);
                    graph.SetPointError(n, 0, error);
                    channels[ch].SetPoint(nc, x, s.mean_ns);
                    channels[ch].SetPointError(nc, 0, error);
                    ymin = std::min(ymin, s.mean_ns - error);
                    ymax = std::max(ymax, s.mean_ns + error);
                }
            }
            if(!std::isfinite(ymin)){ymin = 0; ymax = 1;}
            const double ypad = std::max((ymax - ymin)*.15, .005);
            ymin -= ypad;
            ymax += 2*ypad;
            if(xmin == xmax){xmin -= .5; xmax += .5;}
            const double xpad = (xmax - xmin)*.02;
            xmin -= xpad;
            xmax += xpad;

            TCanvas canvas((name + "_canvas").c_str(), "", 1200, 800);
            PlotSupporter::SetPadStyle(&canvas);
            canvas.SetTopMargin(.23);
            auto* frame = canvas.DrawFrame(xmin, ymin, xmax, ymax);
            frame->SetTitle(graph.GetTitle());
            PlotSupporter::SetAxesStyle(frame->GetXaxis(), frame->GetYaxis());
            if(!voltage) DrawElectrodeBands(bands, scan.axis, xmin, xmax, ymin, ymax);
            TLegend legend(.60, .79, .96, .84);
            legend.SetNColumns(4);
            legend.SetBorderSize(0);
            legend.SetFillStyle(0);
            for(int ch=0; ch<kNChannels; ++ch){
                auto& curve = channels[ch];
                curve.SetName((name + "_C" + std::to_string(ch + 1)).c_str());
                curve.SetMarkerStyle(20 + ch);
                curve.SetMarkerSize(.65);
                curve.SetMarkerColor(PlotSupporter::ChannelColor(ch));
                curve.SetLineColor(PlotSupporter::ChannelColor(ch));
                if(curve.GetN()) curve.Draw("P SAME");
                legend.AddEntry(&curve, ("C" + std::to_string(ch + 1)).c_str(), "p");
                curve.Write();
            }
            legend.Draw();
            PlotSupporter::DrawLabel(.13, .94, options.input.stem().string() + (all_channels ? " | all-channel propagation delay" : " | leading-channel propagation delay"));
            PlotSupporter::DrawLabel(.13, .89, "Mean valid-shot delay #pm standard error | " + std::string(all_channels ? "channel-positions: " : "positions: ") +
                std::to_string(graph.GetN()) + "/" + std::to_string(scan.points.size() * (all_channels ? kNChannels : 1)), .027);
            const auto& c = options.propagation;
            PlotSupporter::DrawLabel(.13, .85, "CFD=" + NumberText(c.cfd_fraction) +
                " | Voltage #geq " + NumberText(c.min_amplitude_mv) + " mV | S/N #geq " +
                NumberText(c.min_snr) + " | min valid=" + std::to_string(c.min_valid), .025);
            if(!graph.GetN()) PlotSupporter::DrawLabel(.3, .5, "No positions pass timing quality cuts");
            const auto png = directory / (name + ".png");
            canvas.SaveAs(png.c_str());
            CheckPng(png);
            graph.Write();
        }
    }
    Require(!root.TestBit(TFile::kWriteError), "Error writing propagation graphs");
    root.Close();
}

} // namespace tctscan
