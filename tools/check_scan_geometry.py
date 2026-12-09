"""Inspect scan_info coordinates without reading waveform data (requires PyROOT)."""

import argparse
from array import array
import csv
import itertools
import math
from pathlib import Path
import sys


def summarize(points):
    if not points:
        raise ValueError("scan_info is empty")
    if any(not math.isfinite(v) for p in points for v in p):
        raise ValueError("Non-finite coordinate")
    # Stage positions are compared to 1e-6 um to ignore floating point noise.
    points = [tuple(round(v, 6) for v in p) for p in points]
    axes = [sorted(set(p[i] for p in points)) for i in range(3)]
    unique = set(points)
    xy = {(p[0], p[1]) for p in points}
    result = {"entries": len(points), "unique_points": len(unique),
              "duplicates": len(points) - len(unique),
              "xy_unique_points": len(xy),
              "xy_missing_grid_points": len(axes[0]) * len(axes[1]) - len(xy),
              "xy_duplicate_entries": len(points) - len(xy)}
    for name, values in zip("xyz", axes):
        gaps = sorted(set(round(b - a, 6) for a, b in itertools.pairwise(values)))
        result.update({f"{name}_points": len(values), f"{name}_min_um": values[0],
                       f"{name}_max_um": values[-1],
                       f"{name}_span_um": round(values[-1] - values[0], 6),
                       f"{name}_pitch_um": ";".join(f"{g:g}" for g in gaps) or "fixed"})
    return result, axes, sorted(unique)


def read_points(ROOT, path):
    source = ROOT.TFile.Open(str(path))
    if not source or source.IsZombie():
        raise ValueError(f"Cannot open {path}")
    try:
        tree = source.Get("scan_info")
        if not tree or not tree.InheritsFrom("TTree"):
            raise ValueError("Missing scan_info TTree")
        tree.SetBranchStatus("*", False)
        for name in ("x_um", "y_um", "z_um"):
            if not tree.GetBranch(name):
                raise ValueError(f"Missing {name} branch")
            tree.SetBranchStatus(name, True)
        return [tuple(float(getattr(row, f"{a}_um")) for a in "xyz") for row in tree]
    finally:
        source.Close()


def plot(ROOT, path, output, result, axes, points):
    if len(axes[0]) <= 1 or len(axes[1]) <= 1:
        return
    # XY projection also covers scans with a varying focus/stage Z coordinate.
    i, j = 0, 1
    a, b = "xyz"[i], "xyz"[j]
    canvas = ROOT.TCanvas("geometry", "Scan geometry", 1000, 850)
    canvas.SetGrid()
    canvas.SetLeftMargin(0.13)
    canvas.SetTopMargin(0.28)
    graph = ROOT.TGraph(len(points), array("d", (p[i] for p in points)),
                        array("d", (p[j] for p in points)))
    graph.SetTitle(f"{path.stem};{a.upper()} [#mum];{b.upper()} [#mum]")
    graph.SetMarkerStyle(20)
    graph.SetMarkerSize(0.55)
    graph.Draw("AP")
    # Use equal coordinate scales in the actual drawable frame (pixels).
    frame_width = canvas.GetWw() * (1 - canvas.GetLeftMargin() - canvas.GetRightMargin())
    frame_height = canvas.GetWh() * (1 - canvas.GetTopMargin() - canvas.GetBottomMargin())
    scale = max((axes[0][-1] - axes[0][0]) * 1.1 / frame_width,
                (axes[1][-1] - axes[1][0]) * 1.1 / frame_height)
    x_center = (axes[0][-1] + axes[0][0]) / 2
    y_center = (axes[1][-1] + axes[1][0]) / 2
    graph.GetXaxis().SetLimits(x_center - scale * frame_width / 2,
                               x_center + scale * frame_width / 2)
    graph.SetMinimum(y_center - scale * frame_height / 2)
    graph.SetMaximum(y_center + scale * frame_height / 2)
    canvas.Modified()
    canvas.Update()
    label = ROOT.TPaveText(0.13, 0.75, 0.89, 0.91, "NDC")
    label.SetFillColor(0)
    label.SetTextSize(0.024)
    label.AddText(f"{len(axes[i])} x {len(axes[j])} points; span: "
                  f"{result[a + '_span_um']:g} x {result[b + '_span_um']:g} #mum")
    label.AddText(f"Pitch {a.upper()}/{b.upper()} [#mum]: "
                  f"{result[a + '_pitch_um']} / {result[b + '_pitch_um']}")
    label.AddText(f"XY projection; Z: {result['z_min_um']:g} .. {result['z_max_um']:g} #mum")
    label.AddText(f"Missing XY grid points: {result['xy_missing_grid_points']}; "
                  f"repeated XY entries: {result['xy_duplicate_entries']}")
    label.Draw()
    canvas.SaveAs(str(output / f"{path.stem}_geometry.png"))
    canvas.Close()


def main():
    base = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", nargs="*", type=Path, help="ROOT files or directories; default: data/")
    parser.add_argument("--output-dir", type=Path, default=base / "results/geometry_check")
    args = parser.parse_args()
    paths = sorted({p.resolve() for item in (args.inputs or [base / "data"])
                    for p in (item.glob("*.root") if item.is_dir() else [item])})
    if not paths:
        parser.error("No ROOT files found")
    import ROOT
    ROOT.gROOT.SetBatch(True)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    results = []
    failed = False
    for path in paths:
        try:
            result, axes, points = summarize(read_points(ROOT, path))
            result = {"file": str(path), **result}
            plot(ROOT, path, args.output_dir, result, axes, points)
            results.append(result)
            print(path.name)
            for a in "xyz":
                print(f"  {a.upper()}: {result[a + '_points']} points, "
                      f"{result[a + '_min_um']:g} .. {result[a + '_max_um']:g} um, "
                      f"span {result[a + '_span_um']:g} um, pitch {result[a + '_pitch_um']} um")
            print(f"  unique XYZ={result['unique_points']}, "
                  f"missing XY={result['xy_missing_grid_points']}, "
                  f"repeated XY={result['xy_duplicate_entries']}")
        except Exception as exc:
            print(f"ERROR {path}: {exc}", file=sys.stderr)
            failed = True
    if results:
        with (args.output_dir / "geometry_summary.csv").open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(results[0]))
            writer.writeheader()
            writer.writerows(results)
        from plot_descriptions import write_plot_descriptions
        write_plot_descriptions(args.output_dir)
    return int(failed)


if __name__ == "__main__":
    if '--legacy-raw' in sys.argv:
        sys.argv.remove('--legacy-raw')
        sys.exit(main())
    from analyze_features import main as feature_main
    sys.exit(feature_main(default_analysis='geometry_check'))
