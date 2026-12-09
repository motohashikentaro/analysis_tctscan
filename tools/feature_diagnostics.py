"""Feature adapters for the existing electrode diagnostic commands."""
import argparse
from pathlib import Path
from analyze_features import run_analysis
from feature_analysis_conditions import compose, DEFAULTS


def main(kind):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--electrodes", required=True, type=Path)
    parser.add_argument("--channel", default=1, type=int, choices=range(1, 5))
    parser.add_argument("--conditions-file", default=DEFAULTS, type=Path)
    parser.add_argument("--selection", default="all_events")
    parser.add_argument("--plot", default="standard")
    args = parser.parse_args()
    try:
        conditions = compose(args.conditions_file, selection=args.selection, plot=args.plot)
        analysis = "threshold_histograms" if kind == "distance" else "electrode_voltage_overlay"
        run_analysis(args.input, analysis, conditions, output_dir=args.output, geometry_path=args.electrodes,
                     diagnostic=dict(kind=kind, channel=args.channel))
    except Exception as error:
        parser.exit(1, str(error)+"\n")
