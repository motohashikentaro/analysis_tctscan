"""Compare new centroids with the old independent kernel; no event result files."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

PROJECT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(PROJECT/"tools"), str(PROJECT/"checks/position_resolution")]
from feature_reader import FeatureReader
from feature_analysis_conditions import compose, load_geometry
from feature_analysis import reconstruct
import check_position as legacy


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("feature", type=Path)
    parser.add_argument("report", type=Path)
    parser.add_argument("--geometry", type=Path)
    args = parser.parse_args()
    if args.report.exists(): parser.error("Report already exists")
    c = compose()
    counters = {}
    maximum, events, samples = 0., 0, 0
    with FeatureReader(args.feature) as reader:
        if reader.config["condition_name"] != "linear_cfd50_v1":
            parser.error("Legacy reference comparison is defined for linear_cfd50_v1")
        pixels, geometry = load_geometry(reader.run, args.geometry)
        if pixels is None: parser.error("Configured electrode coordinates are required")
        for data in reader.batches():
            events += len(data["event_ids"]); samples += 1
            status = np.where((data["feature_status"] != 0) | data["clipped"] | data["peak_at_window_edge"], "invalid", "ok")
            charge_status = np.where(data["charge_status"] == 0, "ok", np.where(data["charge_status"] == 2, "below_threshold", "invalid"))
            old = legacy.reconstruct(dict(amplitude_mv=data["peak_height_mv"], noise_mv=data["noise_mv"],
                                         charge_mv_ns=data["charge_8mv_mv_ns"], status=status, charge_status=charge_status), pixels, 8, 5)
            new = reconstruct(data, pixels, c["selection"], c["reconstruction"])
            common_old = np.logical_and.reduce([r["valid"] for r in old])
            for before, after in zip(old, new):
                np.testing.assert_array_equal(before["valid"], after["valid"])
                np.testing.assert_array_equal(common_old, after["common"])
                np.testing.assert_allclose(before["reco"], after["reco"], rtol=1e-12, atol=1e-10, equal_nan=True)
                finite = np.isfinite(before["reco"]) & np.isfinite(after["reco"])
                if finite.any(): maximum = max(maximum, float(np.max(np.abs(before["reco"][finite]-after["reco"][finite]))))
                count = counters.setdefault(after["name"], dict(valid=0, common_valid=0))
                count["valid"] += int(after["valid"].sum()); count["common_valid"] += int(after["common"].sum())
        report = dict(result="passed", input=str(reader.path), feature_uuid=reader.uuid, events=events, samples=samples,
                      methods=counters, max_coordinate_difference_um=maximum, conditions=c, geometry=geometry,
                      reference_source_sha256=hashlib.sha256(Path(legacy.__file__).read_bytes()).hexdigest(),
                      population="8 mV / SNR 5; clipped/edge excluded; weak selected ch keep weights; method and common populations compared")
    with args.report.open("x") as stream: json.dump(report, stream, indent=2, ensure_ascii=False, allow_nan=False); stream.write("\n")
    print("PASS reconstruction migration:", events, "events;", maximum, "um maximum difference")


if __name__ == "__main__":
    main()
