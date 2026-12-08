"""Single source of shared analysis defaults for Python and generated C++."""
import json
import math
from pathlib import Path
import sys

PROFILE_PATH = Path(__file__).resolve().parents[1] / "config/analysis_quality.json"


def load_quality():
    profile = json.loads(PROFILE_PATH.read_text())
    if profile["schema_version"] != 1:
        raise ValueError("Unsupported analysis quality schema")
    for key in ("min_amplitude_mv", "min_snr", "charge_threshold_mv"):
        if not math.isfinite(profile[key]) or profile[key] <= 0:
            raise ValueError(f"Invalid {key}")
    if type(profile["min_valid"]) is not int or profile["min_valid"] < 2:
        raise ValueError("min_valid must be an integer >=2")
    baseline, signal = profile["baseline_window_ns"], profile["signal_window_ns"]
    if any(len(w) != 2 or not all(math.isfinite(x) for x in w) or w[0] >= w[1] for w in (baseline, signal)) or baseline[1] >= signal[0]:
        raise ValueError("Invalid analysis windows")
    return profile


def generate_header(target):
    profile = load_quality()
    values = dict(ChargeThresholdMv=profile["charge_threshold_mv"], MinAmplitudeMv=profile["min_amplitude_mv"], MinSnr=profile["min_snr"],
                  MinValid=profile["min_valid"], BaselineBeginNs=profile["baseline_window_ns"][0],
                  BaselineEndNs=profile["baseline_window_ns"][1], SignalBeginNs=profile["signal_window_ns"][0],
                  SignalEndNs=profile["signal_window_ns"][1])
    lines = ["// Generated from config/analysis_quality.json; do not edit.", "#pragma once", "namespace tctscan::quality_defaults{"]
    lines += [f"inline constexpr {'int' if key == 'MinValid' else 'double'} k{key} = {value};" for key, value in values.items()]
    lines += [f"inline constexpr const char* kProfileJson = {json.dumps(json.dumps(profile, sort_keys=True))};", "}", ""]
    content = "\n".join(lines)
    target.parent.mkdir(parents=True, exist_ok=True)
    if not target.exists() or target.read_text() != content:
        target.write_text(content)


if __name__ == "__main__":
    generate_header(Path(sys.argv[1]))
