"""Compose named selection, reconstruction, statistics and plotting recipes."""
import copy
import csv
import json
from pathlib import Path

import numpy as np
from feature_reader import forbid_results_input

PROJECT = Path(__file__).resolve().parents[1]
DEFAULTS = PROJECT / "config/feature_analysis_conditions.json"


def compose(path=DEFAULTS, selection="signal8", reconstruction="centroid9", statistics="standard", plot="standard"):
    path = forbid_results_input(path)
    registry = json.loads(path.read_text())
    if registry.get("schema_version") != 1:
        raise ValueError("Unsupported analysis condition registry")
    names = dict(selection=selection, reconstruction=reconstruction, statistics=statistics, plot=plot)
    try:
        result = {k: copy.deepcopy(registry[k][v]) for k, v in names.items()}
    except KeyError as error:
        raise ValueError(f"Unknown condition: {error}") from error
    result.update(names=names, registry_path=str(path))
    q, r, st, pl = (result[k] for k in ("selection", "reconstruction", "statistics", "plot"))
    expected = dict(selection={"min_amplitude_mv", "min_snr", "exclude_clipped", "exclude_window_edge", "max_fit_chi2_ndf"},
                    reconstruction={"channels", "weights"}, statistics={"min_valid"}, plot={"bins", "dpi"})
    for group, keys in expected.items():
        if set(result[group]) != keys:
            raise ValueError(f"Missing or unsupported {group} condition keys: {set(result[group]) ^ keys}")
    for k in ("min_amplitude_mv", "min_snr"):
        if not np.isfinite(q[k]) or q[k] < 0:
            raise ValueError(f"Invalid {k}")
    for k in ("exclude_clipped", "exclude_window_edge"):
        if type(q[k]) is not bool:
            raise ValueError(f"Invalid {k}")
    if q["max_fit_chi2_ndf"] is not None and (not np.isfinite(q["max_fit_chi2_ndf"]) or q["max_fit_chi2_ndf"] <= 0):
        raise ValueError("Invalid fit acceptance condition")
    if not r["channels"] or len(set(r["channels"])) != len(r["channels"]) or any(type(n) is not int or n not in (2, 3, 4) for n in r["channels"]):
        raise ValueError("Invalid reconstruction channels")
    if not r["weights"] or len(set(r["weights"])) != len(r["weights"]) or any(w not in ("A", "A2", "Q") for w in r["weights"]):
        raise ValueError("Invalid reconstruction weights")
    if type(st["min_valid"]) is not int or st["min_valid"] < 2:
        raise ValueError("Invalid minimum valid count")
    if type(pl["bins"]) is not int or not 2 <= pl["bins"] <= 500 or type(pl["dpi"]) is not int or not 50 <= pl["dpi"] <= 300:
        raise ValueError("Invalid plot size")
    return result


def load_geometry(run, explicit=None):
    directory = PROJECT / "config/electrodes"
    path = Path(explicit) if explicit else directory/(run+".json") if (directory/(run+".json")).is_file() else directory/(run+".csv")
    if not path.is_file():
        if explicit:
            raise ValueError(f"Geometry configuration missing: {path}")
        return None, dict(status="not_configured", source=None, auto_detection=False)
    path = forbid_results_input(path)
    pixels = np.full((4, 2), np.nan)
    if path.suffix == ".json":
        config = json.loads(path.read_text())
        if config.get("run") != run:
            raise ValueError("Geometry configuration run mismatch")
        rows = config["electrodes"]
    else:
        with path.open() as stream:
            rows = list(csv.DictReader(stream))
    used = set()
    for row in rows:
        if row.get("role", "readout") != "readout":
            continue
        ch = int(row["channel"])
        if ch not in range(1, 5) or ch in used:
            raise ValueError("Invalid or duplicate geometry channel")
        used.add(ch)
        if "axis" in row:
            axis = row["axis"].lower()
            if axis not in ("x", "y"):
                raise ValueError("Reconstruction requires X/Y geometry")
            pixels[ch-1, "xy".index(axis)] = float(row["center_um"])
        else:
            for i, axis in enumerate("xy"):
                value = row.get(axis + "_um")
                if value is not None and value != "":
                    pixels[ch-1, i] = float(value)
        if not np.isfinite(pixels[ch-1]).any() or np.isinf(pixels[ch-1]).any():
            raise ValueError("Nonfinite geometry coordinates")
    if len(used) < 2:
        raise ValueError("At least two readout channels must be configured")
    active = np.isfinite(pixels).any(axis=1)
    if not any(np.isfinite(pixels[active, i]).all() for i in (0, 1)):
        raise ValueError("Readout channels must share at least one known axis")
    return pixels, dict(status="configured", source=str(path), auto_detection=False,
                        pixels_um=[[float(v) if np.isfinite(v) else None for v in p] for p in pixels], rows=rows)
