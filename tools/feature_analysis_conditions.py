"""Compose independently named functions and ordinary plotting options."""
import copy
import csv
import inspect
import json
from pathlib import Path

import numpy as np
from feature_reader import forbid_results_input
from analysis_methods import SELECTIONS, RECONSTRUCTIONS

PROJECT = Path(__file__).resolve().parents[1]
DEFAULTS = PROJECT / "config/feature_analysis_conditions.json"


def compose(path=DEFAULTS, selection="amplitude8", reconstruction=None, plot_options=None):
    path = forbid_results_input(path)
    registry = json.loads(path.read_text())
    if registry.get("schema_version") != 2:
        raise ValueError("Expected analysis condition schema 2")
    reconstruction = registry["default_reconstruction"] if reconstruction is None else reconstruction
    if isinstance(reconstruction, str):
        reconstruction = [reconstruction]
    if not reconstruction or len(set(reconstruction)) != len(reconstruction):
        raise ValueError("Reconstruction condition names must be nonempty and unique")
    def resolve(group, name, functions, arguments):
        try:
            value = copy.deepcopy(registry[group][name])
        except KeyError as error:
            raise ValueError(f"Unknown {group} condition: {name}") from error
        allowed = {"function", "version", "parameters", "label"}
        if set(value)-allowed or not {"function", "version", "parameters"} <= set(value):
            raise ValueError(f"Invalid condition definition: {name}")
        if type(value["version"]) is not int or value["version"] < 1:
            raise ValueError("Invalid condition version")
        if value["function"] not in functions:
            raise ValueError(f"Unknown processing function: {value['function']}")
        inspect.signature(functions[value["function"]]).bind(*arguments, **value["parameters"])
        value["name"] = name
        return value
    chosen = resolve("selection", selection, SELECTIONS, [None])
    params = chosen["parameters"]
    for key in ("min_amplitude_mv", "min_snr"):
        if key in params and (not isinstance(params[key], (int,float)) or not np.isfinite(params[key]) or params[key] < 0):
            raise ValueError(f"Invalid {key}")
    for key in ("exclude_clipped", "exclude_window_edge"):
        if key in params and type(params[key]) is not bool:
            raise ValueError(f"Invalid {key}")
    chi = params.get("max_fit_chi2_ndf")
    if chi is not None and (not np.isfinite(chi) or chi <= 0):
        raise ValueError("Invalid fit acceptance bound")
    minimum = registry["min_valid"]
    if type(minimum) is not int or minimum < 1:
        raise ValueError("Invalid minimum valid count")
    plot = json.loads(DEFAULTS.read_text())["plot_defaults"]
    plot.update(copy.deepcopy(registry["plot_defaults"]))
    plot.update({k:v for k,v in (plot_options or {}).items() if v is not None})
    if type(plot["bins"]) is not int or not 2 <= plot["bins"] <= 500 or not 50 <= plot["dpi"] <= 300:
        raise ValueError("Invalid bins or dpi")
    for key in ("x_range", "y_range", "color_range", "voltage_zoom", "charge_zoom"):
        if key in plot:
            pair = plot[key]
            if len(pair) != 2 or not np.isfinite(pair).all() or pair[0] >= pair[1]:
                raise ValueError(f"Invalid {key}")
    for key in ("voltage_bin_width", "charge_bin_width", "voltage_zoom_bin_width", "charge_zoom_bin_width"):
        if key in plot and (not np.isfinite(plot[key]) or plot[key] <= 0):
            raise ValueError(f"Invalid {key}")
    return dict(schema_version=2, selection=chosen,
                reconstruction=[resolve("reconstruction", n, RECONSTRUCTIONS, [None,None,None]) for n in reconstruction],
                min_valid=minimum, plot=plot, registry_path=str(path))


def load_geometry(run, explicit=None, reconstruction=True):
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
    axes_used = set()
    for row in rows:
        if row.get("role", "readout") != "readout":
            continue
        ch = int(row["channel"])
        coordinate_key = (ch, row.get("axis", "xy").lower())
        if ch not in range(1, 5) or coordinate_key in axes_used:
            raise ValueError("Invalid or duplicate geometry channel")
        used.add(ch)
        axes_used.add(coordinate_key)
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
    if reconstruction and len(used) < 2:
        raise ValueError("At least two readout channels must be configured")
    active = np.isfinite(pixels).any(axis=1)
    if reconstruction and not any(np.isfinite(pixels[active, i]).all() for i in (0, 1)):
        raise ValueError("Readout channels must share at least one known axis")
    return pixels, dict(status="configured", source=str(path), auto_detection=False,
                        pixels_um=[[float(v) if np.isfinite(v) else None for v in p] for p in pixels], rows=rows)
