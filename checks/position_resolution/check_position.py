#!/usr/bin/env python3
"""Exploratory pixel position analysis. No strip assumptions or origin recentering."""
import argparse
from array import array
import csv
import hashlib
import itertools
import json
import math
import shutil
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
from scipy import ndimage

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parent.parent
sys.path.insert(0, str(PROJECT / "tools"))
from analysis_quality import load_quality, PROFILE_PATH

METHODS = [(n, w) for n in (2, 3, 4) for w in ("A", "A2", "Q")]
CHANNEL_COLORS = ("#0072B2", "#D55E00", "#009E73", "#CC79A7")


def load_electrode_bands(run):
    path = PROJECT/"config/electrodes"/f"{run}.csv"
    if not path.is_file():
        return []
    with path.open(newline="") as stream:
        bands = list(csv.DictReader(stream))
    for band in bands:
        band.update(center_um=float(band["center_um"]), width_um=float(band["width_um"]),
                    channel=int(band["channel"]))
        if (band["axis"] not in "XYZ" or len(band["axis"]) != 1 or
                not np.isfinite([band["center_um"], band["width_um"]]).all() or band["width_um"] <= 0 or
                band["role"] not in ("readout", "ground") or
                (band["role"] == "readout" and band["channel"] not in range(1, 5)) or
                (band["role"] == "ground" and band["channel"] != 0)):
            raise ValueError(f"Invalid electrode band in {path}")
    return bands


def electrode_band_color(band):
    return CHANNEL_COLORS[band["channel"]-1] if band["role"] == "readout" else "#777777" if band["role"] == "ground" else "#E69F00"


def classify_electrode_candidates(candidates, bands):
    for candidate in candidates:
        candidate.update(electrode_role="candidate", readout_channel=0, electrode_label="Candidate")
        for band in bands:
            coordinate = candidate[f"{band['axis'].lower()}_um"]
            if np.isfinite(coordinate) and abs(coordinate-band["center_um"]) <= band["width_um"]/2:
                candidate.update(electrode_role=band["role"], readout_channel=band["channel"],
                                 electrode_label=band["label"], channel_hint=band["channel"])
                if band["role"] == "ground":
                    candidate["channel_hint_ratio"] = np.nan
                break
    return candidates


def draw_electrode_bands(ax, bands, axis):
    for band in bands:
        if band["axis"].lower() == axis.lower():
            half = band["width_um"]/2
            ax.axvspan(band["center_um"]-half, band["center_um"]+half,
                       color=electrode_band_color(band), alpha=.16, linewidth=0, zorder=0)


def electrode_band_legend(fig, bands):
    from matplotlib.patches import Patch
    labels = {}
    for band in bands:
        labels[band["label"]] = Patch(facecolor=electrode_band_color(band), alpha=.3, label=band["label"])
    if labels:
        fig.legend(handles=list(labels.values()), loc="outside lower center", ncol=len(labels),
                   title="Electrode regions")


def write_csv(path, rows, fields=None):
    rows = list(rows)
    if fields is None:
        fields = list(rows[0]) if rows else []
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            writer.writerow({k: "" if isinstance(v, (float, np.floating)) and not np.isfinite(v)
                             else v for k, v in row.items()})


def point_batches(path):
    """Bound memory by one measurement point, not the entire waveform run."""
    with path.open() as stream:
        for event, rows in itertools.groupby(csv.DictReader(stream), lambda r: int(r["event_number"])):
            shots = []
            for segment, group in itertools.groupby(rows, lambda r: int(r["segment_number"])):
                group = sorted(group, key=lambda r: int(r["channel"]))
                if [int(r["channel"]) for r in group] != [1, 2, 3, 4]:
                    raise ValueError("Each shot must contain exactly channels 1..4")
                coordinates = [(r["x_um"], r["y_um"], r["z_um"]) for r in group]
                if len(set(coordinates)) != 1:
                    raise ValueError("Channel coordinates disagree")
                shots.append((segment, group))
            first = shots[0][1][0]
            data = {"event_number": event,
                    "position": np.array([float(first[k]) for k in ("x_um", "y_um", "z_um")]),
                    "segments": np.array([s for s, _ in shots])}
            for key in ("amplitude_mv", "noise_mv", "charge_mv_ns"):
                data[key] = np.array([[float(r[key]) if r[key] else np.nan for r in group]
                                      for _, group in shots])
            for key in ("status", "charge_status"):
                data[key] = np.array([[r[key] for r in group] for _, group in shots])
            yield data


def summarize_points(features, threshold, min_snr):
    rows = []
    for batch in point_batches(features):
        amp, noise = batch["amplitude_mv"], batch["noise_mv"]
        # Saturated pulses remain hits for geometry; they are never reconstruction inputs.
        measurable = np.isfinite(amp).all(axis=1) & np.isfinite(noise).all(axis=1)
        hit = ((amp > threshold) & (amp >= min_snr * noise)).any(axis=1)
        n = int(measurable.sum())
        row = dict(event_number=batch["event_number"],
                   x_um=batch["position"][0], y_um=batch["position"][1], z_um=batch["position"][2],
                   n_requested=len(amp), n_geometry=n,
                   hit_fraction=float(hit[measurable].mean()) if n else np.nan,
                   clipped_fraction=float((batch["status"] == "clipped").any(axis=1).mean()))
        for c in range(4):
            finite = amp[:, c][np.isfinite(amp[:, c])]
            row[f"amplitude_c{c+1}_mv"] = float(np.median(finite)) if len(finite) else np.nan
        rows.append(row)
    return rows


def interval_from_samples(dark_values, all_values, width):
    """Center interval consistent with a dark block and its nearest bright neighbors.

    Sampling bounds only: not an optical/threshold uncertainty estimate.
    """
    lo, hi = float(np.max(dark_values) - width/2), float(np.min(dark_values) + width/2)
    before = all_values[all_values < np.min(dark_values)]
    after = all_values[all_values > np.max(dark_values)]
    bounded = bool(len(before) and len(after))
    if len(before):
        lo = max(lo, float(before[-1] + width/2))
    if len(after):
        hi = min(hi, float(after[0] - width/2))
    return lo, hi, bounded


def electrode_candidates(points, pad, pitch, max_dark, min_count, max_relative=0.):
    """Conservative axis-aligned observed candidates; never invent unseen electrodes.

    Pitch provides a consistency check and phase interval, not a forced 2x2 layout.
    Missing pads and perpendicular coordinates of 1D scans stay unresolved.
    """
    x = np.array([r["x_um"] for r in points])
    y = np.array([r["y_um"] for r in points])
    axes = [np.unique(x), np.unique(y)]
    varying = [i for i, a in enumerate(axes) if len(a) > 1]
    report = {"scan_min_um": [float(x.min()), float(y.min())],
              "scan_max_um": [float(x.max()), float(y.max())],
              "scan_midpoint_um": [float((x.min()+x.max())/2), float((y.min()+y.max())/2)],
              "varying_axes": ["xy"[i] for i in varying], "warnings": [],
              "geometry_model": "axis-aligned square electrode candidates; unobserved pads not filled"}
    if not varying:
        report["warnings"].append("A single point cannot locate electrodes.")
        return [], report
    shape = (len(axes[1]), len(axes[0]))
    if shape[0]*shape[1] != len(points) or len(set(zip(x, y))) != len(points):
        report["warnings"].append("Not a complete axis-aligned XY grid; supply pixel coordinates explicitly.")
        return [], report
    hit = np.full(shape, np.nan)
    count = np.zeros(shape, int)
    amp = np.full(shape+(4,), np.nan)
    for r in points:
        ix, iy = np.searchsorted(axes[0], r["x_um"]), np.searchsorted(axes[1], r["y_um"])
        hit[iy, ix] = r["hit_fraction"]
        count[iy, ix] = r["n_geometry"]
        amp[iy, ix] = [r[f"amplitude_c{c}_mv"] for c in range(1, 5)]
    measured = np.isfinite(hit) & (count >= min_count)
    absolute_dark = measured & (hit <= max_dark)
    # Partial illumination can leave a signal above threshold on an electrode. Treat a
    # narrow local amplitude depression as an additional CANDIDATE, not proof.
    response = np.nanmax(amp, axis=2)
    size = []
    for a in (1, 0):
        step = np.median(np.diff(axes[a])) if len(axes[a])>1 else np.inf
        size.append(2*int(np.ceil(pad/step))+1)
    local_max = ndimage.maximum_filter(np.nan_to_num(response, nan=0.), size=tuple(size), mode="nearest")
    relative_dark = measured & (local_max>0) & (response <= max_relative*local_max)
    dark = absolute_dark
    report["max_relative_amplitude"] = max_relative
    # Short above-threshold interruptions can be caused by isolated excursions
    # above threshold on an otherwise dark electrode. Bridge <=40% electrode width,
    # only on uniformly sampled axes; retain original hit rates in diagnostics.
    bridged = dark.copy()
    for a in varying:
        steps = np.diff(axes[a])
        if np.allclose(steps, steps[0], atol=1e-6, rtol=0):
            gap = int(np.floor(.4*pad/steps[0]))
            if gap:
                structure = np.ones((1, gap+1) if a == 0 else (gap+1, 1), bool)
                bridged |= ndimage.binary_closing(dark, structure=structure)
    dark = bridged & measured
    report["max_bridged_gap_um"] = .4*pad
    labels, nlabels = ndimage.label(dark)
    candidates = []
    def add_candidate(region, bounds, evidence):
        # A local bright ring is needed to distinguish a hole from a dead region.
        ring = ndimage.binary_dilation(region) & ~region
        finite_ring = hit[ring & np.isfinite(hit)]
        if not len(finite_ring) or float(np.median(finite_ring)) <= max_dark:
            return
        scores = np.nanmean(amp[ring], axis=0)
        order = np.argsort(-np.nan_to_num(scores, nan=-np.inf), kind="stable")
        row = dict(candidate_id=len(candidates)+1, n_dark_points=int(region.sum()), evidence=evidence,
                   n_absolute_dark_points=int(absolute_dark[region].sum()),
                   x_um=float(np.mean(bounds[0])), y_um=float(np.mean(bounds[1])),
                   x_low_um=bounds[0][0], x_high_um=bounds[0][1],
                   y_low_um=bounds[1][0], y_high_um=bounds[1][1],
                   channel_hint=int(order[0]+1),
                   channel_hint_ratio=float(scores[order[0]] / scores[order[1]]) if scores[order[1]] > 0 else np.nan,
                   status="observed_candidate")
        candidates.append(row)
    for label in range(1, nlabels+1):
        iy, ix = np.where(labels == label)
        bounds, complete = [], True
        for a, indices in enumerate((ix, iy)):
            if a not in varying:
                bounds.append((np.nan, np.nan))
                continue
            lo, hi, bounded = interval_from_samples(axes[a][indices], axes[a], pad)
            bounds.append((lo, hi))
            complete &= bounded and lo <= hi + 1e-8
        if complete:
            add_candidate(labels == label, bounds, "bounded_dark_block")
    # Secondary evidence stays separate so partial illumination cannot destroy
    # a bounded dark-block candidate. Minima give approximate centers, NOT the
    # hard 100-um geometric intervals used for fully dark blocks.
    if max_relative > 0:
        relative_labels, nrelative = ndimage.label(relative_dark)
        for label in range(1, nrelative+1):
            region = relative_labels == label
            indices = np.argwhere(region)
            iy, ix = indices[np.argmin(response[region])]
            indices_xy = (ix, iy)
            if any(indices_xy[a] in (0, len(axes[a])-1) for a in varying):
                continue
            # A broad charge-sharing valley or a monotonic envelope is not a
            # pad hole. Require a recovery on BOTH sides along every scan axis.
            narrow = True
            for a in varying:
                step = float(np.median(np.diff(axes[a])))
                reach = max(1, int(np.ceil(pad/step)))
                j = indices_xy[a]
                sides = []
                for k in (max(0, j-reach), min(len(axes[a])-1, j+reach)):
                    sides.append(response[iy, k] if a == 0 else response[k, ix])
                narrow &= all(v > 0 and response[iy, ix] <= max_relative*v for v in sides)
                extent = np.ptp(axes[a][indices[:, 1-a]])
                narrow &= extent <= pad+2*step
            if not narrow:
                continue
            centers = [axes[a][indices_xy[a]] if a in varying else np.nan for a in range(2)]
            if any(all(abs(c[f"{'xy'[a]}_um"]-centers[a]) <= pad for a in varying) for c in candidates):
                continue
            bounds = []
            for a in range(2):
                if a not in varying:
                    bounds.append((np.nan, np.nan))
                    continue
                j = indices_xy[a]
                # Partial illumination can shift the minimum inside the pad.
                # Deliberately use a broad approximate interval, not a claim
                # of sub-step electrode localization.
                half = pad/2+max(axes[a][j]-axes[a][j-1], axes[a][j+1]-axes[a][j])/2
                bounds.append((float(axes[a][j]-half), float(axes[a][j]+half)))
            add_candidate(region, bounds, "local_amplitude_minimum_approximate")
    report["lattice_phase_intervals"] = {}
    for a in varying:
        axis = "xy"[a]
        if not candidates:
            continue
        reference = candidates[0][f"{axis}_um"]
        intervals = []
        for c in candidates:
            n = round((c[f"{axis}_um"]-reference)/pitch)
            intervals.append((c[f"{axis}_low_um"]-n*pitch, c[f"{axis}_high_um"]-n*pitch))
        low, high = max(i[0] for i in intervals), min(i[1] for i in intervals)
        consistent = bool(low <= high + 1e-8)
        report["lattice_phase_intervals"][axis] = dict(low_um=float(low), high_um=float(high), consistent=consistent)
        if not consistent:
            report["warnings"].append(f"{axis.upper()} candidates are incompatible with pitch {pitch:g} um; inspect geometry/rotation.")
    if len(varying) == 1:
        report["warnings"].append("The coordinate perpendicular to a 1D scan is not determined by this run.")
    if not candidates:
        report["warnings"].append("No bounded electrode holes identified; no centers inferred from scan midpoint or stage zero.")
    if any(len(axes[a])>1 and np.max(np.diff(axes[a])) >= pad for a in varying):
        report["warnings"].append("Scan step >= electrode width: electrodes can be missed. Candidates are incomplete.")
    report["warnings"].append("Candidate intervals describe sampling bounds only; spot size, partial illumination and threshold shifts are additional uncertainties.")
    if max_relative > 0:
        report["warnings"].append("Local amplitude minima give approximate centers and broad intervals only; they are not rigorous bounds on electrode centers.")
    report["warnings"].append("Channel hints use surrounding amplitudes and require inspection; no automatic channel assignment or position calibration.")
    return candidates, report


def load_pixels(path, varying_axes):
    with path.open() as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != 4 or sorted(int(r["channel"]) for r in rows) != [1, 2, 3, 4]:
        raise ValueError("Pixel CSV must contain each readout channel 1..4 exactly once (arbitrary layout).")
    rows.sort(key=lambda r: int(r["channel"]))
    xy = np.array([[float(r[k]) if r.get(k, "").strip() else np.nan
                    for k in ("x_um", "y_um")] for r in rows])
    for a, axis in enumerate("xy"):
        if not (np.isfinite(xy[:, a]).all() or np.isnan(xy[:, a]).all()):
            raise ValueError(f"{axis}: specify all channel coordinates or leave the entire axis blank")
        if axis in varying_axes and not np.isfinite(xy[:, a]).all():
            raise ValueError(f"Scanned axis {axis} requires pixel coordinates")
    if not np.isfinite(xy).any():
        raise ValueError("No pixel coordinates specified")
    known = np.isfinite(xy).all(axis=0)
    if len(np.unique(xy[:, known], axis=0)) != len(xy):
        if known.all():
            raise ValueError("Distinct readout pixels must have distinct center coordinates")
        # Projection coincidences are legitimate for a multi-row/column sensor.
    return xy


def reconstruct(batch, pixels, min_amplitude, min_snr):
    amp, noise, charge = [batch[k] for k in ("amplitude_mv", "noise_mv", "charge_mv_ns")]
    active_channels = np.isfinite(pixels).any(axis=1)
    # A nonfinite amplitude makes its rank unknowable, even for the top-two method.
    finite_rank = np.isfinite(amp[:, active_channels]).all(axis=1)
    rank_values = np.where(active_channels, np.nan_to_num(amp, nan=-np.inf), -np.inf)
    ranks = np.argsort(-rank_values, axis=1, kind="stable")
    leader = ranks[:, 0]
    index = np.arange(len(amp))
    peak, nse = amp[index, leader], noise[index, leader]
    strong = np.ones(len(amp), dtype=bool)
    if min_amplitude > 0:
        strong &= peak >= min_amplitude
    if min_snr > 0:
        strong &= np.isfinite(nse) & (peak >= min_snr*nse)
    results = []
    for n, kind in METHODS:
        selected = ranks[:, :n]
        a = np.take_along_axis(amp, selected, axis=1)
        status = np.take_along_axis(batch["status"], selected, axis=1)
        qs = np.take_along_axis(batch["charge_status"], selected, axis=1)
        weights = a if kind == "A" else a*a if kind == "A2" else np.take_along_axis(charge, selected, axis=1)
        reason = np.full(len(amp), "ok", dtype="U40")
        # Deterministic first failure; zero/noisy weak channels do not get an S/N cut.
        checks = [(np.full(len(amp), n > int(active_channels.sum())), "insufficient_readout_channels"),
                  (~finite_rank, "invalid_amplitude_rank"), (~strong, "low_leading_signal"),
                  ((status != "ok").any(axis=1), "selected_channel_quality"),
                  ((a < 0).any(axis=1), "negative_selected_amplitude")]
        if kind == "Q":
            checks.append((~np.isin(qs, ["ok", "below_threshold"]).all(axis=1), "selected_charge_failure"))
        total = weights.sum(axis=1)
        checks.append((~np.isfinite(weights).all(axis=1) | (weights < 0).any(axis=1) |
                       ~np.isfinite(total) | (total <= 0), "invalid_weight_sum"))
        for failed, why in checks:
            reason[(reason == "ok") & failed] = why
        valid = reason == "ok"
        reco = np.full((len(amp), 2), np.nan)
        for axis in range(2):
            if np.isfinite(pixels[active_channels, axis]).all():
                reco[valid, axis] = (weights[valid]*pixels[selected[valid], axis]).sum(axis=1)/total[valid]
        results.append(dict(n=n, weight=kind, selected=selected+1, weights=weights, valid=valid,
                            reason=reason, reco=reco, active=(weights > 0).sum(axis=1)))
    return results


def residual_stats(values):
    values = values[np.isfinite(values)]
    return dict(bias_um=float(np.mean(values)) if len(values) else np.nan,
                stddev_um=float(np.std(values, ddof=1)) if len(values)>1 else np.nan,
                rms_um=float(np.sqrt(np.mean(values**2))) if len(values) else np.nan)


def evaluate(features, pixels, args, output):
    summaries = []
    shot_file = (output/"reconstruction.csv").open("w", newline="")
    writer = csv.writer(shot_file)
    writer.writerow(["event_number", "segment_number", "n_pixels", "weight", "selected_channels",
                     "weights", "n_positive_weights", "valid", "reason", "common_valid", "x_dut_um", "y_dut_um",
                     "residual_x_um", "residual_y_um"])
    failures = []
    for batch in point_batches(features):
        results = reconstruct(batch, pixels, args.min_amplitude_mv, args.min_snr)
        common = np.logical_and.reduce([r["valid"] for r in results])
        for r in results:
            residual = r["reco"]-batch["position"][:2]
            for population, mask in (("method_valid", r["valid"]), ("common_9", common)):
                count = int(mask.sum())
                row = dict(event_number=batch["event_number"], x_um=batch["position"][0],
                           y_um=batch["position"][1], z_um=batch["position"][2],
                           n_pixels=r["n"], weight=r["weight"], population=population,
                           n_requested=len(mask), n_valid=count, valid_fraction=float(mask.mean()),
                           map_valid=int(count >= args.min_valid),
                           mean_positive_weights=float(r["active"][mask].mean()) if count else np.nan)
                for a, axis in enumerate("xy"):
                    row.update({f"{axis}_{k}": v for k, v in residual_stats(residual[mask, a]).items()})
                summaries.append(row)
            reasons, counts = np.unique(r["reason"], return_counts=True)
            failures.extend(dict(event_number=batch["event_number"], n_pixels=r["n"], weight=r["weight"],
                                 reason=str(why), count=int(count)) for why, count in zip(reasons, counts))
            for i, segment in enumerate(batch["segments"]):
                numbers = [*r["reco"][i], *residual[i]]
                writer.writerow([batch["event_number"], segment, r["n"], r["weight"],
                                 ";".join(map(str, r["selected"][i])),
                                 ";".join(format(v, ".17g") if np.isfinite(v) else "nan" for v in r["weights"][i]),
                                 r["active"][i], int(r["valid"][i]), r["reason"][i], int(common[i]),
                                 *[format(v, ".17g") if np.isfinite(v) else "" for v in numbers]])
    shot_file.close()
    write_csv(output/"position_summary.csv", summaries)
    write_csv(output/"failure_counts.csv", failures)
    return summaries


def read_position_scatter_data(points, summaries, reconstruction):
    """Read compact event arrays once for individual and overlaid 1D scatter plots."""
    varying = [axis for axis in "xy" if np.ptp([p[f"{axis}_um"] for p in points]) > 0]
    if len(varying) != 1 or not summaries:
        return None
    axis = varying[0]
    stage = {int(p["event_number"]): float(p[f"{axis}_um"]) for p in points}
    populations = ("method_valid", "common_9")
    eligible = {population: {(int(r["event_number"]), int(r["n_pixels"]), r["weight"])
                             for r in summaries if r["population"] == population and int(r["map_valid"])}
                for population in populations}
    totals = {}
    for row in summaries:
        key = (row["population"], int(row["n_pixels"]), row["weight"])
        requested, successful = totals.get(key, (0, 0))
        totals[key] = (requested + int(row["n_requested"]), successful + int(row["n_valid"]))
    # Compact numeric arrays keep memory bounded for millions of reconstructed events.
    data = {method: (array("d"), array("d"), array("b"), array("b")) for method in METHODS}
    low, high = min(stage.values()), max(stage.values())
    with Path(reconstruction).open(newline="") as stream:
        for row in csv.DictReader(stream):
            if row["valid"] != "1" or not row[f"{axis}_dut_um"]:
                continue
            event, n, weight = int(row["event_number"]), int(row["n_pixels"]), row["weight"]
            key = (event, n, weight)
            method_ok = key in eligible["method_valid"]
            common_ok = row["common_valid"] == "1" and key in eligible["common_9"]
            value = float(row[f"{axis}_dut_um"])
            if not (method_ok or common_ok) or not np.isfinite(value):
                continue
            x, y, method_mask, common_mask = data[n, weight]
            x.append(stage[event]); y.append(value)
            method_mask.append(method_ok); common_mask.append(common_ok)
            low, high = min(low, value), max(high, value)
    margin = .03 * max(high-low, 1.)
    limits = (low-margin, high+margin)
    return axis, data, limits, totals


def plot_position_scatter(points, summaries, reconstruction, output, electrode_bands=(), scatter_data=None):
    """Plot individual reconstructed positions against stage coordinates for 1D scans."""
    if scatter_data is None:
        scatter_data = read_position_scatter_data(points, summaries, reconstruction)
    if scatter_data is None:
        return []
    axis, data, limits, totals = scatter_data
    populations = ("method_valid", "common_9")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    figures = []
    for population_index, population in enumerate(populations):
        fig, axes = plt.subplots(3, 3, figsize=(14, 12), constrained_layout=True)
        counts = []
        for ax, method in zip(axes.flat, METHODS):
            x, y, *masks = data[method]
            mask = np.asarray(masks[population_index], dtype=bool)
            ax.scatter(np.asarray(x)[mask], np.asarray(y)[mask], s=1, alpha=.12,
                       linewidths=0, rasterized=True)
            ax.plot(limits, limits, "k--", linewidth=1, label="reconstructed = stage")
            ax.set_xlim(limits); ax.set_ylim(limits)
            ax.set_aspect("equal", adjustable="box")
            ax.set_xlabel(f"Stage {axis.upper()} [um]")
            ax.set_ylabel(f"Reconstructed {axis.upper()} [um]")
            ax.set_title(f"{method[0]} pixels / {method[1]}")
            draw_electrode_bands(ax, electrode_bands, axis)
            count = int(mask.sum())
            requested, successful = totals[population, *method]
            label = f"N = {count:,}"
            if population == "method_valid":
                label = f"N = {successful:,} / {requested:,}\n(successful / total events)"
                if count != successful:
                    label += f"\nPlotted: {count:,}"
            ax.text(.03, .97, label, transform=ax.transAxes, va="top",
                    fontsize=9 if population == "method_valid" else 10)
            counts.append(dict(n_pixels=method[0], weight=method[1], n_events=count,
                               n_requested=requested, n_successful=successful))
        axes.flat[0].legend(loc="lower right", fontsize=8)
        electrode_band_legend(fig, electrode_bands)
        fig.suptitle(f"Reconstructed {axis.upper()} vs stage {axis.upper()} / {population}; each point = one event")
        filename = f"{population}_{axis}_reconstruction_scatter.png"
        fig.savefig(output/filename, dpi=130); plt.close(fig)
        figures.append(dict(file=filename, axis=axis, population=population,
                            x_limits_um=limits, y_limits_um=limits, panels=counts))
    return figures


def plot_common_scatter_overlays(points, summaries, reconstruction, output, electrode_bands=(), scatter_data=None):
    """Overlay individual common_9 event positions by weight and channel count."""
    if scatter_data is None:
        scatter_data = read_position_scatter_data(points, summaries, reconstruction)
    if scatter_data is None:
        return []
    axis, data, limits, totals = scatter_data
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    labels = {"A": "Voltage", "A2": r"Voltage$^2$", "Q": "Charge"}
    weights = ("A", "A2", "Q")
    colors = ("#0072B2", "#D55E00", "#009E73")
    figures = []
    for layout in ("weights", "channels"):
        fig, axes = plt.subplots(1, 3, figsize=(18, 6.8), constrained_layout=True)
        panels = []
        for index, ax in enumerate(axes):
            methods = [(index+2, w) for w in weights] if layout == "weights" else [(n, weights[index]) for n in (2, 3, 4)]
            series = []
            for method, color, marker in zip(methods, colors, ("o", "s", "^")):
                x, y, method_mask, common_mask = data[method]
                mask = np.asarray(common_mask, dtype=bool)
                label = labels[method[1]] if layout == "weights" else f"{method[0]} channels"
                ax.scatter(np.asarray(x)[mask], np.asarray(y)[mask], color=color, marker=marker,
                           s=1.2, alpha=.06, linewidths=0, rasterized=True, label=label)
                requested, successful = totals["common_9", *method]
                series.append(dict(n_pixels=method[0], weight=method[1], n_events=int(mask.sum()),
                                   n_requested=requested, n_successful=successful))
            ax.plot(limits, limits, "k--", linewidth=1, label="reconstructed = stage")
            ax.set_xlim(limits); ax.set_ylim(limits)
            ax.set_aspect("equal", adjustable="box")
            ax.set_xlabel(f"Stage {axis.upper()} [um]")
            ax.set_ylabel(f"Reconstructed {axis.upper()} [um]")
            title = f"{index+2} channels" if layout == "weights" else labels[weights[index]]
            ax.set_title(title)
            draw_electrode_bands(ax, electrode_bands, axis)
            counts = {s["n_events"] for s in series}
            legend = ax.legend(loc="upper left", fontsize=9,
                               title=f"N = {next(iter(counts)):,} per series" if len(counts) == 1 else None,
                               title_fontsize=9)
            for handle in legend.legend_handles:
                handle.set_alpha(1.)
                if hasattr(handle, "set_sizes"):
                    handle.set_sizes([18])
            panels.append(dict(title=title, series=series))
        comparison = "weights at fixed channel count" if layout == "weights" else "channel counts at fixed weighting"
        fig.suptitle(f"common_9 reconstructed {axis.upper()} vs stage {axis.upper()}: compare {comparison}")
        electrode_band_legend(fig, electrode_bands)
        filename = f"common_9_{axis}_reconstruction_scatter_overlay_{layout}.png"
        fig.savefig(output/filename, dpi=150); plt.close(fig)
        figures.append(dict(file=filename, axis=axis, layout=layout, x_limits_um=list(limits),
                            y_limits_um=list(limits), electrode_bands=bool(electrode_bands), panels=panels))
    (output/"common_9_scatter_overlays.json").write_text(json.dumps(dict(
        definition="Stage coordinate vs individual reconstructed coordinate on common_9 events; no residual subtraction or subsampling",
        selection="Same common_9 population and min_valid mask as the existing reconstruction scatter plots",
        electrode_regions=list(electrode_bands),
        plot_source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(), figures=figures), indent=2)+"\n")
    return figures


def plot_common_resolution_overlays(points, summaries, output, electrode_bands=()):
    """Compare common_9 resolution and bias by weight and channel count in 1D."""
    varying = [axis for axis in "xy" if np.ptp([p[f"{axis}_um"] for p in points]) > 0]
    if len(varying) != 1 or not summaries:
        return []
    axis = varying[0]
    curves = {}
    for n, weight in METHODS:
        rows = sorted((r for r in summaries if r["population"] == "common_9" and
                       int(r["n_pixels"]) == n and r["weight"] == weight),
                      key=lambda r: r[f"{axis}_um"])
        position = np.array([r[f"{axis}_um"] for r in rows])
        for metric in ("stddev", "bias"):
            values = np.array([r[f"{axis}_{metric}_um"] if int(r["map_valid"]) else np.nan for r in rows])
            curves[metric, n, weight] = (position, values)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    labels = {"A": "Voltage", "A2": r"Voltage$^2$", "Q": "Charge"}
    weights = ("A", "A2", "Q")
    styles = (("#0072B2", "-", "o"), ("#D55E00", "--", "s"), ("#009E73", "-.", "^"))
    xmin, xmax = min(p[f"{axis}_um"] for p in points), max(p[f"{axis}_um"] for p in points)
    margin = .03*(xmax-xmin)
    figures = []
    for metric in ("stddev", "bias"):
        y_limits = (0., 100.)
        if metric == "bias":
            finite = np.concatenate([curves[metric, n, w][1] for n, w in METHODS])
            finite = finite[np.isfinite(finite)]
            low = min(0., float(finite.min())) if len(finite) else -1.
            high = max(0., float(finite.max())) if len(finite) else 1.
            padding = .05*max(high-low, 1.)
            y_limits = (low-padding, high+padding)
        for layout in ("weights", "channels"):
            fig, axes = plt.subplots(1, 3, figsize=(18, 5.2), sharex=True, sharey=True,
                                     constrained_layout=True)
            panels = []
            for index, ax in enumerate(axes):
                n = index+2
                weight = weights[index]
                methods = [(n, w) for w in weights] if layout == "weights" else [(c, weight) for c in (2, 3, 4)]
                series = []
                for method, (color, linestyle, marker) in zip(methods, styles):
                    position, values = curves[metric, *method]
                    label = labels[method[1]] if layout == "weights" else f"{method[0]} channels"
                    ax.plot(position, values, color=color, linestyle=linestyle, marker=marker,
                            markersize=2.5, linewidth=1.2, alpha=.9, label=label)
                    series.append(dict(n_pixels=method[0], weight=method[1],
                                       n_plotted_positions=int(np.isfinite(values).sum())))
                title = f"{n} channels" if layout == "weights" else labels[weight]
                ax.set_title(title)
                ax.set_xlabel(f"Stage {axis.upper()} [um]")
                ax.set_xlim(xmin-margin, xmax+margin)
                ax.set_ylim(*y_limits)
                draw_electrode_bands(ax, electrode_bands, axis)
                if metric == "bias":
                    ax.axhline(0., color="#444444", linestyle=":", linewidth=1.)
                ax.legend(loc="upper right")
                ax.grid(alpha=.2)
                panels.append(dict(title=title, series=series))
            axes[0].set_ylabel(rf"Position resolution $\sigma_{axis.upper()}$ [um]" if metric == "stddev" else
                               f"Bias: reconstructed - stage {axis.upper()} [um]")
            comparison = "weights at fixed channel count" if layout == "weights" else "channel counts at fixed weighting"
            fig.suptitle(f"common_9 {metric}: compare {comparison}")
            electrode_band_legend(fig, electrode_bands)
            filename = f"common_9_{axis}_{metric}_overlay_{layout}.png"
            fig.savefig(output/filename, dpi=150); plt.close(fig)
            figures.append(dict(file=filename, axis=axis, metric=metric, layout=layout,
                                y_limits_um=list(y_limits), electrode_bands=bool(electrode_bands), panels=panels))
    (output/"common_9_overlays.json").write_text(json.dumps(dict(
        definition=dict(stddev="Position-wise sample standard deviation of DUT-stage residuals on common_9 events",
                        bias="Position-wise mean of DUT-stage residuals on common_9 events"),
        selection="Same common_9 population and min_valid mask as the existing standard-deviation and bias plots",
        electrode_regions=list(electrode_bands),
        plot_source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        figures=figures), indent=2)+"\n")
    return figures


def plots(points, candidates, summaries, output, electrode_bands=None, pad_size_um=100.):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    varying = [axis for axis in "xy" if np.ptp([p[f"{axis}_um"] for p in points]) > 0]
    if electrode_bands is None:
        electrode_bands = []
        if len(varying) == 1:
            axis = varying[0]
            electrode_bands = [dict(axis=axis.upper(), center_um=c[f"{axis}_um"], width_um=pad_size_um,
                                    role="candidate", channel=0, label="Candidate") for c in candidates
                               if np.isfinite(c[f"{axis}_um"])]

    def panel(ax, rows, values, title, limits=None, nonnegative=False, fixed_ylim=None):
        x = np.array([r["x_um"] for r in rows])
        y = np.array([r["y_um"] for r in rows])
        if np.ptp(x)>0 and np.ptp(y)>0:
            centers_x, centers_y = np.unique(x), np.unique(y)
            def edges(centers):
                return np.r_[centers[0]-(centers[1]-centers[0])/2,
                             (centers[:-1]+centers[1:])/2,
                             centers[-1]+(centers[-1]-centers[-2])/2]
            grid = np.full((len(centers_y), len(centers_x)), np.nan)
            grid[np.searchsorted(centers_y, y), np.searchsorted(centers_x, x)] = values
            cmap = plt.get_cmap("viridis").copy()
            cmap.set_bad("#d9d9d9")
            mesh = ax.pcolormesh(edges(centers_x), edges(centers_y),
                                 np.ma.masked_invalid(grid), cmap=cmap, shading="flat",
                                 edgecolors="none", linewidth=0, antialiased=False,
                                 vmin=limits[0] if limits else None, vmax=limits[1] if limits else None)
            if np.isfinite(values).any():
                plt.colorbar(mesh, ax=ax)
            ax.set_aspect("equal", adjustable="box")
            ax.set_xlabel("stage X [um]"); ax.set_ylabel("stage Y [um]")
            from xy_support import draw_regions
            draw_regions(ax, candidates)
        else:
            axis = "x" if np.ptp(x)>0 else "y"
            position = x if axis == "x" else y
            order = np.argsort(position)
            ax.plot(position[order], np.asarray(values)[order], ".-")
            if limits and limits[0] < limits[1]:
                margin = .05*(limits[1]-limits[0])
                ax.set_ylim(limits[0]-margin, limits[1]+margin)
            if nonnegative:
                if limits == (0., 1.):
                    ax.set_ylim(0., 1.)
                else:
                    ax.set_ylim(bottom=0.)
            ax.set_xlabel(f"stage {axis.upper()} [um]")
            if fixed_ylim is not None:
                ax.set_ylim(*fixed_ylim)
            draw_electrode_bands(ax, electrode_bands, axis)
        ax.set_title(title)

    fig, axes = plt.subplots(2, 3, figsize=(15, 9), constrained_layout=True)
    for ax, key, title in zip(axes.flat,
                             [f"amplitude_c{c}_mv" for c in range(1, 5)]+["hit_fraction", "clipped_fraction"],
                             [f"C{c} median Voltage [mV]" for c in range(1, 5)]+["hit fraction", "clipped fraction"]):
        panel(ax, points, [r[key] for r in points], title,
              limits=(0., 1.) if key.endswith("fraction") else None, nonnegative=True)
        for c in candidates:
            if np.isfinite([c["x_um"], c["y_um"]]).all():
                ax.add_patch(Rectangle((c["x_low_um"], c["y_low_um"]),
                                       c["x_high_um"]-c["x_low_um"], c["y_high_um"]-c["y_low_um"],
                                       fill=False, edgecolor="red", linewidth=2))
                ax.text(c["x_um"], c["y_um"], str(c["candidate_id"]), color="red")
                ax.plot(c["x_um"], c["y_um"], "rx")
    electrode_band_legend(fig, electrode_bands)
    fig.suptitle("Geometry diagnostics: colored bands = electrode regions" if len(varying) == 1 else
                 "Geometry diagnostics: red = electrode CENTER sampling bounds (candidates)")
    fig.savefig(output/"geometry_check.png", dpi=150); plt.close(fig)
    if not summaries:
        return
    for population in ("method_valid", "common_9"):
        for metric in ("x_bias_um", "y_bias_um", "x_stddev_um", "y_stddev_um", "x_rms_um", "y_rms_um", "valid_fraction", "n_valid"):
            fig, axes = plt.subplots(3, 3, figsize=(14, 11), constrained_layout=True)
            finite = [r[metric] for r in summaries if r["population"] == population and
                      (metric == "valid_fraction" or r["map_valid"]) and np.isfinite(r[metric])]
            limits = (min(finite), max(finite)) if finite else None
            if metric == "valid_fraction":
                limits = (0., 1.)
            for ax, (n, w) in zip(axes.flat, METHODS):
                rows = [r for r in summaries if r["population"] == population and r["n_pixels"] == n and r["weight"] == w]
                vals = [r[metric] if metric == "valid_fraction" or r["map_valid"] else np.nan for r in rows]
                panel(ax, rows, vals, f"{n} pixels / {w}", limits,
                      nonnegative=not metric.endswith("bias_um"),
                      fixed_ylim=(0., 100.) if metric.endswith("stddev_um") else None)
            electrode_band_legend(fig, electrode_bands)
            fig.suptitle(f"{metric} / {population}; stage coordinates unchanged")
            fig.savefig(output/f"{population}_{metric}.png", dpi=130); plt.close(fig)
    scatter_data = read_position_scatter_data(points, summaries, output/"reconstruction.csv")
    scatter = plot_position_scatter(points, summaries, output/"reconstruction.csv", output, electrode_bands, scatter_data)
    if scatter:
        (output/"reconstruction_scatter.json").write_text(json.dumps(dict(
            definition="Stage coordinate vs individual reconstructed coordinate; no residual or offset subtraction",
            selection="Valid events at positions passing min_valid, separately for method_valid and common_9",
            figures=scatter), indent=2)+"\n")
    plot_common_scatter_overlays(points, summaries, output/"reconstruction.csv", output, electrode_bands, scatter_data)
    plot_common_resolution_overlays(points, summaries, output, electrode_bands)
    if len(varying) == 2:
        from xy_support import position_outputs
        position_outputs(points, candidates, summaries, output/"reconstruction.csv", output)
    (output/"plot_conditions.json").write_text(json.dumps(dict(
        electrode_bands=electrode_bands, stddev_y_limits_um=[0., 100.],
        electrode_width_definition="Electrode region centered on the observed candidate, not the center uncertainty interval",
        plot_source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()), indent=2)+"\n")


def fingerprint():
    paths = list(HERE.glob("*.py"))+list(HERE.glob("*.cpp"))+list(HERE.glob("*.h"))
    paths += [PROFILE_PATH, PROJECT/"tools/analysis_quality.py"]
    paths += list((PROJECT/"src").glob("*.cpp"))+list((PROJECT/"include").glob("*.h"))
    return {str(p.relative_to(PROJECT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(paths)}


def main():
    quality = load_quality()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="waveform ROOT file")
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--png-only", action="store_true",
                        help="Save only PNGs with embedded conditions/descriptions; remove temporary intermediates")
    parser.add_argument("--pixels", type=Path, help="CSV: channel,x_um,y_um in STAGE coordinates; omit for geometry inspection only")
    parser.add_argument("--auto-pixels", action="store_true", help="Detect XY electrodes and assign readout channels anew for this run; no stored Run coordinates")
    parser.add_argument("--readout-channels", default="1,2,3,4", help="Channels to locate with --auto-pixels (default 1,2,3,4)")
    parser.add_argument("--segments", help="inclusive selection, e.g. 0:99; default all")
    parser.add_argument("--events", help="inclusive event selection, e.g. 0,10:20")
    parser.add_argument("--threshold-mv", type=float, default=quality["charge_threshold_mv"],
                        help="Charge integration threshold in mV (default: shared charge_threshold_mv)")
    parser.add_argument("--baseline-window-ns", default=":".join(map(str, quality["baseline_window_ns"])))
    parser.add_argument("--signal-window-ns", default=":".join(map(str, quality["signal_window_ns"])))
    parser.add_argument("--min-amplitude-mv", type=float, default=quality["min_amplitude_mv"],
                        help="Leading Voltage selection threshold in mV (0 disables; default: shared quality profile)")
    parser.add_argument("--min-snr", type=float, default=quality["min_snr"], help="Leading S/N cut; 0 disables")
    parser.add_argument("--min-valid", type=int, default=quality["min_valid"])
    parser.add_argument("--pad-size-um", type=float, default=100.)
    parser.add_argument("--pitch-um", type=float, default=500.)
    parser.add_argument("--max-dark-hit-fraction", type=float, default=.1)
    parser.add_argument("--max-relative-amplitude", type=float, default=None,
                        help="local suppression candidates: default 0.6 with --auto-pixels, otherwise 0; explicit 0 disables")
    args = parser.parse_args()
    if args.auto_pixels and args.pixels:
        parser.error("--auto-pixels and --pixels are mutually exclusive")
    try:
        readouts = [int(ch) for ch in args.readout_channels.split(",")]
        if not readouts or len(set(readouts)) != len(readouts) or any(ch not in range(1, 5) for ch in readouts):
            raise ValueError()
    except ValueError:
        parser.error("--readout-channels requires distinct channels in 1..4")
    if args.max_relative_amplitude is None:
        args.max_relative_amplitude = .6 if args.auto_pixels else 0.
    if args.auto_pixels and (args.pad_size_um != 100. or args.pitch_um != 500.):
        parser.error("Automatic geometry requires 100 um squares on 500 um pitch")
    for k in ("min_amplitude_mv", "min_snr"):
        if not math.isfinite(getattr(args, k)) or getattr(args, k) < 0:
            parser.error(f"{k} must be finite and nonnegative (0 disables this cut)")
    for k in ("threshold_mv", "pad_size_um", "pitch_um"):
        if not math.isfinite(getattr(args, k)) or getattr(args, k) <= 0:
            parser.error(f"{k} must be finite and positive")
    if args.min_valid < 2 or not 0 <= args.max_dark_hit_fraction < 1 or not 0 <= args.max_relative_amplitude < 1:
        parser.error("min-valid must be >=2; dark hit fraction and relative amplitude must be in [0,1)")
    if not args.input.is_file():
        parser.error("Input ROOT file not found")
    output = args.output_dir.absolute()
    if output.exists():
        parser.error(f"Output already exists: {output}")
    output.parent.mkdir(parents=True, exist_ok=True)
    source_snapshot = fingerprint()
    extractor_snapshot = hashlib.sha256((PROJECT/"build/extract_position_features").read_bytes()).hexdigest()
    # A failed run retains a clearly marked partial directory for diagnosis.
    temporary = tempfile.TemporaryDirectory(prefix="position_png_") if args.png_only else None
    work = Path(temporary.name) if temporary else Path(tempfile.mkdtemp(prefix=f".{output.name}.partial_", dir=output.parent))
    command = [str(PROJECT/"build/extract_position_features"), str(args.input.absolute()), str(work/"features")]
    for name in ("threshold_mv", "baseline_window_ns", "signal_window_ns", "events", "segments"):
        value = getattr(args, name)
        if value is not None:
            command += ["--"+name.replace("_", "-"), str(value)]
    with (work/"extraction.log").open("w") as log:
        subprocess.run(command, check=True, stdout=log, stderr=subprocess.STDOUT)
    extraction = json.loads((work/"features/extraction.json").read_text())
    if extraction.get("quality_profile") != quality:
        raise ValueError("Extractor quality profile is stale; run make check-position-resolution")
    features = work/"features/features.csv"
    points = summarize_points(features, quality["min_amplitude_mv"], quality["min_snr"])
    if not points:
        raise ValueError("No measurement points extracted; see extraction.log")
    write_csv(work/"point_features.csv", points)
    candidates, geometry = electrode_candidates(points, args.pad_size_um, args.pitch_um,
                                                args.max_dark_hit_fraction, args.min_valid, args.max_relative_amplitude)
    pixels = None
    if args.auto_pixels:
        from xy_support import detect_readouts
        pixels = detect_readouts(points, candidates, geometry, readouts, args.pad_size_um, args.pitch_um,
                                 min_response=args.min_amplitude_mv)
        bands = []
    else:
        bands = load_electrode_bands(args.input.stem)
        classify_electrode_candidates(candidates, bands)
    fields = ["candidate_id", "n_dark_points", "n_absolute_dark_points", "evidence", "x_um", "y_um", "x_low_um", "x_high_um",
              "y_low_um", "y_high_um", "channel_hint", "channel_hint_ratio", "status",
              "electrode_role", "readout_channel", "electrode_label"]
    write_csv(work/"electrode_candidates.csv", candidates, fields)
    (work/"geometry.json").write_text(json.dumps(geometry, indent=2, allow_nan=False)+"\n")
    write_csv(work/"pixels_template.csv", [dict(channel=c, x_um="", y_um="") for c in range(1, 5)])
    summaries = []
    if args.pixels:
        pixels = load_pixels(args.pixels, geometry["varying_axes"])
        (work/"pixels_used.csv").write_bytes(args.pixels.read_bytes())
        summaries = evaluate(features, pixels, args, work)
    elif pixels is not None:
        write_csv(work/"pixels_used.csv", [dict(channel=c+1, x_um=p[0], y_um=p[1]) for c, p in enumerate(pixels)])
        summaries = evaluate(features, pixels, args, work)
    plots(points, candidates, summaries, work, bands or None, args.pad_size_um)
    if bands:
        write_csv(work/"electrode_bands.csv", bands)
    conditions = dict(quality_profile=quality, quality_profile_path="config/analysis_quality.json",
                      geometry_hit_amplitude_mv=quality["min_amplitude_mv"],
                      geometry_hit_min_snr=quality["min_snr"],
                      analysis="pixel_position_check", status="evaluated" if summaries else "geometry_only",
                      options={k: str(v.absolute()) if isinstance(v, Path) else v for k, v in vars(args).items()},
                      extraction=json.loads((work/"features/extraction.json").read_text()),
                      source_sha256=source_snapshot,
                      extractor_sha256=extractor_snapshot,
                      position_reference="Unmodified stage coordinates; no offset fitted to residuals",
                      charge_definition="PROVISIONAL: sample sum of excess above threshold with fractional linear boundaries + threshold*(right-left); no baseline extrapolation",
                      below_threshold="Q=0, not a failed channel; record positive-weight count",
                      ranking="Per-shot baseline-subtracted amplitude descending; exact ties: lower channel number",
                      geometry="Run-local electrode detection and conservative channel assignment" if args.auto_pixels else "Electrode candidates only, no automatic acceptance or channel assignment",
                      automatic_assignment=geometry.get("automatic_assignment"),
                      electrode_bands=bands,
                      uncertainties="Widths include measurement fluctuations; no spot/stage deconvolution; geometry uncertainty not included in per-position stddev",
                      populations=["method_valid", "common_9"])
    (work/"conditions.json").write_text(json.dumps(conditions, indent=2, allow_nan=False)+"\n")
    from plot_descriptions import write_plot_descriptions
    descriptions = write_plot_descriptions(work)
    (work/"COMPLETE").write_text(conditions["status"]+"\n")
    if output.exists():
        raise FileExistsError(output)
    if args.png_only:
        from PIL import Image, PngImagePlugin
        stage = Path(tempfile.mkdtemp(prefix=f".{output.name}.partial_", dir=output.parent))
        try:
            for record in descriptions["plots"]:
                relative = Path(record["file"])
                if relative.suffix.lower() != ".png":
                    continue
                target = stage/relative
                target.parent.mkdir(parents=True, exist_ok=True)
                metadata = PngImagePlugin.PngInfo()
                metadata.add_itxt("conditions", json.dumps(conditions, ensure_ascii=False))
                metadata.add_itxt("plot_description", json.dumps(record, ensure_ascii=False))
                with Image.open(work/relative) as picture:
                    picture.save(target, pnginfo=metadata)
            stage.rename(output)
        except BaseException:
            shutil.rmtree(stage)
            raise
        finally:
            temporary.cleanup()
    else:
        work.rename(output)
    print(f"Saved {conditions['status']}: {output}")
    print(f"Electrode candidates: {len(candidates)}")
    for warning in geometry["warnings"]:
        print("Geometry: "+warning)


if __name__ == "__main__":
    if '--legacy-raw' in sys.argv:
        sys.argv.remove('--legacy-raw')
        main()
    else:
        from analyze_features import main as feature_main
        raise SystemExit(feature_main(default_analysis='position_resolution_check'))
