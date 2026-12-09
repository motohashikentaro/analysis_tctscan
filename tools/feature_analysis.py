"""Feature-only calculations. No ROOT waveform reads, result reads or event CSVs."""
from collections import Counter
import hashlib
import json

import numpy as np


def quality(data, condition, signal=True):
    """Channel-level calculation/acceptance reasons, separated from extraction."""
    height, noise = data["peak_height_mv"], data["noise_mv"]
    reason = np.full(height.shape, "ok", dtype="U40")
    tests = [(data["feature_status"] != 0, "invalid_feature"), (~np.isfinite(height), "nonfinite_height")]
    if condition["exclude_clipped"]:
        tests.append((data["clipped"], "clipped"))
    if condition["exclude_window_edge"]:
        tests.append((data["peak_at_window_edge"], "window_edge"))
    if signal:
        if condition["min_amplitude_mv"] > 0:
            tests.append((height < condition["min_amplitude_mv"], "low_amplitude"))
        if condition["min_snr"] > 0:
            # Preserve the existing positive, zero-noise convention; no division by zero.
            tests.append((~np.isfinite(noise) | (noise < 0) | (height < condition["min_snr"] * noise), "low_snr"))
    if condition["max_fit_chi2_ndf"] is not None:
        tests.append(((data["fit_status"] != 0) | ~np.isfinite(data["fit_chi2_ndf"]) |
                      (data["fit_chi2_ndf"] > condition["max_fit_chi2_ndf"]), "fit_quality"))
    for failed, why in tests:
        reason[(reason == "ok") & failed] = why
    return reason


def reconstruct(data, pixels, condition, recipe):
    """Same top-N centroid definitions as the old implementation; weak ch have no signal cut."""
    amplitude, charge = data["peak_height_mv"], data["charge_8mv_mv_ns"]
    active = np.isfinite(pixels).any(axis=1)
    rank = np.argsort(-np.where(active, np.nan_to_num(amplitude, nan=-np.inf), -np.inf), axis=1, kind="stable")
    finite_rank = np.isfinite(amplitude[:, active]).all(axis=1)
    leader = rank[:, 0]
    ix = np.arange(len(amplitude))
    signal_reason = quality(data, condition)[ix, leader]
    channel_reason = quality(data, condition, signal=False)
    results = []
    for n in recipe["channels"]:
        selected = rank[:, :n]
        heights = np.take_along_axis(amplitude, selected, axis=1)
        for weight in recipe["weights"]:
            values = heights if weight == "A" else heights**2 if weight == "A2" else np.take_along_axis(charge, selected, axis=1)
            reasons = np.full(len(amplitude), "ok", dtype="U40")
            tests = [(np.full(len(amplitude), n > int(active.sum())), "insufficient_readout_channels"),
                     (~finite_rank, "invalid_amplitude_rank"), (signal_reason != "ok", "low_leading_signal"),
                     ((np.take_along_axis(channel_reason, selected, axis=1) != "ok").any(axis=1), "selected_channel_quality"),
                     ((heights < 0).any(axis=1), "negative_selected_amplitude")]
            if weight == "Q":
                tests.append((~np.isin(np.take_along_axis(data["charge_status"], selected, axis=1), [0, 2]).all(axis=1), "selected_charge_failure"))
            total = values.sum(axis=1)
            tests.append((~np.isfinite(values).all(axis=1) | (values < 0).any(axis=1) | ~np.isfinite(total) | (total <= 0), "invalid_weight_sum"))
            for failed, why in tests:
                reasons[(reasons == "ok") & failed] = why
            valid = reasons == "ok"
            reco = np.full((len(amplitude), 2), np.nan)
            for axis in (0, 1):
                if np.isfinite(pixels[active, axis]).all():
                    reco[valid, axis] = (values[valid] * pixels[selected[valid], axis]).sum(axis=1) / total[valid]
            results.append(dict(name=f"n{n}_{weight}", n=n, weight=weight, valid=valid, reason=reasons, reco=reco))
    common = np.logical_and.reduce([r["valid"] for r in results])
    for r in results:
        r["common"] = common
    return results


def stats(values):
    values = np.asarray(values)
    values = values[np.isfinite(values)]
    n = len(values)
    return dict(n=n, mean=float(values.mean()) if n else None,
                stddev=float(values.std(ddof=1)) if n > 1 else None,
                stderr=float(values.std(ddof=1)/np.sqrt(n)) if n > 1 else None,
                rms=float(np.sqrt(np.mean(values**2))) if n else None,
                median=float(np.median(values)) if n else None,
                minimum=float(values.min()) if n else None, maximum=float(values.max()) if n else None)


def finite_mean(data):
    valid = (data["feature_status"] == 0) & np.isfinite(data["peak_height_mv"])
    count = valid.sum(axis=0)
    total = np.where(valid, data["peak_height_mv"], 0).sum(axis=0)
    mean = np.full(4, np.nan)
    np.divide(total, count, out=mean, where=count > 0)
    return mean, count


def calculate(data, conditions, pixels=None):
    mean, mean_count = finite_mean(data)
    leading = int(np.argmax(np.nan_to_num(mean, nan=-np.inf))) if np.isfinite(mean).any() else None
    reasons = quality(data, conditions["selection"])
    time_reasons = reasons.copy()
    bad = (data["cfd50_status"] != 0) | ~np.isfinite(data["cfd50_time_ns"])
    time_reasons[(time_reasons == "ok") & bad] = "invalid_cfd50"
    valid_time = time_reasons == "ok"
    return dict(mean=mean, mean_count=mean_count, leading=leading, time_valid=valid_time,
                time_reasons=time_reasons, quality_reasons=reasons,
                reco=reconstruct(data, pixels, conditions["selection"], conditions["reconstruction"]) if pixels is not None else [])


def summarize(reader, conditions, pixels, sample_ids=None, event_ids=None):
    records = []
    validation = dict(samples=0, events=0, time={f"C{i+1}": dict(valid=0, reasons=Counter()) for i in range(4)},
                      leading_time=dict(valid=0, reasons=Counter()), reconstruction={},
                      mean_policy="mean of finite per-event peak heights before analysis quality selection; ties choose lower ch",
                      selection_scope="CFD per channel; reconstruction amplitude/SNR on event leader only, weak selected channels retain weights",
                      partial_input=not reader.provenance["all_input_events"])
    digest = hashlib.sha256()
    time_digest = hashlib.sha256()
    mean_digest = hashlib.sha256()
    for data in reader.batches(sample_ids, event_ids):
        out = calculate(data, conditions, pixels)
        size = len(data["event_ids"])
        validation["samples"] += 1
        validation["events"] += size
        record = dict(sample_id=data["sample_id"], position=data["position"].tolist(), requested=size,
                      mean=out["mean"].tolist(), mean_count=out["mean_count"].tolist(), leading=out["leading"], time=[], reco=[], ranges={})
        for key, field in (("height", "peak_height_mv"), ("charge", "charge_8mv_mv_ns"),
                           ("tot8", "tot_8mv_ns"), ("tot50", "tot_cfd50_ns")):
            mask = out["quality_reasons"] == "ok"
            if key == "charge":
                mask &= np.isin(data["charge_status"], [0, 2])
            record["ranges"][key] = stats(data[field][mask])
        for ch in range(4):
            mask = out["time_valid"][:, ch]
            record["time"].append(stats(data["cfd50_time_ns"][mask, ch]))
            summary = validation["time"][f"C{ch+1}"]
            summary["valid"] += int(mask.sum())
            summary["reasons"].update(out["time_reasons"][:, ch])
        if out["leading"] is not None:
            ch = out["leading"]
            validation["leading_time"]["valid"] += int(out["time_valid"][:, ch].sum())
            validation["leading_time"]["reasons"].update(out["time_reasons"][:, ch])
        else:
            validation["leading_time"]["reasons"]["no_finite_mean"] += size
        time_digest.update(json.dumps([data["sample_id"], record["time"]], sort_keys=True, allow_nan=False).encode())
        mean_digest.update(str(data["sample_id"]).encode())
        mean_digest.update(out["mean"].astype("<f8").tobytes())
        mean_digest.update(out["mean_count"].astype("<i8").tobytes())
        for r in out["reco"]:
            summary = validation["reconstruction"].setdefault(r["name"], dict(valid=0, common_valid=0, reasons=Counter()))
            summary["valid"] += int(r["valid"].sum())
            summary["common_valid"] += int(r["common"].sum())
            summary["reasons"].update(r["reason"])
            for population, mask in (("method_valid", r["valid"]), ("common_valid", r["common"])):
                record["reco"].append(dict(name=r["name"], population=population, n_valid=int(mask.sum()),
                                            residual=[stats(r["reco"][mask, axis]-data["position"][axis]) for axis in (0, 1)]))
            # Validation fingerprint only, never an event-coordinate output or plotting cache.
            canonical = np.where(np.isfinite(r["reco"]), r["reco"], np.nan).astype("<f8")
            digest.update(str((data["sample_id"], r["name"])).encode())
            digest.update(data["event_ids"].astype("<i8").tobytes())
            digest.update(canonical.tobytes())
            digest.update(r["valid"].tobytes())
        records.append(record)
    if not records:
        raise ValueError("No selected events")
    validation["reconstruction_numeric_sha256"] = digest.hexdigest()
    validation["time_statistics_sha256"] = time_digest.hexdigest()
    validation["event_mean_sha256"] = mean_digest.hexdigest()
    # Compact counts and fingerprints are validation evidence, not reusable numerical results.
    validation["sample_event_counts"] = {str(r["sample_id"]): r["requested"] for r in records}
    return records, validation
