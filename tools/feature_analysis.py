"""Feature-only kernels and per-sample summaries; no persistent numerical cache."""
from collections import Counter
import hashlib
import json

import numpy as np
from analysis_methods import SELECTIONS, RECONSTRUCTIONS, first_failure


def quality(data, condition, signal=True):
    result = SELECTIONS[condition["function"]](data, signal=signal, **condition["parameters"])
    if np.shape(result) != np.shape(data["peak_height_mv"]):
        raise ValueError("Selection function returned an invalid shape")
    return result


def reconstruct(data, pixels, selection, methods):
    amplitude = data["peak_height_mv"]
    active = np.isfinite(pixels).any(axis=1)
    ranked = np.argsort(-np.where(active, np.nan_to_num(amplitude, nan=-np.inf), -np.inf), axis=1, kind="stable")
    finite_rank = np.isfinite(amplitude[:, active]).all(axis=1)
    strong = quality(data, selection)[np.arange(len(amplitude)), ranked[:, 0]]
    weak = quality(data, selection, signal=False)
    results = []
    for method in methods:
        group = []
        function = RECONSTRUCTIONS[method["function"]]
        for n in (2, 3, 4):
            selected = ranked[:, :n]
            values = np.take_along_axis(amplitude, selected, axis=1)
            base = first_failure(len(amplitude), [
                (np.full(len(amplitude), n > int(active.sum())), "insufficient_readout_channels"),
                (~finite_rank, "invalid_amplitude_rank"), (strong != "ok", "leading_signal"),
                ((np.take_along_axis(weak, selected, axis=1) != "ok").any(axis=1), "selected_channel_quality"),
                ((values < 0).any(axis=1), "negative_selected_amplitude")])
            result = function(data, pixels, selected, **method["parameters"])
            if np.shape(result["reco"]) != (len(amplitude), 2) or np.shape(result["reason"]) != (len(amplitude),):
                raise ValueError("Reconstruction function returned an invalid shape")
            reason = np.asarray(result["reason"], dtype="U64").copy()
            reason[base != "ok"] = base[base != "ok"]
            known = np.isfinite(pixels[active]).all(axis=0)
            bad = ~np.isfinite(result["reco"][:, known]).all(axis=1)
            reason[(reason == "ok") & bad] = "invalid_reconstructed_coordinate"
            result["reco"][reason != "ok"] = np.nan
            result.update(condition=method["name"], n=n, name=f"{method['name']}_n{n}", reason=reason,
                          valid=reason == "ok", selected=selected+1)
            results.append(result)
            group.append(result)
        common = np.logical_and.reduce([r["valid"] for r in group])
        for result in group:
            result["common"] = common
    return results


def stats(values):
    values = np.asarray(values)
    values = values[np.isfinite(values)]
    n = len(values)
    sd = float(values.std(ddof=1)) if n > 1 else None
    return dict(n=n, mean=float(values.mean()) if n else None, stddev=sd,
                stderr=sd/np.sqrt(n) if sd is not None else None,
                rms=float(np.sqrt(np.mean(values**2))) if n else None,
                median=float(np.median(values)) if n else None,
                minimum=float(values.min()) if n else None, maximum=float(values.max()) if n else None)


def channel_mean(values, valid):
    count = valid.sum(axis=0)
    mean = np.full(4, np.nan)
    np.divide(np.where(valid, values, 0).sum(axis=0), count, out=mean, where=count > 0)
    return mean, count


def calculate(data, conditions, pixels=None):
    amplitude = data["peak_height_mv"]
    mean, count = channel_mean(amplitude, (data["feature_status"] == 0) & np.isfinite(amplitude))
    q = data["charge_8mv_mv_ns"]
    charge_mean, charge_count = channel_mean(q, np.isin(data["charge_status"], [0, 2]) & np.isfinite(q))
    order = np.argsort(-np.nan_to_num(mean, nan=-np.inf), kind="stable")
    leading = int(order[0]) if np.isfinite(mean).any() else None
    reasons = quality(data, conditions["selection"])
    timing = reasons.copy()
    timing[(timing == "ok") & ((data["cfd50_status"] != 0) | ~np.isfinite(data["cfd50_time_ns"]))] = "invalid_cfd50"
    return dict(mean=mean, mean_count=count, charge_mean=charge_mean, charge_count=charge_count,
                order=order, leading=leading, quality_reasons=reasons, time_reasons=timing, time_valid=timing == "ok",
                reco=reconstruct(data, pixels, conditions["selection"], conditions["reconstruction"]) if pixels is not None else [])


def voltage_series(means, charge_means=None):
    """C1..C4, leading, top two, top three, total; rank is always mean voltage."""
    source = means if charge_means is None else charge_means
    rows = []
    for amplitude, values in zip(means, source):
        order = np.argsort(-np.nan_to_num(amplitude, nan=-np.inf), kind="stable")
        leading = values[order[0]] if np.isfinite(amplitude).any() else np.nan
        sums = []
        for n in (2, 3, 4):
            selected = order[:n]
            sums.append(float(values[selected].sum()) if np.isfinite(amplitude).all() and np.isfinite(values[selected]).all() else np.nan)
        rows.append([*values, leading, *sums])
    return np.asarray(rows)


def summarize(reader, conditions, pixels, sample_ids=None, event_ids=None):
    records = []
    validation = dict(samples=0, events=0, time={f"C{i+1}": dict(valid=0, reasons=Counter()) for i in range(4)},
                      leading_time=dict(valid=0, reasons=Counter()), reconstruction={},
                      mean_policy="finite event means before quality selection", common_policy="within each condition: n2 AND n3 AND n4",
                      partial_input=not reader.provenance["all_input_events"])
    digests = {key: hashlib.sha256() for key in ("means", "time", "reconstruction")}
    for data in reader.batches(sample_ids, event_ids):
        result = calculate(data, conditions, pixels)
        size = len(data["event_ids"])
        validation["samples"] += 1
        validation["events"] += size
        record = dict(sample_id=data["sample_id"], position=data["position"].tolist(), requested=size,
                      mean=result["mean"], mean_count=result["mean_count"], charge_mean=result["charge_mean"],
                      charge_count=result["charge_count"], event_bounds=[int(data["event_ids"].min()),int(data["event_ids"].max())],
                      order=result["order"], leading=result["leading"], time=[], reco={}, ranges={})
        for key, field in (("height", "peak_height_mv"), ("charge", "charge_8mv_mv_ns")):
            mask = (result["quality_reasons"] == "ok") & np.isfinite(data[field])
            if key == "charge": mask &= np.isin(data["charge_status"], [0, 2])
            record["ranges"][key] = stats(data[field][mask])
        for ch in range(4):
            mask = result["time_valid"][:, ch]
            record["time"].append(stats(data["cfd50_time_ns"][mask, ch]))
            validation["time"][f"C{ch+1}"]["valid"] += int(mask.sum())
            validation["time"][f"C{ch+1}"]["reasons"].update(result["time_reasons"][:, ch])
        if result["leading"] is not None:
            ch = result["leading"]
            validation["leading_time"]["valid"] += int(result["time_valid"][:, ch].sum())
            validation["leading_time"]["reasons"].update(result["time_reasons"][:, ch])
        for key in ("mean", "charge_mean"):
            digests["means"].update(result[key].astype("<f8").tobytes())
        digests["time"].update(json.dumps(record["time"], sort_keys=True, allow_nan=False).encode())
        for r in result["reco"]:
            counts = validation["reconstruction"].setdefault(r["name"], dict(valid=0, common_valid=0, reasons=Counter(),
                positive_weight_channels=dict(method_valid=Counter(), common=Counter())))
            counts["valid"] += int(r["valid"].sum()); counts["common_valid"] += int(r["common"].sum())
            counts["reasons"].update(r["reason"])
            if "positive_weights" in r:
                for pop, mask in (("method_valid", r["valid"]), ("common", r["common"])):
                    counts["positive_weight_channels"][pop].update(int(n) for n in r["positive_weights"][mask])
            record["reco"][r["name"]] = {}
            for pop, mask in (("method_valid", r["valid"]), ("common", r["common"])):
                record["reco"][r["name"]][pop] = dict(n_valid=int(mask.sum()),
                    coordinates=[stats(r["reco"][mask, a]) for a in (0, 1)],
                    residual=[stats(r["reco"][mask, a]-data["position"][a]) for a in (0, 1)])
            digests["reconstruction"].update(str((data["sample_id"], r["name"])).encode())
            digests["reconstruction"].update(np.where(np.isfinite(r["reco"]), r["reco"], np.nan).astype("<f8").tobytes())
            digests["reconstruction"].update(r["valid"].tobytes())
        records.append(record)
    if not records: raise ValueError("No selected events")
    validation["numeric_sha256"] = {k:v.hexdigest() for k,v in digests.items()}
    validation["sample_event_counts"] = {str(r["sample_id"]):r["requested"] for r in records}
    validation["mean_usage"] = {
        "samples": {str(r["sample_id"]): {"voltage":r["mean_count"].tolist(), "charge":r["charge_count"].tolist()} for r in records},
        "totals": {key:np.sum([r[field] for r in records],axis=0).tolist()
                   for key,field in (("voltage","mean_count"),("charge","charge_count"))}}
    return records, validation
