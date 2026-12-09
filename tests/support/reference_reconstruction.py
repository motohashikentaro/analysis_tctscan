"""Frozen independent centroid reference from the former diagnostic."""
import numpy as np
METHODS = [(n,w) for n in (2,3,4) for w in ("A","A2","Q")]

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

