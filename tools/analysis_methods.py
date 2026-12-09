"""Named selection and reconstruction functions; registration is independent of defaults."""
import numpy as np

SELECTIONS = {}
RECONSTRUCTIONS = {}


def register(registry, name):
    def decorate(function):
        if name in registry:
            raise ValueError(f"Duplicate analysis function: {name}")
        registry[name] = function
        return function
    return decorate


def first_failure(shape, tests):
    reason = np.full(shape, "ok", dtype="U64")
    for failed, why in tests:
        reason[(reason == "ok") & failed] = why
    return reason


@register(SELECTIONS, "all_events")
def all_events(data, signal=True, **parameters):
    if parameters:
        raise ValueError(f"Unsupported all_events parameters: {parameters}")
    return first_failure(data["peak_height_mv"].shape, [
        (data["feature_status"] != 0, "invalid_feature"),
        (~np.isfinite(data["peak_height_mv"]), "nonfinite_height")])


@register(SELECTIONS, "signal")
def signal_selection(data, signal=True, min_amplitude_mv=8., min_snr=0.,
                     exclude_clipped=True, exclude_window_edge=True, max_fit_chi2_ndf=None):
    height, noise = data["peak_height_mv"], data["noise_mv"]
    tests = [(all_events(data) != "ok", "invalid_feature")]
    if exclude_clipped:
        tests.append((data["clipped"], "clipped"))
    if exclude_window_edge:
        tests.append((data["peak_at_window_edge"], "window_edge"))
    if signal:
        tests.append((height < min_amplitude_mv, "low_amplitude"))
        if min_snr > 0:
            tests.append((~np.isfinite(noise) | (noise < 0) | (height < min_snr*noise), "low_snr"))
    if max_fit_chi2_ndf is not None:
        tests.append(((data["fit_status"] != 0) | ~np.isfinite(data["fit_chi2_ndf"]) |
                      (data["fit_chi2_ndf"] > max_fit_chi2_ndf), "fit_quality"))
    return first_failure(height.shape, tests)


def weighted_centroid(data, pixels, selected, weights, charge=False):
    total = weights.sum(axis=1)
    tests = []
    if charge:
        status = np.take_along_axis(data["charge_status"], selected, axis=1)
        tests.append((~np.isin(status, [0, 2]).all(axis=1), "invalid_charge"))
    tests.append((~np.isfinite(weights).all(axis=1) | (weights < 0).any(axis=1) |
                  ~np.isfinite(total) | (total <= 0), "invalid_weight_sum"))
    reason = first_failure(len(weights), tests)
    coordinates = np.full((len(weights), 2), np.nan)
    active = np.isfinite(pixels).any(axis=1)
    valid = reason == "ok"
    for axis in (0, 1):
        if np.isfinite(pixels[active, axis]).all():
            coordinates[valid, axis] = (weights[valid]*pixels[selected[valid], axis]).sum(axis=1)/total[valid]
    return dict(reco=coordinates, reason=reason, positive_weights=(weights > 0).sum(axis=1))


@register(RECONSTRUCTIONS, "voltage")
def voltage(data, pixels, selected):
    return weighted_centroid(data, pixels, selected,
                             np.take_along_axis(data["peak_height_mv"], selected, axis=1))


@register(RECONSTRUCTIONS, "voltage_squared")
def voltage_squared(data, pixels, selected):
    return weighted_centroid(data, pixels, selected,
                             np.take_along_axis(data["peak_height_mv"], selected, axis=1)**2)


@register(RECONSTRUCTIONS, "charge")
def charge(data, pixels, selected):
    return weighted_centroid(data, pixels, selected,
                             np.take_along_axis(data["charge_8mv_mv_ns"], selected, axis=1), charge=True)
