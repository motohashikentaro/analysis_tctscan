"""Transient plotting accumulators; only PNG and descriptions leave this module."""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from feature_analysis import calculate


def bounds(values, bins):
    values = np.asarray([v for v in values if v is not None and np.isfinite(v)])
    lo, hi = (float(values.min()), float(values.max())) if len(values) else (0., 1.)
    pad = max((hi-lo)*.02, 1e-6)
    if lo == hi:
        pad = max(abs(lo)*.01, .5)
    return np.linspace(lo-pad, hi+pad, bins+1)


def spatial_edges(values):
    v = np.unique(values)
    return np.r_[v[0]-(v[1]-v[0])/2, (v[:-1]+v[1:])/2, v[-1]+(v[-1]-v[-2])/2] if len(v)>1 else np.array([v[0]-.5, v[0]+.5])


class FeaturePlots:
    def __init__(self, directory, reader, conditions, records, pixels, modes, diagnostic=None, electrode_rows=None):
        self.directory, self.reader, self.conditions = directory, reader, conditions
        self.records = records
        self.by_id = {r["sample_id"]: r for r in records}
        self.positions = np.array([r["position"] for r in records])
        self.means = np.array([r["mean"] for r in records])
        self.pixels, self.modes, self.descriptions = pixels, modes, {}
        self.bins = conditions["plot"]["bins"]
        self.dpi = conditions["plot"]["dpi"]
        self.axes = [a for a in (0, 1) if np.ptp(self.positions[:, a]) > 1e-6]
        if not self.axes:
            self.axes = [2] if np.ptp(self.positions[:, 2]) > 1e-6 else [0]
        self.reconstruction_axes = [a for a in self.axes if a < 2]
        self.time_edges = bounds([s[k] for r in records for s in r["time"] for k in ("minimum", "maximum")], self.bins)
        self.voltage_edges = bounds(self.means.flatten(), self.bins)
        self.reco_edges = [bounds(list(self.positions[:, a]) + ([] if pixels is None else list(pixels[:, a])), self.bins) for a in (0, 1)]
        self.stage_edges = [spatial_edges(self.positions[:, a]) for a in (0, 1, 2)]
        self.distribution_edges = {key: bounds([r["ranges"][key][k] for r in records for k in ("minimum", "maximum")], self.bins)
                                   for key in ("height", "charge", "tot8", "tot50")}
        self.distributions = {key: np.zeros((4, self.bins), dtype=np.int64) for key in self.distribution_edges}
        self.time_density = {}
        if "time" in modes:
            for axis in self.axes + [3]:
                edge = self.stage_edges[axis] if axis < 3 else self.voltage_edges
                self.time_density[axis] = np.zeros((5, len(edge)-1, self.bins), dtype=np.int64)
        self.reco_density = {}
        if "position" in modes and pixels is not None:
            for pop in ("method_valid", "common_valid"):
                for axis in self.reconstruction_axes:
                    if not np.isfinite(pixels[np.isfinite(pixels).any(axis=1), axis]).all():
                        continue
                    for r in records[0]["reco"]:
                        if r["population"] == pop:
                            self.reco_density[pop, axis, r["name"]] = np.zeros((len(self.stage_edges[axis])-1, self.bins), dtype=np.int64)
        self.histogram_entries = {}
        self.diagnostic = diagnostic
        if diagnostic:
            self.diagnostic_channel = diagnostic["channel"] - 1
            electrode = next((r for r in electrode_rows if int(r["channel"]) == diagnostic["channel"] and r.get("role", "readout") == "readout"), None)
            if electrode is None or electrode.get("axis", "").lower() not in ("x", "y"):
                raise ValueError("Distance/interval plots require configured X/Y-axis electrode bands")
            self.diagnostic_axis = "xy".index(electrode["axis"].lower())
            self.electrode_center = float(electrode["center_um"])
            self.boundaries = np.unique([float(r["center_um"]) for r in electrode_rows if r.get("axis", "").lower() == electrode["axis"].lower()])
            self.interval_counts = np.zeros((len(self.boundaries)+1, self.bins), dtype=np.int64)
            self.distance_histograms = {}
            for absolute in (False, True):
                distances = self.positions[:, self.diagnostic_axis] - self.electrode_center
                if absolute: distances = abs(distances)
                edges = spatial_edges(distances)
                for metric in ("height", "charge"):
                    self.distance_histograms[absolute, metric] = (edges, np.zeros((len(edges)-1, self.bins), dtype=np.int64))

    def _describe(self, name, xlabel, ylabel, operation, population, aggregation, notes=""):
        self.descriptions[name] = dict(file=name, x_axis=xlabel, y_axis=ylabel, operation=operation,
            population=population, aggregation=aggregation, fill_unit="1イベント・重み1" if operation == "event_histogram" else "1サンプルの統計値",
            colour="イベント数（規格化なし）またはカラーバーの統計量", legend="C1〜C4／leading、または各再構成手法のパネル名",
            source="入力feature ROOTと保存した実効条件", notes=notes,
            source_feature=str(self.reader.path), feature_condition=self.reader.config["condition_name"],
            invalid_bins="イベント数0は白抜き。統計の計算不能・min_valid未満は欠測。位置の補間や穴埋めはしない。",
            error_bars="この図の誤差棒はなし。時間の平均標準誤差はpropagation_stderr.pngに別表示。",
            quality=self.conditions["selection"], min_valid=self.conditions["statistics"]["min_valid"])

    def _save(self, fig, name):
        fig.suptitle(self.reader.run + " | " + self.reader.config["condition_name"])
        fig.tight_layout(rect=(0, 0, 1, .96))
        fig.savefig(self.directory/name, dpi=self.dpi)
        plt.close(fig)

    def _map_panel(self, ax, values, label):
        v = np.array([np.nan if x is None else x for x in values], dtype=float)
        valid = np.isfinite(v)
        if len(self.axes) == 2:
            if valid.any():
                m = ax.scatter(self.positions[valid, 0], self.positions[valid, 1], c=v[valid], marker="s", s=30)
                ax.figure.colorbar(m, ax=ax, label=label)
            ax.set(xlabel="Stage X [um]", ylabel="Stage Y [um]")
            ax.set_aspect("equal", adjustable="box")
        else:
            axis = self.axes[0]
            order = np.argsort(self.positions[:, axis], kind="stable")
            ax.plot(self.positions[order, axis], v[order], ".-")
            ax.set(xlabel=f"Stage {'XYZ'[axis]} [um]", ylabel=label)
            ax.grid(alpha=.25)
        if not valid.any():
            ax.text(.5, .5, "No eligible samples", transform=ax.transAxes, ha="center")

    def accumulate(self, sample_ids=None, event_ids=None):
        minimum = self.conditions["statistics"]["min_valid"]
        for data in self.reader.batches(sample_ids, event_ids):
            out = calculate(data, self.conditions, self.pixels)
            record = self.by_id[data["sample_id"]]
            for key, field in (("height", "peak_height_mv"), ("charge", "charge_8mv_mv_ns"), ("tot8", "tot_8mv_ns"), ("tot50", "tot_cfd50_ns")):
                for ch in range(4):
                    values = data[field][:, ch]
                    mask = (out["quality_reasons"][:, ch] == "ok") & np.isfinite(values)
                    if key == "charge":
                        mask &= np.isin(data["charge_status"][:, ch], [0, 2])
                    counts, _ = np.histogram(values[mask], bins=self.distribution_edges[key])
                    if counts.sum() != mask.sum():
                        raise ValueError("Distribution under/overflow")
                    self.distributions[key][ch] += counts
            if self.diagnostic:
                ch = self.diagnostic_channel
                coordinate = data["position"][self.diagnostic_axis]
                for metric, field in (("height", "peak_height_mv"), ("charge", "charge_8mv_mv_ns")):
                    mask = (out["quality_reasons"][:, ch] == "ok") & np.isfinite(data[field][:, ch])
                    if metric == "charge": mask &= np.isin(data["charge_status"][:, ch], [0, 2])
                    values = data[field][mask, ch]
                    if metric == "height":
                        region = np.searchsorted(self.boundaries, coordinate, side="right")
                        self.interval_counts[region] += np.histogram(values, self.distribution_edges[metric])[0]
                    for absolute in (False, True):
                        edges, hist = self.distance_histograms[absolute, metric]
                        distance = coordinate-self.electrode_center
                        if absolute: distance = abs(distance)
                        counts, _, _ = np.histogram2d(np.full(len(values), distance), values, bins=(edges, self.distribution_edges[metric]))
                        if counts.sum() != len(values): raise ValueError("Distance histogram under/overflow")
                        hist += counts.astype(np.int64)
            for axis, histograms in self.time_density.items():
                edges = self.stage_edges[axis] if axis < 3 else self.voltage_edges
                for panel in range(5):
                    ch = panel if panel < 4 else out["leading"]
                    if ch is None or record["time"][ch]["n"] < minimum:
                        continue
                    y = data["cfd50_time_ns"][out["time_valid"][:, ch], ch]
                    x = data["position"][axis] if axis < 3 else out["mean"][ch]
                    counts, _, _ = np.histogram2d(np.full(len(y), x), y, bins=(edges, self.time_edges))
                    if counts.sum() != len(y):
                        raise ValueError("Time density under/overflow")
                    histograms[panel] += counts.astype(np.int64)
            for r in out["reco"]:
                for pop, mask in (("method_valid", r["valid"]), ("common_valid", r["common"])):
                    if mask.sum() < minimum:
                        continue
                    for axis in self.reconstruction_axes:
                        key = pop, axis, r["name"]
                        if key not in self.reco_density:
                            continue
                        y = r["reco"][mask, axis]
                        counts, _, _ = np.histogram2d(np.full(len(y), data["position"][axis]), y,
                                                     bins=(self.stage_edges[axis], self.reco_edges[axis]))
                        if counts.sum() != len(y):
                            raise ValueError("Reconstruction density under/overflow")
                        self.reco_density[key] += counts.astype(np.int64)

    def draw(self):
        minimum = self.conditions["statistics"]["min_valid"]
        if "geometry" in self.modes:
            fig, ax = plt.subplots(figsize=(7, 6))
            ax.scatter(self.positions[:, 0], self.positions[:, 1], s=10)
            ax.set(xlabel="Stage X [um]", ylabel="Stage Y [um]", title=f"{len(self.positions)} samples; XY projection")
            ax.set_aspect("equal", adjustable="box")
            self._describe("sample_positions.png", "Stage X [um]", "Stage Y [um]", "sample_statistic", "選択サンプル", "1点=測定位置。品質カットや矩形格子補完をしない。")
            self._save(fig, "sample_positions.png")
        if "voltage" in self.modes:
            fig, axes = plt.subplots(2, 2, figsize=(10, 8))
            for ch, ax in enumerate(axes.flat):
                self._map_panel(ax, self.means[:, ch], "Mean event peak height [mV]")
                ax.set_title(f"C{ch+1}")
            self._describe("event_mean_voltage.png", "Stage coordinates [um]", "Mean event peak height [mV]", "sample_statistic",
                           "計算成立かつ有限の全イベント。clipped・窓端・信号品質カット前", "イベント波高の算術平均。平均波形の波高ではない。")
            self._save(fig, "event_mean_voltage.png")
            fig, axes = plt.subplots(1, 2, figsize=(10, 4))
            for ax, values, title in zip(axes, (np.sum(self.means, axis=1), np.sort(self.means, axis=1)[:, -2:].sum(axis=1)), ("Total", "Top two")):
                self._map_panel(ax, values, "Sum of mean event peak heights [mV]"); ax.set_title(title)
            self._describe("total_voltage.png", "Stage coordinates [um]", "Sum [mV]", "sample_statistic", "品質カット前のサンプル別ch平均", "独立の波高の和。Top twoは平均波高順。ch不足は欠測。")
            self._save(fig, "total_voltage.png")
        if "voltage" in self.modes or "histograms" in self.modes:
            for key, label in (("height", "Peak height [mV]"), ("charge", "Charge at 8 mV [mV ns]"), ("tot8", "ToT at 8 mV [ns]"), ("tot50", "ToT at CFD50 [ns]")):
                fig, axes = plt.subplots(2, 2, figsize=(10, 7))
                for ch, ax in enumerate(axes.flat):
                    counts = self.distributions[key][ch]
                    ax.stairs(counts, self.distribution_edges[key]); ax.set(xlabel=label, ylabel="Events", title=f"C{ch+1}, N={counts.sum()}")
                name = key + "_distribution.png"
                self.histogram_entries[name] = self.distributions[key].sum(axis=1).tolist()
                self._describe(name, label, "Events", "event_histogram", "選択conditionをchごとに適用。計算不能値を除外", "重み1のイベント件数。Chargeは閾値以下の0を含む。ToTは交点がないものを除外。")
                self._save(fig, name)
        if "time" in self.modes:
            for metric, scale, unit in (("mean", 1, "ns"), ("stddev", 1000, "ps"), ("stderr", 1000, "ps"), ("valid_fraction", 1, "fraction")):
                fig, axes = plt.subplots(2, 3, figsize=(13, 8))
                for panel, ax in enumerate(axes.flat[:5]):
                    values = []
                    for r in self.records:
                        ch = panel if panel < 4 else r["leading"]
                        s = r["time"][ch] if ch is not None else None
                        values.append(None if s is None or s["n"] < minimum else s["n"]/r["requested"] if metric == "valid_fraction" else s[metric]*scale if s[metric] is not None else None)
                    self._map_panel(ax, values, metric + f" [{unit}]"); ax.set_title(f"C{panel+1}" if panel < 4 else "Leading")
                axes.flat[-1].axis("off")
                name = "propagation_" + metric + ".png"
                self._describe(name, "Stage coordinates [um]", metric + f" [{unit}]", "sample_statistic", "各chの選別条件・CFD成立・サンプル別min_valid", "平均、標本標準偏差N-1、標準誤差std/sqrt(N)。有効率の分母は要求イベント数。leadingは品質カット前の平均波高でサンプルごと固定。")
                self._save(fig, name)
            for axis, histograms in self.time_density.items():
                xe = self.stage_edges[axis] if axis < 3 else self.voltage_edges
                xlabel = f"Stage {'XYZ'[axis]} [um]" if axis < 3 else "Mean event peak height [mV]"
                fig, axes = plt.subplots(2, 3, figsize=(13, 8))
                for panel, ax in enumerate(axes.flat[:5]):
                    m = ax.pcolormesh(xe, self.time_edges, np.ma.masked_equal(histograms[panel].T, 0), shading="flat")
                    fig.colorbar(m, ax=ax, label="Events"); ax.set(xlabel=xlabel, ylabel="CFD50 [ns]", title=f"C{panel+1}" if panel<4 else "Leading")
                axes.flat[-1].axis("off")
                name = "propagation_vs_" + ("xyz"[axis] if axis<3 else "voltage") + ".png"
                self.histogram_entries[name] = histograms.sum(axis=(1, 2)).tolist()
                self._describe(name, xlabel, "CFD50 [ns]", "event_histogram", "サンプル別min_validを満たす各ch／leadingの有効イベント", "重み1のTH2相当。Voltage軸は品質カット前のイベント波高平均。規格化なし。")
                self._save(fig, name)
        if "position" in self.modes and self.pixels is not None:
            methods = list(dict.fromkeys(r["name"] for r in self.records[0]["reco"]))
            def panels():
                ncol = min(3, len(methods)); nrow = (len(methods)+ncol-1)//ncol
                fig, axes = plt.subplots(nrow, ncol, figsize=(4*ncol, 3.4*nrow), squeeze=False)
                for ax in list(axes.flat)[len(methods):]: ax.axis("off")
                return fig, list(axes.flat)
            for pop in ("method_valid", "common_valid"):
                for metric in ("bias", "stddev", "rms", "valid_fraction"):
                    for axis in self.reconstruction_axes if metric != "valid_fraction" else [None]:
                        fig, axes = panels()
                        for method, ax in zip(methods, axes):
                            values = []
                            for r in self.records:
                                s = next(s for s in r["reco"] if s["name"] == method and s["population"] == pop)
                                stat = None if axis is None else s["residual"][axis]
                                values.append(None if s["n_valid"] < minimum else s["n_valid"]/r["requested"] if axis is None else stat["mean" if metric == "bias" else metric])
                            self._map_panel(ax, values, metric + (" [um]" if axis is not None else "")); ax.set_title(method)
                        name = f"{pop}_{metric}" + (f"_{'xy'[axis]}" if axis is not None else "") + ".png"
                        self._describe(name, "Stage coordinates [um]", metric + (" [um]" if axis is not None else ""), "sample_statistic", pop + "; サンプル別min_valid", "residual=再構成−stage。bias=平均、stddev=標本標準偏差、RMS=二乗平均平方根。有効率の分母は要求数。未知の軸は欠測。")
                        self._save(fig, name)
                for axis in self.reconstruction_axes:
                    if (pop, axis, methods[0]) not in self.reco_density:
                        continue
                    fig, axes = panels()
                    for method, ax in zip(methods, axes):
                        h = self.reco_density[pop, axis, method]
                        m = ax.pcolormesh(self.stage_edges[axis], self.reco_edges[axis], np.ma.masked_equal(h.T, 0), shading="flat")
                        fig.colorbar(m, ax=ax, label="Events")
                        ax.set(xlabel=f"Stage {'XY'[axis]} [um]", ylabel=f"Reconstructed {'XY'[axis]} [um]", title=method)
                        lim = self.reco_edges[axis]; ax.plot(lim[[0, -1]], lim[[0, -1]], "k--", lw=.6)
                    name = f"{pop}_reconstruction_{'xy'[axis]}.png"
                    self.histogram_entries[name] = {m: int(self.reco_density[pop, axis, m].sum()) for m in methods}
                    self._describe(name, f"Stage {'XY'[axis]} [um]", f"Reconstructed {'XY'[axis]} [um]", "event_histogram", pop + "; サンプル別min_valid", "重み1のイベント分布。破線は再構成=stage。再構成X対再構成Yへの図変更は④で行う。")
                    self._save(fig, name)
                for axis in self.reconstruction_axes:
                    for metric in ("stddev", "bias", "rms", "reconstructed"):
                        fig, ax = plt.subplots(figsize=(9, 5))
                        for method in methods:
                            groups = {}
                            for record in self.records:
                                item = next(s for s in record["reco"] if s["name"] == method and s["population"] == pop)
                                if item["n_valid"] < minimum:
                                    continue
                                value = item["residual"][axis]["mean" if metric in ("bias", "reconstructed") else metric]
                                if value is None:
                                    continue
                                if metric == "reconstructed": value += record["position"][axis]
                                groups.setdefault(record["position"][axis], []).append(value)
                            x = sorted(groups)
                            ax.plot(x, [np.mean(groups[v]) for v in x], ".-", ms=2, label=method)
                        ax.set(xlabel=f"Stage {'XY'[axis]} [um]", ylabel=metric+" [um]")
                        ax.grid(alpha=.2); ax.legend(fontsize=7, ncol=3)
                        name = f"{pop}_{metric}_{'xy'[axis]}_projection.png"
                        self._describe(name, f"Stage {'XY'[axis]} [um]", metric+" [um]", "sample_statistic", pop+"; min_validを満たすサンプル",
                                       "固定stage座標ごとの位置別統計値の等重み平均。イベント数で重み付けしない。stddevは全イベントを混ぜた幅ではない。reconstructedはstage+bias。寄与位置なしは欠測。")
                        self._save(fig, name)
        if self.diagnostic:
            if self.diagnostic["kind"] == "distance":
                for absolute in (False, True):
                    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
                    for (metric, label), ax in zip((("height", "Peak height [mV]"), ("charge", "Charge [mV ns]")), axes):
                        edges, h = self.distance_histograms[absolute, metric]
                        m = ax.pcolormesh(edges, self.distribution_edges[metric], np.ma.masked_equal(h.T, 0), shading="flat")
                        fig.colorbar(m, ax=ax, label="Events")
                        ax.set(xlabel=("Absolute" if absolute else "Signed")+f" distance from C{self.diagnostic_channel+1} [{'XY'[self.diagnostic_axis]}, um]", ylabel=label)
                    name = "electrode_distance_" + ("absolute" if absolute else "signed") + ".png"
                    self.histogram_entries[name] = {k: int(self.distance_histograms[absolute, k][1].sum()) for k in ("height", "charge")}
                    self._describe(name, "Distance from configured electrode center [um]", "Peak height [mV] / Charge [mV ns]", "event_histogram", "指定chのcondition適用後の有限値", "1イベント=重み1。絶対距離は両側を合算。Chargeの0を含む。")
                    self._save(fig, name)
            else:
                fig, axes = plt.subplots(1, 2, figsize=(12, 5))
                edges = self.distribution_edges["height"]
                for region, counts in enumerate(self.interval_counts):
                    low = "-inf" if region == 0 else f"{self.boundaries[region-1]:g}"
                    high = "inf" if region == len(self.boundaries) else f"{self.boundaries[region]:g}"
                    label = f"[{low}, {high}), N={counts.sum()}"
                    axes[0].stairs(counts, edges, label=label)
                    if counts.sum(): axes[1].stairs(counts/(counts.sum()*np.diff(edges)), edges, label=label)
                for ax, ylabel in zip(axes, ("Events", "Probability density [1/mV]")):
                    ax.set(xlabel="Peak height [mV]", ylabel=ylabel); ax.legend(fontsize=7)
                name = "electrode_interval_voltage.png"
                self.histogram_entries[name] = self.interval_counts.sum(axis=1).tolist()
                self._describe(name, "Peak height [mV]", "Events / Probability density [1/mV]", "event_histogram", "指定chのcondition適用後の有限値", "電極中心を境界とする[low, high)区間。境界は座標が大きい側へ。電極上も含む。密度は各区間の全有限件数とbin幅で規格化。")
                self._save(fig, name)
        return self.descriptions, self.histogram_entries
