#!/usr/bin/env python3
"""Run feature-only analyses with composable conditions and small outputs."""
import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re
import subprocess
import tempfile

from feature_reader import FeatureReader
from feature_analysis_conditions import compose, load_geometry, DEFAULTS, PROJECT
from feature_analysis import summarize
from feature_plots import FeaturePlots

ANALYSES = {
    "xy_analysis": {"voltage", "time", "position"},
    "scan_amplitude": {"voltage"}, "scan_xy_maps": {"voltage"},
    "propagation_scan": {"time"}, "propagation_xy_maps": {"time"},
    "position_resolution_check": {"position"}, "threshold_histograms": {"histograms"},
    "electrode_voltage_overlay": {"histograms"}, "geometry_check": {"geometry"},
}


def ids(text):
    if text is None:
        return None
    if not re.fullmatch(r"\d+(?::\d+)?(?:,\d+(?::\d+)?)*", text):
        raise ValueError("IDs must be comma-separated nonnegative integers or inclusive ranges")
    result = []
    for part in text.split(","):
        values = [int(v) for v in part.split(":")]
        lo, hi = (values[0], values[-1])
        if hi < lo or hi-lo > 1000000:
            raise ValueError("Invalid ID range")
        result.extend(range(lo, hi+1))
    if len(set(result)) != len(result):
        raise ValueError("Duplicate selected ID")
    return result


def write_json(path, data):
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False)+"\n")


def fingerprint(conditions, geometry):
    paths = [Path(__file__).with_name(name) for name in
             ("analyze_features.py", "feature_reader.py", "feature_analysis.py", "feature_plots.py", "feature_analysis_conditions.py", "feature_diagnostics.py")]
    paths.append(Path(conditions["registry_path"]))
    if geometry["source"]:
        paths.append(Path(geometry["source"]))
    return {str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}


def run_analysis(input_path, analysis, conditions, tag=None, output_dir=None, geometry_path=None,
                 sample_ids=None, event_ids=None, diagnostic=None):
    if analysis not in ANALYSES:
        raise ValueError("Unknown analysis")
    if tag is not None and (not tag or Path(tag).name != tag or tag in (".", "..")):
        raise ValueError("Tag must be one directory name")
    if output_dir is None and tag is None:
        raise ValueError("Specify --tag or --output-dir")
    with FeatureReader(input_path) as reader:
        output = Path(output_dir).absolute() if output_dir else PROJECT/"results"/reader.run/analysis/tag
        if output.exists():
            raise FileExistsError(f"Output already exists: {output}")
        pixels, geometry = load_geometry(reader.run, geometry_path) if "position" in ANALYSES[analysis] or diagnostic else (None, dict(status="not_requested", source=None))
        if diagnostic and (geometry["status"] != "configured" or not geometry.get("rows")):
            raise ValueError("Diagnostic plots require explicit electrode configuration")
        sources = fingerprint(conditions, geometry)
        stat = reader.path.stat()
        identity = dict(path=str(reader.path), uuid=reader.uuid, bytes=stat.st_size, mtime_ns=stat.st_mtime_ns,
                        feature_condition=reader.config["condition_name"], extraction_config=reader.config,
                        extraction_provenance=reader.provenance)
        try:
            commit = subprocess.check_output(["git", "-C", str(PROJECT), "rev-parse", "HEAD"], text=True).strip()
        except (OSError, subprocess.CalledProcessError):
            commit = None
        status = "geometry_not_configured" if "position" in ANALYSES[analysis] and pixels is None else "evaluated"
        effective = dict(schema_version=1, analysis=analysis, tag=tag or output.name, status=status,
                         created_utc=datetime.now(timezone.utc).isoformat(), conditions=conditions,
                         input=identity, geometry=geometry, selected_samples=sample_ids, selected_events=event_ids,
                         git_commit=commit, source_sha256=sources,
                         diagnostic=diagnostic,
                         reconstruction_output="event coordinates remain in memory only; no event CSV, ROOT tree or redraw cache",
                         mean_policy="arithmetic mean of finite event peak heights before analysis quality cuts",
                         template_backend="reserved; no training or template fitting run by this pipeline")
        # Two bounded-memory passes: summaries/ranges, then transient histogram counts.
        reconstruction_pixels = pixels if "position" in ANALYSES[analysis] else None
        records, validation = summarize(reader, conditions, reconstruction_pixels, sample_ids, event_ids)
        output.parent.mkdir(parents=True, exist_ok=True)
        work = Path(tempfile.mkdtemp(prefix="."+output.name+".partial_", dir=output.parent))
        internal = work/".internal"
        internal.mkdir()
        try:
            plots = FeaturePlots(work, reader, conditions, records, reconstruction_pixels, ANALYSES[analysis],
                                 diagnostic, geometry.get("rows"))
            plots.accumulate(sample_ids, event_ids)
            descriptions, entries = plots.draw()
            if {p.name for p in work.glob("*.png")} != set(descriptions):
                raise ValueError("PNG/plot description catalog mismatch")
            validation.update(status=status, histogram_entries=entries,
                              input_unchanged=reader.path.stat().st_size == stat.st_size and reader.path.stat().st_mtime_ns == stat.st_mtime_ns,
                              processing="two feature passes; at most one sample's event data plus in-memory histograms")
            if not validation["input_unchanged"]:
                raise ValueError("Input feature changed during analysis")
            if sources != fingerprint(conditions, geometry):
                raise ValueError("Analysis source or configuration changed during analysis")
            write_json(internal/"conditions.json", effective)
            write_json(internal/"validation.json", validation)
            write_json(internal/"plot_descriptions.json", dict(schema_version=1, plots=descriptions))
            human = ["# 使用条件", "", f"解析: `{analysis}`", f"状態: `{status}`", "",
                     f"入力feature: `{reader.path}`", f"feature condition: `{reader.config['condition_name']}`", "",
                     "## 入力featureの抽出条件", "", "```json", json.dumps(reader.config, ensure_ascii=False, indent=2), "```", "",
                     "## 選択したID", "", f"サンプル: {sample_ids if sample_ids is not None else '保存された全サンプル'}",
                     f"イベント: {event_ids if event_ids is not None else '保存された全イベント'}", "",
                     "## 使用したconditionと実効値", "", "```json", json.dumps(conditions, ensure_ascii=False, indent=2), "```", "",
                     "## 電極設定", "", "```json", json.dumps(geometry, ensure_ascii=False, indent=2), "```", "",
                     f"要求イベント数: {validation['events']}、サンプル数: {validation['samples']}", "",
                     "波高の平均・leading ch選択は解析品質カット前のイベント波高から計算します。",
                     "位置再構成の波高・S/N条件はイベントのleading chに適用し、弱いchの重みには追加しません。",
                     "波形の取得点からの値と平均波形からの値を混同しません。", "",
                     "入力抽出条件・コードの識別情報・詳細検証は [.internal/conditions.json](.internal/conditions.json) と [.internal/validation.json](.internal/validation.json)。"]
            (work/"CONDITIONS.md").write_text("\n".join(human)+"\n")
            guides = ["# 図の説明", "", "使用条件は [CONDITIONS.md](CONDITIONS.md)。", "",
                      "図の変更時はfeatureから解析を再実行します。再描画用データやイベント別再構成座標は保存していません。", ""]
            if not descriptions:
                guides += ["図はありません。電極設定不足などの処理状態をCONDITIONS.mdで確認してください。", ""]
            for name, spec in descriptions.items():
                guides += [f"## {name}", "", f"[{name}]({name})", ""]
                guides += [f"- {key}: {value}" for key, value in spec.items() if key != "file"]
                guides.append("")
            (work/"PLOT.md").write_text("\n".join(guides)+"\n")
            write_json(internal/"COMPLETE", dict(status=status, events=validation["events"], samples=validation["samples"]))
            if output.exists():
                raise FileExistsError(output)
            work.rename(output)
        except Exception as error:
            write_json(internal/"failure.json", dict(error=str(error), complete=False))
            raise
        print(f"Saved {status}: {output}")
        return output


def main(default_analysis=None, argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="Feature ROOT schema 2; never a raw waveform ROOT")
    parser.add_argument("--analysis", choices=ANALYSES, default=default_analysis or "xy_analysis")
    parser.add_argument("--tag")
    parser.add_argument("--output-dir", type=Path)
    parser.add_argument("--conditions-file", type=Path, default=DEFAULTS)
    parser.add_argument("--selection", help="Named event acceptance recipe; default signal8, or all_events for voltage/histograms")
    parser.add_argument("--reconstruction", default="centroid9")
    parser.add_argument("--statistics", default="standard")
    parser.add_argument("--plot", default="standard")
    parser.add_argument("--geometry", type=Path, help="Explicit config JSON/CSV; no input from results directories")
    parser.add_argument("--samples", help="Sample IDs, e.g. 0,10:20")
    parser.add_argument("--events", help="Event IDs within each sample, e.g. 0:99")
    args = parser.parse_args(argv)
    selection = args.selection or ("all_events" if ANALYSES[args.analysis] <= {"voltage", "histograms"} else "signal8")
    try:
        conditions = compose(args.conditions_file, selection, args.reconstruction, args.statistics, args.plot)
        run_analysis(args.input, args.analysis, conditions, args.tag, args.output_dir, args.geometry,
                     ids(args.samples), ids(args.events))
    except Exception as error:
        parser.exit(1, str(error)+"\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
