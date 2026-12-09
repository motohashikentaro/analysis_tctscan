"""Batch feature analyses. No raw extraction, automatic geometry or result inputs."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
from pathlib import Path
import subprocess
import sys

from feature_reader import FeatureReader
from feature_analysis_conditions import compose, DEFAULTS, PROJECT
from analyze_features import ANALYSES, write_json


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-dir", type=Path, default=PROJECT/"data/features")
    parser.add_argument("--feature-condition", default="linear_cfd50_v1")
    parser.add_argument("--tag", required=True)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--analyses", nargs="+", choices=ANALYSES)
    parser.add_argument("--conditions-file", type=Path, default=DEFAULTS)
    parser.add_argument("--selection", help="Explicit override for every analysis; otherwise use each analysis default")
    parser.add_argument("--reconstruction", default="centroid9")
    parser.add_argument("--statistics", default="standard")
    parser.add_argument("--plot", default="standard")
    parser.add_argument("--allow-partial-input", action="store_true")
    parser.add_argument("--report-dir", type=Path)
    parser.add_argument("--results-dir", type=Path, default=PROJECT/"results")
    args = parser.parse_args(argv)
    if args.jobs < 1 or not args.tag or Path(args.tag).name != args.tag or args.tag in (".", ".."):
        parser.error("Invalid jobs or tag")
    try:
        conditions = compose(args.conditions_file, args.selection or "signal8", args.reconstruction, args.statistics, args.plot)
        excluded = json.loads((PROJECT/"config/run_exclusions.json").read_text())["excluded_runs"]
        tasks, seen = [], set()
        for path in sorted(args.input_dir.glob("*.root")):
            with FeatureReader(path) as reader:
                if reader.config["condition_name"] != args.feature_condition or reader.run in excluded:
                    continue
                if reader.run in seen:
                    raise ValueError(f"Duplicate feature input for Run: {reader.run}")
                if not args.allow_partial_input and not reader.provenance["all_input_events"]:
                    raise ValueError(f"Partial feature input requires --allow-partial-input: {path}")
                seen.add(reader.run)
                positions = [s["position"] for s in reader.samples.values()]
                xy = len({p[0] for p in positions}) > 1 and len({p[1] for p in positions}) > 1
                analyses = args.analyses or (["xy_analysis"] if xy else ["scan_amplitude", "propagation_scan", "position_resolution_check"])
                for analysis in analyses:
                    tasks.append(dict(input=str(path.resolve()), run=reader.run, analysis=analysis,
                                      output=str(args.results_dir.absolute()/reader.run/analysis/args.tag), status="pending",
                                      selection=args.selection or ("all_events" if ANALYSES[analysis] <= {"voltage", "histograms"} else "signal8")))
        if not tasks:
            raise ValueError("No matching feature input; extract feature ROOT files first")
        report = (args.report_dir or args.results_dir/"all_runs"/args.tag).absolute()
        if report.exists():
            raise FileExistsError(report)
        for task in tasks:
            if Path(task["output"]).exists():
                raise FileExistsError(task["output"])
        report.mkdir(parents=True)
        internal = report/".internal"
        internal.mkdir()
        state = dict(conditions=conditions, feature_condition=args.feature_condition, excluded_runs=excluded, tasks=tasks,
                     input_directory=str(args.input_dir.resolve()), jobs=args.jobs, allow_partial_input=args.allow_partial_input,
                     selection_override=args.selection)
        def save():
            write_json(internal/"status.json.tmp", state)
            (internal/"status.json.tmp").replace(internal/"status.json")
        save()
        def execute(task):
            command = [sys.executable, str(PROJECT/"tools/analyze_features.py"), task["input"], "--analysis", task["analysis"],
                       "--tag", args.tag, "--output-dir", task["output"], "--conditions-file", str(args.conditions_file), "--reconstruction", args.reconstruction,
                       "--statistics", args.statistics, "--plot", args.plot]
            command += ["--selection", task["selection"]]
            with (internal/f"{task['run']}_{task['analysis']}.log").open("w") as log:
                completed = subprocess.run(command, cwd=PROJECT, stdout=log, stderr=subprocess.STDOUT)
            marker = Path(task["output"])/".internal/COMPLETE"
            return dict(returncode=completed.returncode,
                        status="complete" if completed.returncode == 0 and marker.is_file() else "failed",
                        calculation_status=json.loads(marker.read_text())["status"] if marker.is_file() else None,
                        command=command)
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            futures = {pool.submit(execute, task): task for task in tasks}
            for future in as_completed(futures):
                task = futures[future]
                try:
                    task.update(future.result())
                except Exception as error:
                    task.update(status="failed", error=str(error))
                save()
                print(task["run"], task["analysis"], task["status"], flush=True)
        state["status"] = "failed" if any(t["status"] == "failed" for t in tasks) else "complete"
        save()
        human = {k: v for k, v in state.items() if k != "tasks"}
        human["task_conditions"] = [{k: t[k] for k in ("run", "analysis", "selection")} for t in tasks]
        (report/"CONDITIONS.md").write_text("# バッチ条件\n\n```json\n"+json.dumps(human, ensure_ascii=False, indent=2)+"\n```\n")
        (report/"PLOT.md").write_text("# 子解析の図\n\n親ディレクトリには図を生成しません。\n\n"+"\n".join(f"- {t['run']} / {t['analysis']}: {t['status']} ({t.get('calculation_status')}) — {t['output']}" for t in tasks)+"\n")
        if state["status"] == "complete":
            write_json(internal/"COMPLETE", dict(status="complete", tasks=len(tasks)))
        return int(state["status"] != "complete")
    except Exception as error:
        parser.exit(1, str(error)+"\n")


if __name__ == "__main__":
    raise SystemExit(main())
