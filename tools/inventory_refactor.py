"""Read-only local inventory; write new manifests, without transfer or cleanup.

Large payloads are inspected by stat only. Small control files are hashed to
preserve provenance; this is NOT an end-to-end backup verification manifest.
"""
import argparse
from collections import Counter, defaultdict
import csv
from datetime import datetime, timezone
import hashlib
import heapq
import json
import os
from pathlib import Path
import stat
import subprocess

PROJECT = Path(__file__).resolve().parents[1]
ROOTS = ("results", "data", "build", "review", "external", "bin")


def git(*args):
    return subprocess.check_output(["git", "-C", str(PROJECT), *args], text=True).strip()


def category(path):
    special = {"features.csv": "legacy_event_features", "reconstruction.csv": "event_reconstruction",
               "all_channels_delay.csv": "event_cfd_all", "propagation_delay.csv": "event_cfd_leading",
               "averages.root": "average_waveforms", "pixels_used.csv": "electrode_coordinates",
               "electrode_candidates.csv": "electrode_candidates", "COMPLETE": "completion_marker"}
    if path.name in special:
        return special[path.name]
    if "waveforms" in path.parts and path.suffix == ".csv":
        return "average_waveform_csv"
    if path.suffix == ".png":
        return "human_figure"
    if path.suffix in (".json", ".md", ".log", ".template"):
        return "conditions_guides_or_logs"
    return path.suffix or "other"


def read_json(path):
    try:
        if path.stat().st_size > 2 * 1024**2:
            return None
        return json.loads(path.read_text())
    except (OSError, ValueError, UnicodeError):
        return None


def write_rows(path, rows, fields):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", required=True, type=Path)
    args = parser.parse_args()
    output = args.output_dir.absolute()
    if output.exists():
        parser.error("Inventory output must be a new directory")
    # Keep this tool incapable of writing into payload or source trees.
    if output.parent != PROJECT / "build":
        parser.error("Inventory output must be a direct child of the local build directory")
    snapshot = dict(created_utc=datetime.now(timezone.utc).isoformat(), project=str(PROJECT),
                    git_commit=git("rev-parse", "HEAD"), git_status=git("status", "--porcelain"),
                    scope="local files only; no server access, transfer, deletion or analysis execution",
                    verification="stat inventory plus SHA256 of small control files only; payload content unverified")
    output.mkdir()
    aggregates = defaultdict(lambda: dict(files=0, logical_bytes=0, allocated_bytes=0))
    partials = defaultdict(lambda: dict(files=0, logical_bytes=0, allocated_bytes=0))
    conditions, markers, png_dirs = set(), set(), set()
    largest, warnings = [], []
    build_copies = []
    fields = ["path", "kind", "logical_bytes", "allocated_bytes", "mtime_ns", "category", "partial_root", "sha256", "link_target"]
    with (output / "files.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        for root_name in ROOTS:
            root = PROJECT / root_name
            for parent, dirs, files in os.walk(root, followlinks=False):
                dirs[:] = sorted(d for d in dirs if Path(parent) / d != output and d != ".git")
                for name in sorted(dirs + files):
                    path = Path(parent) / name
                    rel = path.relative_to(PROJECT)
                    try:
                        st = path.lstat()
                        kind = "file" if stat.S_ISREG(st.st_mode) else "directory" if stat.S_ISDIR(st.st_mode) else "symlink" if stat.S_ISLNK(st.st_mode) else "special"
                        partial_root = next((str(Path(*rel.parts[:i+1])) for i,p in enumerate(rel.parts)
                                             if ".partial" in p), "")
                        digest = ""
                        is_control = path.suffix in (".json", ".md", ".template") or path.name == "COMPLETE"
                        if kind == "file" and is_control and st.st_size <= 2 * 1024**2:
                            digest = hashlib.sha256(path.read_bytes()).hexdigest()
                        writer.writerow(dict(path=str(rel), kind=kind, logical_bytes=st.st_size,
                                             allocated_bytes=st.st_blocks*512, mtime_ns=st.st_mtime_ns,
                                             category=category(rel), partial_root=partial_root, sha256=digest,
                                             link_target=os.readlink(path) if kind == "symlink" else ""))
                        if kind != "file":
                            continue
                        for key in ((root_name, "(all)"), (root_name, category(rel))):
                            row = aggregates[key]
                            row["files"] += 1
                            row["logical_bytes"] += st.st_size
                            row["allocated_bytes"] += st.st_blocks*512
                        if partial_root:
                            row = partials[partial_root]
                            row["files"] += 1
                            row["logical_bytes"] += st.st_size
                            row["allocated_bytes"] += st.st_blocks*512
                        heapq.heappush(largest, (st.st_size, str(rel)))
                        if len(largest) > 20:
                            heapq.heappop(largest)
                        if root_name == "results":
                            if path.name == "conditions.json": conditions.add(path.parent)
                            if path.name == "COMPLETE": markers.add(path.parent)
                            if path.suffix == ".png": png_dirs.add(path.parent)
                        if root_name == "build" and path.suffix in (".py", ".cpp", ".h", ".sh"):
                            build_copies.append(str(rel))
                    except OSError as error:
                        warnings.append(dict(path=str(rel), error=str(error)))
    totals = [dict(root=k[0], category=k[1], **v) for k,v in sorted(aggregates.items())]
    write_rows(output / "sizes.csv", totals, ["root", "category", "files", "logical_bytes", "allocated_bytes"])
    partial_rows = [dict(path=k, **v,
                         proposed_action="discardable_unfinished_but_no_deletion_now" if k.startswith("results/") else "review_build_artifact; no_deletion_now",
                         included_in=k.split("/")[0], content_verified=False) for k,v in sorted(partials.items())]
    write_rows(output / "partial_candidates.csv", partial_rows,
               ["path", "files", "logical_bytes", "allocated_bytes", "proposed_action", "included_in", "content_verified"])
    result_rows = []
    for path in sorted(conditions | markers | png_dirs):
        rel = path.relative_to(PROJECT)
        data = read_json(path / "conditions.json") or {}
        partial = any(".partial" in p for p in rel.parts)
        marker = (path / "COMPLETE").read_text().strip() if path in markers else ""
        state = "unfinished_parent" if partial else "completion_marker_present" if marker else "no_marker; content_unverified"
        result_rows.append(dict(path=str(rel), state=state, completion=marker,
                                conditions_present=path in conditions,
                                analysis=data.get("analysis", ""),
                                quality_profile=json.dumps(data.get("quality_profile"), ensure_ascii=False),
                                options=json.dumps(data.get("options"), ensure_ascii=False),
                                content_verified=False, proposed_action="archive_as_part_of_entire_results"))
    write_rows(output / "result_sets.csv", result_rows,
               ["path", "state", "completion", "conditions_present", "analysis", "quality_profile", "options", "content_verified", "proposed_action"])
    # Evidence locations for output assumptions, result references and terminology.
    evidence = []
    sources = []
    source_roots = ("app", "include", "src", "tools", "checks", "tests", "config", "docs")
    paths = [PROJECT / p for p in ("README.md", "AGENTS.md", "Makefile", ".gitignore")]
    for name in source_roots:
        paths.extend(p for p in (PROJECT / name).rglob("*") if p.is_file() and "__pycache__" not in p.parts)
    for path in sorted(paths):
        rel = str(path.relative_to(PROJECT))
        if path.suffix not in (".py", ".cpp", ".h", ".md", ".json", ".csv") and path.name not in ("Makefile", ".gitignore"):
            continue
        content = path.read_bytes()
        sources.append(dict(path=rel, bytes=len(content), sha256=hashlib.sha256(content).hexdigest()))
        if path.suffix in (".csv", ".json"):
            continue
        for i,line in enumerate(content.decode("utf-8").splitlines(), 1):
            tags = [name for name,tokens in {
                "legacy_terms": ("segment", "shot", "ショット", "セグメント"),
                "result_path_dependency": ("results/", "results'", 'results"', "pixels_used.csv"),
                "output_layout": ("conditions.json", "plot_descriptions.json", "COMPLETE", "PLOTS.md"),
                "event_csv": ("features.csv", "reconstruction.csv", "all_channels_delay.csv", "propagation_delay.csv"),
            }.items() if any(token in line for token in tokens)]
            if tags:
                evidence.append(dict(path=rel, line=i, tags=";".join(tags), text=line.strip()))
    write_rows(output / "source_snapshot.csv", sources, ["path", "bytes", "sha256"])
    write_rows(output / "source_evidence.csv", evidence, ["path", "line", "tags", "text"])
    snapshot.update(totals=[r for r in totals if r["category"] == "(all)"],
                    partial_candidates=partial_rows,
                    largest_files=[dict(path=p, logical_bytes=n) for n,p in sorted(largest, reverse=True)],
                    build_source_copies=build_copies, inventory_warnings=warnings,
                    result_directory_states=dict(Counter(r["state"] for r in result_rows)),
                    completion_markers=dict(Counter(r["completion"] for r in result_rows if r["completion"])))
    (output / "summary.json").write_text(json.dumps(snapshot, ensure_ascii=False, indent=2) + "\n")
    print(json.dumps(dict(output=str(output), totals=snapshot["totals"],
                          partial_directories=len(partial_rows), warnings=warnings), ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
