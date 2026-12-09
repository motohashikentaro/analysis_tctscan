#!/usr/bin/env python3
"""Apply current non-template analyses to every input Run, retaining old outputs."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import csv
from datetime import datetime, timezone
import json
from pathlib import Path
import subprocess
import sys
import threading

PROJECT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--tag', required=True)
    parser.add_argument('--jobs', type=int, default=2)
    parser.add_argument('--analyses', nargs='+', choices=('xy_analysis', 'scan_amplitude', 'propagation_scan', 'position_resolution_check', 'average_waveforms'))
    parser.add_argument('--report-dir', type=Path)
    args = parser.parse_args()
    if Path(args.tag).name != args.tag or args.tag in ('.', '..'):
        parser.error('tag must be a single directory name')
    if args.jobs < 1:
        parser.error('jobs must be positive')
    batch = args.report_dir or PROJECT/'results'/'all_runs'/args.tag
    batch.mkdir(parents=True, exist_ok=True)
    exclusions_path = PROJECT/'config/run_exclusions.json'
    exclusions = json.loads(exclusions_path.read_text())['excluded_runs'] if exclusions_path.is_file() else {}
    inputs = sorted((p for p in (PROJECT/'data').glob('*.root') if p.stem not in exclusions),
                    key=lambda p: p.stat().st_size)
    # Inspect metadata only; each analysis reads the complete waveform population.
    import ROOT
    inventory = []
    for path in inputs:
        source = ROOT.TFile.Open(str(path))
        tree = source.Get('scan_info')
        tree.SetBranchStatus('*', False)
        for name in ('x_um', 'y_um', 'nsegments', 'event_number'):
            tree.SetBranchStatus(name, True)
        points = [(round(float(r.x_um), 6), round(float(r.y_um), 6), int(r.nsegments)) for r in tree]
        event_ids = [int(r.event_number) for r in tree]
        nx, ny = (len({p[i] for p in points}) for i in (0, 1))
        inventory.append(dict(run=path.stem, input=str(path), bytes=path.stat().st_size,
                              positions=len(points), events=sum(p[2] for p in points),
                              event_ids=event_ids,
                              x_points=nx, y_points=ny, missing_xy=nx*ny-len(points),
                              kind='xy' if nx > 1 and ny > 1 else '1d'))
        source.Close()
    from analysis_quality import load_quality
    report = dict(tag=args.tag, started_utc=datetime.now(timezone.utc).isoformat(),
                  quality_profile=load_quality(), selection='All positions and all events; no CLI quality overrides',
                  template_analysis='Frozen as documented in README; not executed',
                  excluded_runs=exclusions,
                  inventory=inventory, tasks=[])
    lock = threading.Lock()

    def save():
        temp = batch/'status.json.tmp'
        temp.write_text(json.dumps(report, indent=2)+'\n')
        temp.replace(batch/'status.json')
        with (batch/'status.csv').open('w', newline='') as stream:
            fields = ['run', 'analysis', 'status', 'output', 'log', 'returncode']
            writer = csv.DictWriter(stream, fieldnames=fields, extrasaction='ignore')
            writer.writeheader()
            writer.writerows(report['tasks'])

    def execute(item):
        path = Path(item['input'])
        base = PROJECT/'results'/item['run']
        commands = []
        if item['kind'] == 'xy':
            commands.append(('xy_analysis', [sys.executable, str(PROJECT/'tools/analyze_xy.py'), '--legacy-raw', str(path), '--tag', args.tag]))
        else:
            for name in ('scan_amplitude', 'propagation_scan'):
                commands.append((name, [str(PROJECT/'bin'/name), str(path), '--tag', args.tag]))
            # Only reuse coordinates already established for this exact Run.
            pixels = base/'position_resolution_check/shared_quality15_20261205/pixels_used.csv'
            cmd = [sys.executable, str(PROJECT/'checks/position_resolution/check_position.py'), '--legacy-raw', str(path),
                   '--output-dir', str(base/'position_resolution_check'/args.tag), '--max-relative-amplitude', '0.6']
            if pixels.is_file():
                cmd.extend(['--pixels', str(pixels)])
            commands.append(('position_resolution_check', cmd))
        commands.append(('average_waveforms', [str(PROJECT/'bin/average_waveforms'), str(path),
                                              '--events', ','.join(map(str, item['event_ids'])), '--tag', args.tag]))
        if args.analyses:
            commands = [(name, cmd) for name, cmd in commands if name in args.analyses]
        for name, command in commands:
            output = base/name/args.tag
            log = batch/f"{item['run']}_{name}.log"
            task = dict(run=item['run'], analysis=name, command=command, output=str(output),
                        log=str(log), status='running', returncode=None)
            with lock:
                report['tasks'].append(task)
                save()
            print(f"START {item['run']} {name}", flush=True)
            try:
                if (output/'COMPLETE').is_file():
                    task['status'] = 'already_complete'
                    task['returncode'] = 0
                else:
                    with log.open('w') as stream:
                        result = subprocess.run(command, cwd=PROJECT, stdout=stream, stderr=subprocess.STDOUT)
                    task['returncode'] = result.returncode
                    task['status'] = 'complete' if result.returncode == 0 and (output/'COMPLETE').is_file() else 'failed'
                if task['status'] != 'failed':
                    task['result'] = (output/'COMPLETE').read_text().strip()
                    task['plot_guides_present'] = all((output/n).is_file() for n in ('PLOTS.md', 'plot_descriptions.json'))
            except Exception as exc:
                task.update(status='failed', error=str(exc))
            with lock:
                save()
            print(f"{task['status'].upper()} {item['run']} {name}", flush=True)

    save()
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        for future in as_completed([pool.submit(execute, item) for item in inventory]):
            future.result()
    report['finished_utc'] = datetime.now(timezone.utc).isoformat()
    report['status'] = 'failed' if any(t['status'] == 'failed' for t in report['tasks']) else 'complete'
    save()
    print(f"Batch {report['status']}: {batch}", flush=True)
    return int(report['status'] == 'failed')


if __name__ == '__main__':
    if '--legacy-raw' in sys.argv:
        sys.argv.remove('--legacy-raw')
        sys.exit(main())
    from analyze_all_features import main as feature_main
    sys.exit(feature_main())
