#!/usr/bin/env python3
"""Reconcile batch results and verify full input coverage as outputs finish."""
import argparse
import csv
from datetime import datetime, timezone
import json
from pathlib import Path
import time

PROJECT = Path(__file__).resolve().parents[1]


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def verify(output, analysis, item, quality):
    directories = [output]
    if analysis == 'xy_analysis':
        directories += [output/n for n in ('position_resolution', 'propagation', 'voltage_maps')]
    for directory in directories:
        for filename in ('COMPLETE', 'conditions.json', 'PLOTS.md', 'plot_descriptions.json'):
            assert (directory/filename).is_file(), str(directory/filename)
        conditions = json.loads((directory/'conditions.json').read_text())
        assert conditions['quality_profile'] == quality, str(directory)
    if analysis == 'average_waveforms':
        selected = json.loads((output/'conditions.json').read_text())['resolved_selection']
        assert len(selected) == item['positions']
        assert sum(r['n_used'] for r in selected) == item['events']
        summary = rows(output/'summary.csv')
        assert len(summary) == 4*item['positions']
        assert sum(int(r['n_used']) for r in summary) == 4*item['events']
    elif analysis == 'scan_amplitude':
        assert len(rows(output/'position_values.csv')) == item['positions']
    else:
        position = output/'position_resolution' if analysis == 'xy_analysis' else output
        if analysis in ('xy_analysis', 'position_resolution_check'):
            points = rows(position/'point_features.csv')
            assert len(points) == item['positions']
            assert sum(int(r['n_requested']) for r in points) == item['events']
        if analysis in ('xy_analysis', 'propagation_scan'):
            propagation = output/'propagation' if analysis == 'xy_analysis' else output
            points = rows(propagation/'position_values.csv')
            channels = rows(propagation/'channel_position_values.csv')
            assert len(points) == item['positions']
            assert sum(int(r['n_requested']) for r in points) == item['events']
            assert len(channels) == 4*item['positions']
            assert sum(int(r['n_requested']) for r in channels) == 4*item['events']


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('batch', type=Path)
    parser.add_argument('--summary-prefix', default='summary')
    args = parser.parse_args()
    checked = {}
    while True:
        main_report = json.loads((args.batch/'status.json').read_text())
        average_report = json.loads((args.batch/'averages/status.json').read_text())
        finished = all('finished_utc' in r for r in (main_report, average_report))
        exclusions_path = PROJECT/'config/run_exclusions.json'
        exclusions = json.loads(exclusions_path.read_text())['excluded_runs'] if exclusions_path.is_file() else {}
        results = []
        for item in main_report['inventory']:
            if item['run'] in exclusions:
                continue
            names = ['xy_analysis', 'average_waveforms'] if item['kind'] == 'xy' else [
                'scan_amplitude', 'propagation_scan', 'position_resolution_check', 'average_waveforms']
            for name in names:
                output = PROJECT/'results'/item['run']/name/main_report['tag']
                record = dict(run=item['run'], analysis=name, output=str(output), status='pending', detail='')
                if (output/'COMPLETE').is_file():
                    key = str(output)
                    if key not in checked:
                        try:
                            verify(output, name, item, main_report['quality_profile'])
                            checked[key] = ('verified', (output/'COMPLETE').read_text().strip())
                        except Exception as exc:
                            checked[key] = ('verification_failed', str(exc))
                    record['status'], record['detail'] = checked[key]
                elif name == 'xy_analysis' and item['missing_xy']:
                    record.update(status='unsupported_incomplete_grid',
                                  detail=f"{item['missing_xy']} unmeasured XY points; existing map implementation rejects incomplete grids. Geometry/features retained in partial directory.")
                else:
                    attempts = [t for r in (main_report, average_report) for t in r['tasks']
                                if t['run'] == item['run'] and t['analysis'] == name]
                    if any(t['status'] == 'running' for t in attempts):
                        record['status'] = 'running'
                    elif finished:
                        record['status'] = 'failed'
                results.append(record)
        states = [r['status'] for r in results]
        report = dict(updated_utc=datetime.now(timezone.utc).isoformat(),
                      status=('finished_with_limitations' if any(s != 'verified' for s in states) else 'complete') if finished else 'running',
                      verified=states.count('verified'), total=len(results),
                      runs=len({r['run'] for r in results}), excluded_runs=exclusions,
                      template_analysis=main_report['template_analysis'],
                      verification='Full position/event coverage and shared quality snapshots; all result/child completion markers and plot guides',
                      results=results)
        temporary = args.batch/(args.summary_prefix+'.json.tmp')
        temporary.write_text(json.dumps(report, indent=2)+'\n')
        temporary.replace(args.batch/(args.summary_prefix+'.json'))
        with (args.batch/(args.summary_prefix+'.csv')).open('w', newline='') as stream:
            writer = csv.DictWriter(stream, fieldnames=list(results[0]))
            writer.writeheader()
            writer.writerows(results)
        print(f"{report['updated_utc']} {report['status']}: {report['verified']}/{report['total']} verified", flush=True)
        if finished:
            break
        time.sleep(30)


if __name__ == '__main__':
    import sys
    if '--legacy-raw' in sys.argv:
        sys.argv.remove('--legacy-raw')
        main()
    else:
        from watch_feature_runs import main as feature_main
        raise SystemExit(feature_main())
