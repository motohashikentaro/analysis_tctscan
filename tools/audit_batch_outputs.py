#!/usr/bin/env python3
"""Inventory batch artifacts without reading large payloads or changing results."""
import argparse
import csv
from collections import defaultdict
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import stat
import subprocess

PROJECT = Path(__file__).resolve().parents[1]


def category(p):
    n = p.name
    special = {'features.csv': 'event_features', 'reconstruction.csv': 'event_reconstruction',
               'all_channels_delay.csv': 'event_cfd_all', 'propagation_delay.csv': 'event_cfd_leading',
               'averages.root': 'average_root'}
    if n in special:
        return special[n]
    if 'waveforms' in p.parts and p.suffix in ('.csv', '.png'):
        return 'average_csv' if p.suffix == '.csv' else 'average_png'
    if n == 'COMPLETE': return 'completion_markers'
    if n in ('PLOTS.md', 'plot_descriptions.json'): return 'plot_guides'
    if p.suffix == '.log': return 'logs'
    if p.suffix == '.root': return 'statistics_root'
    if p.suffix == '.png': return 'analysis_png'
    if p.suffix == '.csv': return 'statistics_geometry_progress_csv'
    if p.suffix == '.json': return 'conditions_geometry_progress_json'
    return 'other'


def aggregate(records, keys):
    values = defaultdict(lambda: dict(files=0, bytes=0, allocated_bytes=0))
    for r in records:
        key = tuple(r[k] for k in keys)
        v = values[key]
        v['files'] += 1
        v['bytes'] += r['bytes']
        v['allocated_bytes'] += r['allocated_bytes']
    return [dict(zip(keys, k), **v) for k, v in sorted(values.items(), key=lambda x: -x[1]['allocated_bytes'])]


def write_csv(path, records):
    if not records: return
    with path.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--tag', required=True)
    parser.add_argument('--output-dir', required=True, type=Path)
    args = parser.parse_args()
    output = args.output_dir.resolve()
    if output.exists(): parser.error('Audit destination must be new')
    records, directories, others, symlinks = [], [], [], []
    source = PROJECT/'results'
    batch = source/'all_runs'/args.tag
    verification = json.loads((batch/'independent_verification.json').read_text())['runs']
    summary = json.loads((batch/'active_summary.json').read_text())
    complete_status = {r['output']: r for r in summary['results']}
    completed_bases = [(Path(k), v) for k, v in complete_status.items()]
    parent_match = {}
    for root, dirs, files in os.walk(source, followlinks=False):
        parent = Path(root)
        rel = parent.relative_to(source)
        parts = rel.parts
        selected = args.tag in parts or any(x.startswith('.'+args.tag+'.partial_') for x in parts)
        if selected:
            directories.append(dict(path=str(parent.relative_to(PROJECT)), allocated_bytes=parent.stat().st_blocks*512))
        for name in files:
            p = parent/name
            st = p.lstat()
            if stat.S_ISLNK(st.st_mode):
                symlinks.append(str(p)); continue
            if not stat.S_ISREG(st.st_mode): continue
            if not selected:
                others.append((st.st_size, st.st_blocks*512)); continue
            run = parts[0] if parts and parts[0].startswith('scan_') else '(batch_metadata)'
            partial = any(x.startswith('.'+args.tag+'.partial_') for x in parts)
            state = 'partial' if partial else 'complete'
            analysis = parts[1] if run != '(batch_metadata)' else parts[0]
            if analysis == 'xy_analysis':
                tail = next((i+1 for i,x in enumerate(parts) if x == args.tag or x.startswith('.'+args.tag+'.partial_')), len(parts))
                child = parts[tail] if tail < len(parts) else '(parent)'
                child = 'position_resolution' if child.startswith('.position_resolution.partial_') else child
                analysis += '/'+child
            if run == '(batch_metadata)': state = 'metadata'
            if parent not in parent_match:
                parent_match[parent] = next((v for k,v in completed_bases if parent.is_relative_to(k)), None)
            matched = parent_match[parent]
            if matched:
                result_status = matched['detail']
            elif partial:
                result_status = 'unfinished_or_failed; not a finalized result'
            else:
                result_status = 'batch_metadata_or_excluded_run'
            records.append(dict(path=str(p.relative_to(PROJECT)), run=run, analysis=analysis,
                                state=state, result_status=result_status,
                                independent_verification=verification.get(run,{}).get('status','not_recorded_or_not_applicable'),
                                category=category(p), bytes=st.st_size, allocated_bytes=st.st_blocks*512,
                                mtime_ns=st.st_mtime_ns, device=st.st_dev, inode=st.st_ino, links=st.st_nlink))
    changed = []
    for r in records:
        st = (PROJECT/r['path']).stat()
        if (st.st_size,st.st_mtime_ns) != (r['bytes'],r['mtime_ns']): changed.append(r['path'])
    assert not changed, f'Files changed during inventory: {changed}'
    assert len({(r['device'],r['inode']) for r in records}) == len(records), 'Hardlink accounting needs review'
    assert not symlinks, 'Symlinks need explicit review'
    file_total = sum(r['allocated_bytes'] for r in records)
    dir_total = sum(r['allocated_bytes'] for r in directories)
    roots = []
    for d in directories:
        p = PROJECT/d['path']
        if p.name == args.tag or p.name.startswith('.'+args.tag+'.partial_'): roots.append(p)
    # Only topmost selected roots; child staging names are not new batch roots.
    roots = [p for p in roots if not any(q != p and p.is_relative_to(q) for q in roots)]
    du = subprocess.run(['du','-s','-B1',*[str(p) for p in roots]], check=True, capture_output=True, text=True)
    du_total = sum(int(line.split()[0]) for line in du.stdout.splitlines())
    assert file_total+dir_total == du_total, (file_total,dir_total,du_total)
    payload = dict(tag=args.tag, created_utc=datetime.now(timezone.utc).isoformat(), unit='GiB = 2^30 bytes',
                   scope='results paths containing the exact tag or .TAG.partial_*; includes excluded Run attempts, geometry check, logs and restart records; excludes input data, older tags, build tests and this audit',
                   files=len(records),bytes=sum(r['bytes'] for r in records),allocated_file_bytes=file_total,
                   allocated_directory_bytes=dir_total,du_allocated_bytes=du_total,
                   older_or_other_results=dict(files=len(others),bytes=sum(v[0] for v in others),allocated_bytes=sum(v[1] for v in others)),
                   input_root_files=[dict(path=str(p.relative_to(PROJECT)),bytes=p.stat().st_size,allocated_bytes=p.stat().st_blocks*512) for p in sorted((PROJECT/'data').glob('*.root'))],
                   verification=dict(unchanged_during_scan=not changed,unique_inodes=True,symlinks=symlinks,du_matches=True,large_csv_contents_not_fully_read=True),
                   analysis_state=summary['status'],completed_checks=summary['verified'],expected_checks=summary['total'])
    output.mkdir(parents=True)
    (output/'summary.json').write_text(json.dumps(payload,indent=2)+'\n')
    write_csv(output/'files.csv',records)
    for name,keys in [('by_category',['category']),('by_run',['run']),('by_analysis',['analysis']),('by_state',['state']),('by_run_category',['run','category']),('by_category_state',['category','state']),('by_basename',['category'])]:
        if name == 'by_basename':
            named = [dict(r, filename=Path(r['path']).name) for r in records]
            write_csv(output/(name+'.csv'), aggregate(named,['filename']))
            continue
        write_csv(output/(name+'.csv'),aggregate(records,keys))
    write_csv(output/'largest_files.csv',sorted(records,key=lambda r:-r['allocated_bytes'])[:50])
    print(json.dumps(payload,indent=2))
    print('CATEGORIES',json.dumps(aggregate(records,['category'])))
    print('RUNS',json.dumps(aggregate(records,['run'])))


if __name__ == '__main__': main()
