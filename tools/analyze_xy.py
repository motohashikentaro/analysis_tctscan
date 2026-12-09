#!/usr/bin/env python3
"""Run non-template XY analyses with fresh electrode detection and shared quality cuts."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
from datetime import datetime, timezone

PROJECT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT/'checks/position_resolution'))
from xy_support import read_csv, propagation_outputs, annotate_root_maps


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input', type=Path)
    parser.add_argument('--tag', default='shared_quality15_xy')
    parser.add_argument('--output-dir', type=Path, help='Default: results/RUN/xy_analysis/TAG')
    parser.add_argument('--segments', help='Inclusive event indices per position, e.g. 0:99; default all')
    parser.add_argument('--readout-channels', default='1,2,3,4', help='Channels to locate; 1..4, distinct')
    parser.add_argument('--cfd-fraction', type=float, default=.5)
    parser.add_argument('--max-relative-amplitude', type=float, default=.6, help='Electrode candidate local suppression threshold; 0 disables')
    for flag in ('min-amplitude-mv', 'threshold-mv', 'min-snr', 'min-valid',
                 'baseline-window-ns', 'signal-window-ns'):
        parser.add_argument('--'+flag, help='Override shared quality defaults for this run')
    args = parser.parse_args()
    if not args.input.is_file(): parser.error('Input ROOT file not found')
    if not args.tag or Path(args.tag).name != args.tag or args.tag in ('.', '..'):
        parser.error('tag must be a single directory name')
    if not 0 < args.cfd_fraction < 1: parser.error('CFD fraction must be between 0 and 1')
    output = (args.output_dir or PROJECT/'results'/args.input.stem/'xy_analysis'/args.tag).absolute()
    if output.exists(): parser.error(f'Output already exists: {output}')
    from analysis_quality import load_quality
    from check_position import fingerprint
    sources = fingerprint()
    sources[str(Path(__file__).relative_to(PROJECT))] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    started = datetime.now(timezone.utc).isoformat()
    output.parent.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix=f'.{output.name}.partial_', dir=output.parent))
    commands = []

    def run(name, command):
        commands.append(command)
        print(f'Running {name}', flush=True)
        with (work/(name+'.log')).open('w') as log:
            subprocess.run(command, check=True, cwd=PROJECT, stdout=log, stderr=subprocess.STDOUT)

    shared = []
    for key in ('segments', 'min_amplitude_mv', 'min_snr', 'min_valid', 'baseline_window_ns', 'signal_window_ns'):
        value = getattr(args, key)
        if value is not None: shared.extend(['--'+key.replace('_', '-'), str(value)])
    position = work/'position_resolution'
    position_command = [sys.executable, str(PROJECT/'checks/position_resolution/check_position.py'),
                        '--legacy-raw', str(args.input.absolute()), '--auto-pixels', '--readout-channels', args.readout_channels,
                        '--max-relative-amplitude', str(args.max_relative_amplitude), '--output-dir', str(position), *shared]
    if args.threshold_mv is not None: position_command += ['--threshold-mv', args.threshold_mv]
    run('position_resolution', position_command)
    geometry = json.loads((position/'geometry.json').read_text())
    candidates = read_csv(position/'electrode_candidates.csv')
    for candidate in candidates:
        for key in ('x_um', 'y_um', 'x_low_um', 'x_high_um', 'y_low_um', 'y_high_um'):
            candidate[key] = float(candidate[key]) if candidate[key] else None
        for key in ('candidate_id', 'readout_channel'):
            candidate[key] = int(candidate[key])
    propagation = work/'propagation'
    run('propagation', [str(PROJECT/'bin/propagation_xy_maps'), str(args.input.absolute()),
                        '--output-dir', str(propagation), '--cfd-fraction', str(args.cfd_fraction), *shared])
    propagation_outputs(propagation, candidates)
    voltage = work/'voltage_maps'
    # Averaging/voltage maps deliberately keep all selected events, without performance cuts.
    average_flags = []
    for key in ('segments', 'baseline_window_ns', 'signal_window_ns'):
        value = getattr(args, key)
        if value is not None: average_flags.extend(['--'+key.replace('_', '-'), str(value)])
    run('voltage_maps', [str(PROJECT/'bin/scan_xy_maps'), str(args.input.absolute()), '--output-dir', str(voltage), *average_flags])
    annotate_root_maps(voltage/'maps.root', voltage, candidates)
    definitions = dict(analysis='xy_analysis', input=str(args.input.absolute()), quality_profile=load_quality(),
                       created_utc=started,
                       options={k: str(v) if isinstance(v, Path) else v for k, v in vars(args).items()},
                       source_sha256=sources, commands=commands,
                       template_analysis='frozen; neither modified nor executed by this pipeline',
                       status='evaluated' if geometry['automatic_assignment']['complete'] else 'geometry_unresolved',
                       geometry=geometry, child_conditions=['position_resolution/conditions.json', 'propagation/conditions.json', 'voltage_maps/conditions.json'],
                       output_path_note='Subprocess commands and child conditions record staging paths at execution; child directories are finalized under this output directory')
    (work/'conditions.json').write_text(json.dumps(definitions, indent=2, allow_nan=False)+'\n')
    from plot_descriptions import write_plot_descriptions
    # C++ children finalize before supplemental XY histograms are drawn. Refresh
    # their guides after all additions, then write the parent navigation guide.
    for child in (position, propagation, voltage):
        write_plot_descriptions(child)
    write_plot_descriptions(work)
    (work/'COMPLETE').write_text(definitions['status']+'\n')
    if output.exists(): raise FileExistsError(output)
    work.rename(output)
    print(f'Saved {definitions["status"]}: {output}')
    if definitions['status'] != 'evaluated':
        print('Readout assignment ambiguous: geometry diagnostics and CFD/voltage outputs saved; no position reconstruction was run.')


if __name__ == '__main__':
    if '--legacy-raw' in sys.argv:
        sys.argv.remove('--legacy-raw')
        main()
    else:
        from analyze_features import main as feature_main
        raise SystemExit(feature_main(default_analysis='xy_analysis'))
