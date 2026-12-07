"""Independently reconcile completed XY pipeline outputs against raw event CSVs."""
import csv
import json
import math
from pathlib import Path
import statistics
import sys

import ROOT


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def verify(directory):
    directory = Path(directory)
    metadata = json.loads((directory/'conditions.json').read_text())
    assert (directory/'COMPLETE').read_text().strip() == metadata['status']
    assert all('peak_timing' not in ' '.join(command) for command in metadata['commands'])
    # Check all 4 independent channels, including points failing min_valid.
    propagation = directory/'propagation'
    summaries = read(propagation/'channel_position_values.csv')
    indexed = {(r['event_number'], r['channel']): r for r in summaries}
    leading = {r['event_number']: r['leading_channel'] for r in read(propagation/'position_values.csv')}
    expected = {key: 0 for key in ('leading', 'all_channels', 'C1', 'C2', 'C3', 'C4')}
    expected_sums = {key: dict(x=0., y=0., voltage=0., delay=0.) for key in expected}
    import itertools
    with (propagation/'all_channels_delay.csv').open() as f:
        # Source CSV is grouped by position; reconcile per-position per-channel
        # statistics independently without retaining the full run in memory.
        for event, group in itertools.groupby(csv.DictReader(f), lambda r: r['event_number']):
            times = {str(ch): [] for ch in range(1, 5)}
            for r in group:
                if r['valid'] == '1': times[r['channel']].append(float(r['delay_ns']))
            for ch, values in times.items():
                row = indexed[event, ch]
                assert len(values) == int(row['n_valid'])
                if values:
                    assert math.isclose(float(row['mean_delay_ns']), statistics.mean(values), abs_tol=1e-10)
                if len(values) > 1:
                    assert math.isclose(float(row['stddev_ns']), statistics.stdev(values), abs_tol=1e-10)
                if row['graph_valid'] != '1': continue
                expected['C'+ch] += len(values); expected['all_channels'] += len(values)
                if ch == leading[event]: expected['leading'] += len(values)
                selections = ['C'+ch, 'all_channels'] + (['leading'] if ch == leading[event] else [])
                for selection in selections:
                    for a in 'xy': expected_sums[selection][a] += len(values)*float(row[a+'_um'])
                    expected_sums[selection]['voltage'] += len(values)*float(row['amplitude_mV'])
                    expected_sums[selection]['delay'] += sum(values)
    root = ROOT.TFile(str(propagation/'xy_histograms.root'))
    for selection, count in expected.items():
        for axis in ('x', 'y', 'voltage'):
            h = root.Get(f'delay_vs_{axis}_{selection}')
            assert h.GetEntries() == count
            assert h.Integral() == count, 'No selected event may disappear into under/overflow'
            if count:
                assert math.isclose(h.GetMean(1), expected_sums[selection][axis]/count, abs_tol=1e-9)
                assert math.isclose(h.GetMean(2), expected_sums[selection]['delay']/count, abs_tol=1e-9)
            assert bool(h.GetListOfFunctions().GetSize()) == (axis != 'voltage' and bool(metadata['geometry']['automatic_assignment']['scores_mv']))
    root.Close()
    root = ROOT.TFile(str(propagation/'channel_maps.root'))
    for row in summaries:
        ch = row['channel']
        h = root.Get('mean_delay_ns_xy_C'+ch)
        ibin = h.FindBin(float(row['x_um']), float(row['y_um']))
        expected_mean = float(row['mean_delay_ns']) if row['graph_valid'] == '1' else 0.
        assert math.isclose(h.GetBinContent(ibin), expected_mean, abs_tol=1e-10)
        assert root.Get('graph_valid_xy_C'+ch).GetBinContent(ibin) == int(row['graph_valid'])
    root.Close()
    if metadata['status'] == 'evaluated':
        position = directory/'position_resolution'
        summaries = read(position/'position_summary.csv')
        eligible = {(r['population'], r['event_number'], r['n_pixels'], r['weight']) for r in summaries if r['map_valid'] == '1'}
        counts = {(pop, axis, str(n), w): 0 for pop in ('method_valid', 'common_9') for axis in 'xy'
                  for n in (2, 3, 4) for w in ('A', 'A2', 'Q')}
        with (position/'reconstruction.csv').open() as f:
            for r in csv.DictReader(f):
                for pop, flag in (('method_valid', 'valid'), ('common_9', 'common_valid')):
                    if r['valid'] == '1' and r[flag] == '1' and (pop, r['event_number'], r['n_pixels'], r['weight']) in eligible:
                        for a in 'xy':
                            if r[f'{a}_dut_um']: counts[pop, a, r['n_pixels'], r['weight']] += 1
        root = ROOT.TFile(str(position/'xy_histograms.root'))
        for (pop, axis, n, w), count in counts.items():
            h = root.Get(f'{pop}_{axis}_reconstruction_n{n}_{w}')
            assert h.GetEntries() == count and h.Integral() == count
            assert h.GetListOfFunctions().GetSize() > 0
        root.Close()
        for p in read(position/'xy_projections.csv'):
            selected = [r for r in summaries if r['population'] == p['population'] and r['n_pixels'] == p['n_pixels']
                        and r['weight'] == p['weight'] and r[p['axis']+'_um'] == p['coordinate_um'] and r['map_valid'] == '1']
            assert int(p['n_positions']) == len(selected)
            for metric in ('bias', 'stddev', 'rms'):
                key = f"{p['axis']}_{metric}_um"
                values = [float(r[key]) for r in selected if r[key]]
                if values:
                    assert math.isclose(float(p[metric]), statistics.mean(values), abs_tol=1e-10)
                else: assert p[metric] == ''
    print('PASS XY: independent event counts/statistics, masks, ROOT densities without overflow, equal-position projections, electrode overlays, frozen template pipeline:', directory)


if __name__ == '__main__':
    for name in sys.argv[1:]: verify(name)
