#!/usr/bin/env python3
"""Overlay one channel's shot amplitudes in intervals between electrode centers."""
import argparse
from array import array
import csv
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
import numpy as np

from analysis_quality import load_quality
from plot_descriptions import spec, write_plot_descriptions


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('features', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--electrodes', type=Path, required=True)
    parser.add_argument('--channel', type=int, choices=range(1, 5), default=1)
    args = parser.parse_args()
    quality = load_quality()
    extraction = json.loads(args.features.with_name('extraction.json').read_text())
    with args.electrodes.open() as stream:
        electrodes = sorted((r for r in csv.DictReader(stream) if r['axis'] == 'Y'),
                            key=lambda r: float(r['center_um']))
    boundaries = np.array([float(e['center_um']) for e in electrodes])
    if len(boundaries) == 0 or np.any(np.diff(boundaries) <= 0):
        raise ValueError('Expected distinct Y electrode centers')
    values = [array('d') for _ in range(len(boundaries)+1)]
    positions = [set() for _ in values]
    totals = np.zeros(len(values), dtype=int)
    flags = [{} for _ in values]
    ymin, ymax = float('inf'), -float('inf')
    with args.features.open() as stream:
        for row in csv.DictReader(stream):
            if int(row['channel']) != args.channel:
                continue
            y = float(row['y_um'])
            ymin, ymax = min(ymin, y), max(ymax, y)
            index = int(np.searchsorted(boundaries, y, side='right'))
            positions[index].add(int(row['event_number']))
            totals[index] += 1
            flag = row['status']
            flags[index][flag] = flags[index].get(flag, 0)+1
            if row['amplitude_mv']:
                amplitude = float(row['amplitude_mv'])
                if np.isfinite(amplitude):
                    values[index].append(amplitude)
    values = [np.asarray(v) for v in values]
    if not sum(map(len, values)):
        raise ValueError('No finite channel amplitudes')
    args.output.mkdir(parents=True, exist_ok=False)
    limits = [ymin, *boundaries.tolist(), ymax]
    names = ['Scan start', *(e['label'] for e in electrodes), 'Scan end']
    regions = []
    for i, data in enumerate(values):
        regions.append(dict(region=i, left_label=names[i], right_label=names[i+1],
                            y_low_um=limits[i], y_high_um=limits[i+1],
                            high_inclusive=i == len(values)-1,
                            n_positions=len(positions[i]), total_shots=int(totals[i]),
                            finite_entries=len(data), invalid=int(totals[i])-len(data),
                            status_counts=flags[i]))
    with args.features.open('rb') as stream:
        source_hash = hashlib.file_digest(stream, 'sha256').hexdigest()
    conditions = dict(analysis='electrode_voltage_overlay', channel=args.channel,
                      input_features=str(args.features.resolve()), input_features_sha256=source_hash,
                      extraction=extraction, quality_profile=quality,
                      electrode_config=str(args.electrodes.resolve()), electrodes=electrodes,
                      segmentation='Electrode center Y coordinates are boundaries. [low, high), final interval includes scan maximum. Electrode areas are not excluded.',
                      population='All finite amplitudes, including flagged shots. No amplitude, S/N or min-valid cut.',
                      voltage_definition='Saved shared ExtractWaveformFeature baseline mean - signal-window minimum [mV].',
                      normalization='counts: raw shots per bin; density: count/(all finite shots in region * bin width), including entries outside zoom in denominator.',
                      script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                      command=f'python tools/plot_electrode_voltage_overlay.py {args.features} {args.output} --channel {args.channel} --electrodes {args.electrodes}',
                      regions=regions)
    (args.output/'conditions.json').write_text(json.dumps(conditions, indent=2)+'\n')
    all_values = np.concatenate(values)
    overrides, metadata = {}, []
    for zoom in (False, True):
        low, high, width = (-5, 50, .5) if zoom else (min(0, np.floor(all_values.min())), np.floor(all_values.max())+1, 1)
        edges = np.arange(low, high+width*.5, width)
        histograms = []
        rows = []
        for i, data in enumerate(values):
            counts, _ = np.histogram(data, edges)
            under, over = int((data < low).sum()), int((data > high).sum())
            assert int(counts.sum())+under+over == len(data)
            density = counts/(len(data)*width) if len(data) else counts.astype(float)
            histograms.append((counts, density))
            metadata.append(dict(region=i, zoom=zoom, underflow=under, overflow=over,
                                 in_range=int(counts.sum()), finite_entries=len(data)))
            rows.extend((i, left, right, int(n), float(d)) for left, right, n, d in
                        zip(edges[:-1], edges[1:], counts, density))
        csv_name = 'voltage_overlay'+('_zoom' if zoom else '')+'.csv'
        with (args.output/csv_name).open('w', newline='') as stream:
            writer = csv.writer(stream)
            writer.writerow(['region', 'bin_low_mv', 'bin_high_mv', 'shots', 'density_per_mv'])
            writer.writerows(rows)
        for normalized in (False, True):
            stem = f'C{args.channel}_voltage_overlay_'+('density' if normalized else 'counts')+('_zoom' if zoom else '')
            fig, axes = plt.subplots(1, 2, figsize=(15, 7))
            for i, region in enumerate(regions):
                label = (f"{region['left_label']} to {region['right_label']}: "
                         f"Y=[{limits[i]:g}, {limits[i+1]:g}{']' if region['high_inclusive'] else ')'} um; "
                         f"{region['n_positions']} points, N={region['finite_entries']:,}")
                for ax in axes:
                    ax.stairs(histograms[i][int(normalized)], edges,
                              color=f'C{i}', linewidth=1.5, label=label)
            for ax, scale in zip(axes, ('linear', 'log')):
                ax.set_yscale(scale)
                if scale == 'linear':
                    ax.set_ylim(bottom=0)
                ax.set_xlim(low, high)
                major = 5 if zoom else 50
                ax.xaxis.set_major_locator(MultipleLocator(major))
                ax.xaxis.set_minor_locator(MultipleLocator(major/5))
                ax.set_xlabel('C'+str(args.channel)+' Voltage [mV]')
                ax.set_ylabel('Probability density [1/mV]' if normalized else f'Shots / {width:g} mV')
                ax.set_title(f'{scale.capitalize()} Y')
                ax.grid(which='major', alpha=.25)
                ax.grid(which='minor', axis='x', alpha=.12)
                ax.axvline(quality['min_amplitude_mv'], color='black', ls='--', lw=.9)
            fig.suptitle(f'scan_20261022_112522 | C{args.channel} | Intervals between electrode centers\n'
                         'All finite shots; no quality cuts'+(' | Each interval has unit area over the full range' if normalized else ''))
            handles, labels = axes[0].get_legend_handles_labels()
            fig.legend(handles, labels, loc='lower center', ncol=2, fontsize=9,
                       bbox_to_anchor=(.5, .025), frameon=False)
            fig.text(.5, .01, f'Dashed: {quality["min_amplitude_mv"]:g} mV reference; electrode areas included; zoom keeps full-range normalization.',
                     ha='center', fontsize=9)
            fig.tight_layout(rect=(0, .20, 1, .92))
            fig.savefig(args.output/(stem+'.png'), dpi=160)
            plt.close(fig)
            overrides[stem+'.png'] = spec(
                f'C{args.channel}の電極間区間別Voltage分布の重ね書き'+('（拡大）' if zoom else '（全範囲）'),
                f'C{args.channel} Voltage [mV]',
                '確率密度 [1/mV]' if normalized else f'ショット数 / {width:g} mV',
                '選択chの各ショットの波高を、ステージY所属区間の1Dビンへ重み1で集計。',
                color='7区間を色分け。凡例に境界の電極名・Y範囲・測定点数・有限波高件数。左右は同じデータの線形／対数表示。',
                operation='event_histogram',
                aggregation=('各区間の全有限ショット数とビン幅で割る。拡大表示でも分母を変えない。' if normalized else '各区間内の全位置を合算した生の件数。区間により位置数が異なる。'),
                population='全位置・全ショットの有限波高。flag付きも含み、性能品質カットなし。電極領域も含む。',
                sources=[csv_name, 'conditions.json', 'summary.json'],
                notes=['電極中心Yを境界とし、左端を含み右端を含まない。最後の区間は走査最大Yも含む。電極幅の端や中心間の中点での分割ではない。',
                       '横軸ビンも左端を含み右端を含まない（最後のビンのみ右端を含む）。表示範囲外の件数はsummary.json参照。',
                       '空ビンは対数表示で非表示。最低件数カット・誤差棒・電極帯なし。',
                       f"破線は共通設定の{quality['min_amplitude_mv']:g} mV参照値。カットは適用しない。",
                       'Voltageはbaseline平均−信号窓内最小電圧。時間窓は保存したextractionを参照。'])
    assert sum(r['total_shots'] for r in regions) == int(totals.sum())
    (args.output/'summary.json').write_text(json.dumps(dict(regions=regions, histogram_ranges=metadata), indent=2)+'\n')
    write_plot_descriptions(args.output, overrides=overrides)
    (args.output/'COMPLETE').write_text('All finite shot entries partitioned and histogram counts verified.\n')
    print(f'C{args.channel}: {int(totals.sum()):,} shots; {sum(len(p) for p in positions)} positions; {len(regions)} regions; {args.output}')


if __name__ == '__main__':
    import sys
    if '--legacy-csv' in sys.argv:
        sys.argv.remove('--legacy-csv')
        main()
    else:
        from feature_diagnostics import main as feature_main
        feature_main('interval')
