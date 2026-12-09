#!/usr/bin/env python3
"""Plot unselected shot amplitudes and the saved threshold-defined charge."""
import argparse
from array import array
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path

from matplotlib.ticker import MultipleLocator, AutoMinorLocator
from matplotlib.colors import LogNorm

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from analysis_quality import load_quality
from plot_descriptions import spec, write_plot_descriptions


def plot_distances(args, values, distances, center, electrode, extraction, overrides):
    for absolute in (False, True):
        stem = f'C{args.channel}_distance_'+('absolute' if absolute else 'signed')
        fig, axes = plt.subplots(2, 2, figsize=(14, 9), constrained_layout=True)
        rows, hist_rows = [], []
        for row_index, name in enumerate(('voltage', 'charge')):
            data = np.asarray(values[name][args.channel-1])
            distance = np.asarray(distances[name])
            if absolute:
                distance = np.abs(distance)
            coords = np.unique(distance)
            # Scan positions have a 10 um pitch; midpoint edges preserve each position.
            xedges = np.r_[coords[0]-(coords[1]-coords[0])/2,
                           (coords[1:]+coords[:-1])/2,
                           coords[-1]+(coords[-1]-coords[-2])/2]
            step = 1 if name == 'voltage' else 5
            yedges = np.arange(min(0, np.floor(data.min()/step)*step),
                               (np.floor(data.max()/step)+2)*step, step)
            counts, _, _ = np.histogram2d(distance, data, bins=(xedges, yedges))
            assert int(counts.sum()) == len(data)
            unit = 'mV' if name == 'voltage' else 'mV ns'
            ax, profile = axes[row_index]
            mesh = ax.pcolormesh(xedges, yedges, np.ma.masked_equal(counts.T, 0),
                                 norm=LogNorm(vmin=1, vmax=max(2, counts.max())), cmap='viridis')
            fig.colorbar(mesh, ax=ax, label='Shots / distance bin / value bin (log color)')
            means, medians, q16, q84 = [], [], [], []
            for i, d in enumerate(coords):
                sample = data[distance == d]
                quantiles = np.quantile(sample, [.16, .5, .84])
                means.append(float(sample.mean()))
                q16.append(float(quantiles[0]))
                medians.append(float(quantiles[1]))
                q84.append(float(quantiles[2]))
                rows.append((name, d, len(sample), sample.mean(), *quantiles))
                for j, count in enumerate(counts[i]):
                    if count:
                        hist_rows.append((name, xedges[i], xedges[i+1], yedges[j], yedges[j+1], int(count)))
            profile.fill_between(coords, q16, q84, color='C0', alpha=.2, label='16-84% of shots')
            profile.plot(coords, means, color='C1', lw=1.2, label='Mean of shots')
            profile.plot(coords, medians, color='C0', lw=1.2, label='Median of shots')
            profile.legend(loc='upper right')
            for a in (ax, profile):
                a.set_xlabel(('Absolute distance |Y - Y(C1)|' if absolute else 'Signed distance Y - Y(C1)').replace('C1', f'C{args.channel}')+' [um]')
                a.set_ylabel(name.capitalize()+f' [{unit}]')
                a.xaxis.set_major_locator(MultipleLocator(250))
                a.xaxis.set_minor_locator(MultipleLocator(50))
                a.yaxis.set_minor_locator(AutoMinorLocator(5))
                a.grid(alpha=.15, which='both')
                a.set_xlim(xedges[0], xedges[-1])
                a.axvspan(0 if absolute else -float(electrode['width_um'])/2,
                          float(electrode['width_um'])/2, color='grey', alpha=.18)
                a.axvline(0, color='grey', ls='--', lw=.8)
            ax.set_title(f'{name.capitalize()}: event counts, N={len(data):,}')
            profile.set_title(f'{name.capitalize()}: statistics at each distance')
        fig.suptitle(f'scan_20261022_112522 | C{args.channel} | Electrode center Y={center:g} um\n'
                     f"Charge: {extraction['threshold_mv']:g} mV crossing integral; Q=0 below threshold; undefined excluded")
        fig.savefig(args.output/(stem+'.png'), dpi=160)
        plt.close(fig)
        for suffix, header, content in [
                ('_profile.csv', ['variable', 'distance_um', 'n_shots', 'mean', 'q16', 'median', 'q84'], rows),
                ('_hist2d.csv', ['variable', 'distance_low_um', 'distance_high_um', 'value_low', 'value_high', 'shots'], hist_rows)]:
            with (args.output/(stem+suffix)).open('w', newline='') as stream:
                writer = csv.writer(stream)
                writer.writerow(header)
                writer.writerows(content)
        overrides[stem+'.png'] = spec(
            f'C{args.channel}の距離別Voltage・Charge（'+('絶対距離' if absolute else '符号付き距離')+'）',
            ('|stage Y − 電極中心Y|' if absolute else 'stage Y − 電極中心Y')+' [um]',
            '上段Voltage [mV]、下段Charge [mV ns]。縦軸は線形。',
            '左列：各有限ショットを距離と値の2Dビンに重み1で集計。右列：距離ごとの平均・中央値・16/84百分位。',
            color='左列：生のショット数（色のみ対数）。空ビン白。右列：橙=平均、青=中央値、青帯=16–84百分位。灰色帯=C1電極領域。'.replace('C1', f'C{args.channel}'),
            operation='event_histogram_and_position_statistics',
            aggregation='全ショット使用、規格化なし。絶対距離では等距離の両側を合算。百分位帯は平均の誤差棒ではない。最低件数カットなし。',
            population='Voltageはflag付きも含む全有限値。Chargeは既存の積分が定義できた値（Q=0を含む）。波高・S/Nの性能カットなし。',
            sources=[stem+'_profile.csv', stem+'_hist2d.csv', 'conditions.json', 'summary.json'],
            notes=[f'電極中心Y={center:g} um。config電極座標を参照。距離は1D走査軸の差であり3D距離ではない。',
                   '2D距離ビンは隣接測定距離の中点を境界とする。値ビンはVoltage 1 mV、Charge 5 mV ns。',
                   f"Chargeは{extraction['threshold_mv']:g} mV交点間積分、閾値以下Q=0、定義不能は除外。"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('features', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--channel', type=int, choices=range(1, 5), default=1)
    parser.add_argument('--electrodes', type=Path, required=True)
    args = parser.parse_args()
    with args.electrodes.open() as stream:
        electrodes = list(csv.DictReader(stream))
    electrode = next(e for e in electrodes if int(e['channel']) == args.channel and e['axis'] == 'Y')
    center = float(electrode['center_um'])
    distances = {name: array('d') for name in ('voltage', 'charge')}
    extraction = json.loads(args.features.with_name('extraction.json').read_text())
    quality = load_quality()
    args.output.mkdir(parents=True, exist_ok=False)
    values = {key: [array('d') for _ in range(4)] for key in ('voltage', 'charge')}
    statuses = [Counter() for _ in range(4)]
    charge_statuses = [Counter() for _ in range(4)]
    positions, shots = set(), Counter()
    with args.features.open() as stream:
        for row in csv.DictReader(stream):
            ch = int(row['channel']) - 1
            positions.add(int(row['event_number']))
            shots[ch] += 1
            statuses[ch][row['status']] += 1
            charge_statuses[ch][row['charge_status']] += 1
            for name, column in [('voltage', 'amplitude_mv'), ('charge', 'charge_mv_ns')]:
                if row[column]:
                    value = float(row[column])
                    if np.isfinite(value):
                        values[name][ch].append(value)
                        if ch == args.channel - 1:
                            distances[name].append(float(row['y_um']) - center)
    with args.features.open('rb') as source:
        source_hash = hashlib.file_digest(source, 'sha256').hexdigest()
    conditions = dict(analysis='threshold_histograms', input_features=str(args.features.resolve()),
                      input_features_sha256=source_hash, extraction=extraction,
                      quality_profile=quality, n_positions=len(positions),
                      population='All saved positions and segments; no amplitude, S/N or min-valid selection.',
                      voltage_definition='baseline mean - signal-window minimum; finite values including flagged shots',
                      charge_definition='Existing provisional threshold-crossing integral; no gain/impedance conversion. '
                      'Q=0 for amplitude <= extraction.threshold_mv; undefined charge excluded and counted.',
                      additional_conditions='Charge requires non-clipped, non-edge peak and valid bounding crossings.',
                      script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                      distance_channel=args.channel, electrode=electrode,
                      distance_definition='Signed: stage Y - electrode center Y; absolute: abs(stage Y - electrode center Y). 1D scan-axis distance, not 3D distance.',
                      histogram_scales=['log', 'linear'],
                      command=f'python tools/plot_threshold_histograms.py {args.features} {args.output} --channel {args.channel} --electrodes {args.electrodes}')
    (args.output/'conditions.json').write_text(json.dumps(conditions, indent=2)+'\n')
    summaries = []
    overrides = {}
    for name, channels in values.items():
        channels = [np.asarray(v) for v in channels]
        unit = 'mV' if name == 'voltage' else 'mV ns'
        width = 1.0 if name == 'voltage' else 5.0
        all_values = np.concatenate(channels)
        full_low = min(0, np.floor(all_values.min()/width)*width)
        full_high = (np.floor(all_values.max()/width)+1)*width
        for zoom in (False, True):
            lo, hi, step = ((-5, 50, .5) if name == 'voltage' else (0, 100, 1)) if zoom else (full_low, full_high, width)
            edges = np.arange(lo, hi+step*.5, step)
            for scale in ('log', 'linear'):
                stem = name+'_histogram'+('_zoom' if zoom else '')+('_linear' if scale == 'linear' else '')
                fig, axes = plt.subplots(2, 2, figsize=(12, 8), sharex=True)
                hist_rows = []
                for ch, (ax, data) in enumerate(zip(axes.flat, channels)):
                    counts, _ = np.histogram(data, bins=edges)
                    under = int(np.count_nonzero(data < lo))
                    over = int(np.count_nonzero(data > hi))
                    assert counts.sum()+under+over == len(data)
                    ax.stairs(counts, edges, color=f'C{ch}', linewidth=1.3)
                    ax.set_yscale(scale)
                    ax.set_ylim(bottom=.7 if scale == 'log' else 0)
                    ax.set_xlim(lo, hi)
                    major = (5 if name == 'voltage' else 10) if zoom else (20 if name == 'voltage' else 50)
                    ax.xaxis.set_major_locator(MultipleLocator(major))
                    ax.xaxis.set_minor_locator(MultipleLocator(major/5))
                    ax.tick_params(axis='x', which='both', labelbottom=True)
                    ax.grid(axis='x', which='minor', alpha=.10)
                    ax.set_title(f'C{ch+1}: N={len(data):,} / {shots[ch]:,} shots')
                    ax.set_xlabel(f'{name.capitalize()} [{unit}]')
                    ax.set_ylabel(f'Shots / {step:g} {unit}')
                    ax.grid(alpha=.2)
                    ax.text(.97, .94, f'Underflow={under:,}\nOverflow={over:,}',
                            transform=ax.transAxes, ha='right', va='top', fontsize=9)
                    if name == 'voltage':
                        ax.axvline(quality['min_amplitude_mv'], color='black', ls='--', lw=1,
                                   label=f"Reference {quality['min_amplitude_mv']:g} mV")
                        ax.legend(loc='lower right', fontsize=9)
                    for left, right, count in zip(edges[:-1], edges[1:], counts):
                        hist_rows.append((ch+1, left, right, int(count)))
                    if not zoom and scale == 'log':
                        summaries.append(dict(variable=name, channel=ch+1, total_shots=shots[ch],
                                              finite_entries=len(data), undefined=shots[ch]-len(data),
                                              zero_entries=int(np.count_nonzero(data == 0)),
                                              status_counts=dict(statuses[ch]), charge_status_counts=dict(charge_statuses[ch])))
                fig.suptitle('scan_20261022_112522 | All positions, all shots | '+name.capitalize()+f' | {scale} Y')
                footer = ('Voltage: baseline mean - signal minimum; no quality cuts.' if name == 'voltage' else
                          f"Charge: saved {extraction['threshold_mv']:g} mV crossing integral; Q=0 below threshold; undefined excluded.")
                fig.text(.5, .02, footer+' Counts are not normalized.', ha='center', fontsize=10)
                fig.tight_layout(rect=(0, .05, 1, .95))
                fig.savefig(args.output/(stem+'.png'), dpi=160)
                plt.close(fig)
                with (args.output/(stem+'.csv')).open('w', newline='') as stream:
                    writer = csv.writer(stream)
                    writer.writerow(['channel', 'bin_low', 'bin_high', 'shots'])
                    writer.writerows(hist_rows)
                overrides[stem+'.png'] = spec(
                    ('波高' if name == 'voltage' else 'Charge')+'の1Dヒストグラム'+('（低信号域拡大）' if zoom else '（全範囲）'),
                    f'{name} [{unit}]', f'ショット数 / {step:g} {unit}（'+('対数表示' if scale == 'log' else '線形表示')+'）',
                    '1ショット・1chにつき有限の'+name+'を重み1で1回集計。各パネルはC1〜C4。',
                    color='C1〜C4を各パネルの色で区別。', operation='event_histogram',
                    aggregation='全測定位置を合算。規格化なし。対数軸の場合は空ビンを表示しない。',
                    population='全位置・全ショット。波高・S/N・最低有効数による選別なし。'+
                    ('flag付きも有限波高は含む。' if name == 'voltage' else '非clipped・非窓端ピーク、積分交点が必要。定義不能を除外しsummary.jsonに記録。'),
                    sources=[stem+'.csv', 'summary.json', 'conditions.json'],
                    notes=['区間は左端を含み右端を含まない（最後のビンのみ右端を含む）。表示範囲外の件数を各パネルに表示。誤差棒・電極帯なし。',
                           'baseline・signalの時間窓はconditions.jsonのextractionを参照。',
                           f"Voltage破線は共通設定の{quality['min_amplitude_mv']:g} mV。" if name == 'voltage' else
                           f"Chargeは既存の暫定定義：主ピークを挟む{extraction['threshold_mv']:g} mV交点間でbaseline−Vを積分。内部は実サンプル、交点は線形補間。閾値以下はQ=0。mV nsであり電荷の絶対値換算なし。閾値に依存しない分布ではない。"])
    plot_distances(args, values, distances, center, electrode, extraction, overrides)
    (args.output/'summary.json').write_text(json.dumps(dict(n_positions=len(positions), channels=summaries), indent=2)+'\n')
    write_plot_descriptions(args.output, overrides=overrides)
    (args.output/'COMPLETE').write_text('Histogram counts verified against all finite entries.\n')
    print(f'{len(positions)} positions; {dict(shots)} shots per channel; saved {args.output}')


if __name__ == '__main__':
    import sys
    if '--legacy-csv' in sys.argv:
        sys.argv.remove('--legacy-csv')
        main()
    else:
        from feature_diagnostics import main as feature_main
        feature_main('distance')
