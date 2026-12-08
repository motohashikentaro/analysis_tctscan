#!/usr/bin/env python3
"""Create only PNG results; keep computation audit and plot guides in build/."""
import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
import numpy as np

from plot_descriptions import spec, write_plot_descriptions


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('histograms', type=Path, help='Audit JSON produced by charge_threshold_histograms')
    parser.add_argument('output', type=Path, help='New directory containing PNGs only')
    args = parser.parse_args()
    audit = args.histograms.parent.resolve()
    data = json.loads(args.histograms.read_text())
    histograms = data['histograms']
    thresholds = sorted({h['threshold_mv'] for h in histograms})
    threshold_slug = '_'.join(f'{t:g}' for t in thresholds)
    threshold_title = ' / '.join(f'{t:g}' for t in thresholds)
    threshold_description = '・'.join(f'{t:g}' for t in thresholds)
    colors = {8: 'C0', 10: 'C1', 15: 'C2', 1: 'C3'}
    assert len(histograms) == 4*len(thresholds)
    assert {(h['threshold_mv'], h['channel']) for h in histograms} == {(t, c) for t in thresholds for c in range(1, 5)}
    for h in histograms:
        assert sum(n for _, n in h['counts']) == h['finite']
        assert sum(h['statuses'].values()) == h['total']
        assert h['finite']+h['undefined'] == h['total'] == data['n_shots_per_channel']
        assert h['zero'] == h['statuses'].get('below_threshold', 0)
    args.output.mkdir(parents=True, exist_ok=False)
    conditions = dict(data, histograms=[{k: v for k, v in h.items() if k != 'counts'} for h in histograms],
                      thresholds_mv=thresholds, baseline_window_ns=data['quality_profile']['baseline_window_ns'],
                      signal_window_ns=data['quality_profile']['signal_window_ns'],
                      population='All positions and shots. No Voltage, S/N or min-valid performance cut.',
                      charge_definition='Existing provisional pulse_charge.h Extract: integral of baseline-V between nearest threshold crossings bracketing signal peak. Sample sum with fractional linear boundaries and rectangular threshold pedestal. Amplitude <= threshold: Q=0; undefined charges excluded.',
                      additional_conditions='Non-clipped and peak not at signal-window edge; crossings must be contained between baseline-window end and signal-window end.',
                      png_output=str(args.output.resolve()),
                      command=f'python tools/plot_charge_threshold_comparison.py {args.histograms} {args.output}',
                      source_sha256={})
    project = Path(__file__).resolve().parents[1]
    for name in ['checks/position_resolution/charge_threshold_histograms.cpp',
                 'checks/position_resolution/pulse_charge.h', 'src/waveform_analyzer.cpp',
                 'config/analysis_quality.json', 'tools/plot_charge_threshold_comparison.py']:
        conditions['source_sha256'][name] = hashlib.sha256((project/name).read_bytes()).hexdigest()
    (audit/'conditions.json').write_text(json.dumps(conditions, indent=2)+'\n')
    maximum = max(h['maximum_mv_ns'] for h in histograms)
    base_width = data['base_bin_width_mv_ns']
    overrides, figures = {}, []
    for zoom in (False, True):
        width = 1 if zoom else 5
        upper = 100 if zoom else (np.floor(maximum/width)+1)*width
        edges = np.arange(0, upper+width*.5, width)
        counts = {}
        for h in histograms:
            binned = np.zeros(len(edges)-1, dtype=np.int64)
            over = 0
            for bin_index, n in h['counts']:
                target = int((bin_index*base_width)//width)
                # Upper edge belongs to the next bin; plot ranges are [0, upper).
                if target < len(binned):
                    binned[target] += n
                else:
                    over += n
            assert int(binned.sum())+over == h['finite']
            counts[h['threshold_mv'], h['channel']] = binned, over
        for scale in ('linear', 'log'):
            stem = 'charge_thresholds_'+threshold_slug+('_zoom' if zoom else '')+'_'+scale
            fig, axes = plt.subplots(2, 2, figsize=(13, 9), sharex=True)
            ranges = []
            for ch, ax in enumerate(axes.flat, 1):
                for i, threshold in enumerate(thresholds):
                    h = next(h for h in histograms if h['threshold_mv'] == threshold and h['channel'] == ch)
                    binned, over = counts[threshold, ch]
                    ax.stairs(binned, edges, color=colors.get(threshold, f'C{i}'), linewidth=1.4,
                              label=f"{threshold} mV: Q=0 {h['zero']:,}; undefined {h['undefined']:,}")
                    ranges.append(dict(channel=ch, threshold_mv=threshold, overflow=over,
                                       finite_entries=h['finite'], in_range=int(binned.sum())))
                ax.set_yscale(scale)
                ax.set_ylim(bottom=0 if scale == 'linear' else .7)
                ax.set_xlim(0, upper)
                ax.set_title(f"C{ch} | {data['n_shots_per_channel']:,} shots")
                ax.set_xlabel('Charge [mV ns]')
                ax.set_ylabel(f'Shots / {width:g} mV ns')
                ax.xaxis.set_major_locator(MultipleLocator(10 if zoom else 50))
                ax.xaxis.set_minor_locator(MultipleLocator(2 if zoom else 10))
                ax.tick_params(axis='x', which='both', labelbottom=True)
                ax.grid(alpha=.25)
                ax.grid(which='minor', axis='x', alpha=.1)
                ax.legend(fontsize=8, loc='upper right')
            fig.suptitle(f"scan_20261022_112522 | Charge integration thresholds {threshold_title} mV | {scale} Y\n"
                         f"All {data['n_positions']} positions; no S/N selection; counts not normalized")
            fig.text(.5, .02, 'Q=0 included; undefined integrals excluded. Charge is integrated between threshold crossings.',
                     ha='center', fontsize=10)
            fig.tight_layout(rect=(0, .05, 1, .93))
            description = spec(
                f'Charge積分閾値{threshold_description} mVの比較'+('（0–100 mV ns拡大）' if zoom else '（全範囲）'),
                'Charge [mV ns]', f'ショット数 / {width:g} mV ns（'+('線形' if scale == 'linear' else '対数')+'）',
                '各閾値で元波形から再計算した有限Chargeを、1ショット・1chにつき重み1で1回集計。',
                color='パネルはC1〜C4。青=8 mV、橙=10 mV、緑=15 mV、赤=1 mV（含まれる条件のみ）。凡例にQ=0と定義不能の件数。',
                operation='event_histogram', aggregation='全位置を合算した生の件数。規格化なし。共通のビン境界。',
                population='全位置・全ショット。S/N・波高・最低有効数の性能カットなし。非clipped・非窓端ピークで交点が成立する積分値を使用。閾値以下はQ=0。',
                sources=['histograms.json', 'conditions.json', 'plot_metadata.json'],
                notes=['全ショットに共通のbaseline・signal窓は保存条件を参照。共通品質設定は変更していない。',
                       '既存の暫定Charge定義：主ピークを挟む最寄りの交点間でbaseline−Vを積分。内部は実サンプル、交点は線形補間。閾値の長方形部分も含む。電荷の絶対値換算なし。',
                       '波高が閾値以下の場合はQ=0。定義不能な積分を0として扱わず除外。閾値ごとに定義可能な母集団が異なり得る。',
                       '表示区間は[0, 上限)。範囲外の件数はplot_metadata.json。対数では空ビンを非表示。誤差棒・電極帯・基準線なし。'])
            fig.savefig(args.output/(stem+'.png'), dpi=160,
                        metadata={'Description': json.dumps(description, ensure_ascii=False),
                                  'Conditions': json.dumps(conditions, ensure_ascii=False)})
            plt.close(fig)
            # User requested PNG-only results. Keep guides and audit in build/.
            (audit/(stem+'.png')).symlink_to((args.output/(stem+'.png')).resolve())
            overrides[stem+'.png'] = description
            figures.append(dict(file=stem+'.png', bin_width_mv_ns=width, range_mv_ns=[0, upper],
                                y_scale=scale, channels=ranges))
    (audit/'plot_metadata.json').write_text(json.dumps(dict(figures=figures), indent=2)+'\n')
    write_plot_descriptions(audit, overrides=overrides)
    (audit/'COMPLETE').write_text('All requested thresholds recalculated; histogram counts verified. PNG-only results.\n')
    assert {p.suffix for p in args.output.iterdir()} == {'.png'}
    print(f'Saved 4 PNGs in {args.output}; calculation audit in {audit}')


if __name__ == '__main__':
    main()
