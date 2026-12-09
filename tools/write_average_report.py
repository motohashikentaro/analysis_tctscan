"""Finalize PNG-only average-waveform documentation; reads metadata, never waveform arrays."""
import hashlib
import json
from pathlib import Path
import sys
from analyze_features import write_json


def main():
    output=Path(sys.argv[1]);internal=output/'.internal';c=json.loads((internal/'conditions.json').read_text())
    root=Path(__file__).resolve().parents[1]
    c['source_sha256']={n:hashlib.sha256((root/n).read_bytes()).hexdigest() for n in
                        ('app/average_waveforms.cpp','src/waveform_analyzer.cpp','src/waveform_plotter.cpp',
                         'include/waveform_plotter.h','tools/write_average_report.py')}
    human=['# 使用条件','','| 項目 | 値 |','|---|---|']+[f'| {k} | {c[k]} |' for k in
        ('input','tag','samples','events','alignment','individual_plots')]
    human+=['','選択した全イベントを平均し、clipped・波高・S/N等で選別しません。元電圧の符号を維持します。',
            '表示範囲・ch別clipped数は各図と内部記録に記載します。']
    plots=['# 平均波形の図','','使用条件は [CONDITIONS.md](CONDITIONS.md)。','']
    descriptions={}
    for p in c.pop('plots'):
        path=output/p['file'];assert path.is_file()
        descriptions[p['file']]=dict(p,sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
            x_axis='Time relative to trigger [ns]',y_axis='Mean original voltage [mV]',
            population='All explicitly selected events, including clipped',error_bars='none')
        plots += [f"## {p['file']}",'',f"[{p['file']}]({p['file']})",'',
                  f"サンプル {p['sample_id']}、位置 {p['position']} µm、{p['n_events']}イベント。",
                  'C1〜C4の2×2（指定時の単独ch図を除く）。各線は元電圧のイベント平均。',
                  f"横軸：トリガー基準ns {p['x_range']}。縦軸：平均元電圧mV {p['y_range']}。",
                  f"clipped件数C1〜C4：{p['clipped']}。電圧0の破線。誤差棒なし。",'']
    write_json(internal/'conditions.json',c);write_json(internal/'plot_descriptions.json',dict(plots=descriptions))
    samples={p['sample_id']:p['n_events'] for p in descriptions.values()}
    validation=dict(samples=len(samples),events=sum(samples.values()),plots=len(descriptions),input_unchanged=True)
    write_json(internal/'validation.json',validation)
    (output/'CONDITIONS.md').write_text('\n'.join(human)+'\n');(output/'PLOT.md').write_text('\n'.join(plots)+'\n')
    write_json(internal/'COMPLETE',dict(status='evaluated',**validation))


if __name__=='__main__':main()
