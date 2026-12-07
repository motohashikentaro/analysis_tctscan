#!/usr/bin/env python3
"""Emit Japanese graph documentation without reading/recomputing waveform data.

PLOTS.md is the human entry point; plot_descriptions.json contains one explicit
record per image. Historical conditions are read as saved, never replaced with
current defaults. This module uses only the Python standard library.
"""
import argparse
import hashlib
import json
from pathlib import Path
import re
from urllib.parse import quote

SCHEMA_VERSION = 1
IMAGE_SUFFIXES = {'.png', '.pdf', '.svg', '.jpg', '.jpeg', '.webp', '.gif'}
PROJECT = Path(__file__).resolve().parents[1]
METHODS = '上位2・3・4ch × Voltage(A)・Voltage²(A²)・Charge(Q)の9方法。ch順位は各イベントのbaseline差引き波高順。'
DEFINITIONS = {
    'bias': 'bias = mean(reconstructed − stage)。位置ごとの平均的なずれ（符号付き）[µm]。',
    'stddev': 'stddev = std(reconstructed − stage, ddof=1)。位置ごとの残差の標本標準偏差 [µm]。√Nで割らない。',
    'rms': 'RMS = sqrt(mean((reconstructed − stage)²)) [µm]。biasも含む。',
    'reconstructed': 'reconstructionは再構成座標そのもの [µm]。biasとは異なる。平均座標 = stage + bias。',
    'valid_fraction': '有効イベント数／その位置で要求したイベント数（0〜1）。',
    'n_valid': 'その位置・方法（またはch）で有効になったイベント数。',
}


def read_json(path):
    return json.loads(path.read_text()) if path.is_file() else {}


def spec(title, x, y, fill, *, color='なし（曲線色・凡例で系列を区別）',
         aggregation='なし', population='保存した解析条件に従う', sources=(), notes=(), operation='graph'):
    return dict(title=title, x=x, y=y, color=color, fill=fill, operation=operation,
                aggregation=aggregation, population=population, sources=list(sources), notes=list(notes), verified=True)


def population(stem):
    if stem.startswith('common_9'):
        return '9方法すべてに成功した同一イベント（common_9）。'
    return '各方法に成功したイベント（method_valid）。方法間で母集団が異なる。'


def quality_context(d):
    options = d.get('options', {})
    extraction = d.get('extraction', {})
    result = {}
    for key in ('min_amplitude_mv', 'min_snr', 'min_valid', 'threshold_mv', 'baseline_window_ns', 'signal_window_ns', 'cfd_fraction'):
        # Never fill gaps with today's config. These are historical effective values.
        for source in (options, d, extraction):
            if source.get(key) is not None:
                result[key] = source[key]; break
    for key in ('evaluation_min_amplitude_mv', 'evaluation_min_snr', 'evaluation_min_valid', 'clipped_policy', 'primary', 'fit_ok', 'amplitude_mv',
                'hist_bins', 'hist_range_ps', 'checked_stage', 'chi2_definition', 'original_chi2_ndf_cut',
                'alignment', 'rejection_policy', 'model', 'split', 'ranking', 'position_reference', 'charge_definition',
                'map_statistic', 'noise_definition', 'graph_statistic', 'mask_definition'):
        if key in d: result[key] = d[key]
    if 'segments' in options: result['segments'] = options['segments'] or 'all（当時のCLI既定）'
    selection = d.get('resolved_selection', [])
    if selection:
        result['n_positions'] = len(selection)
        counts = sorted({r['n_used'] for r in selection if 'n_used' in r})
        if counts: result['n_used_per_position'] = counts
        result['selected_segments'] = sorted({str(r.get('segments')) for r in selection})
    if d.get('quality_profile'): result['saved_quality_profile'] = d['quality_profile']
    return result


def describe(relative, d, directory):
    name = relative.stem
    analysis = d.get('analysis', '')
    is_position = analysis == 'pixel_position_check'
    is_propagation = analysis in ('propagation_scan', 'propagation_xy_maps')
    source = 'position_summary.csv'
    if name.endswith('_geometry'):
        return spec('測定位置のXY投影', 'stage X [µm]', 'stage Y [µm]',
                    'TGraph.SetPoint(X_stage, Y_stage)：保存された測定座標1組につき1点。',
                    population='scan_infoの測定位置。波形・性能評価カットは使わない。',
                    sources=['geometry_summary.csv'], notes=['Zが変化する場合もXY投影。信号波高や有効イベント数のマップではない。'])
    if name == 'geometry_check':
        return spec('電極候補の判定図（ch別Voltage・信号検出率・飽和率）', 'stage Xまたは走査軸 [µm]',
                    '2D：stage Y [µm]。1D：ch別波高中央値 [mV]／信号検出率／飽和率。',
                    '位置ごとのch別波高中央値・信号検出率・飽和率を配置。イベント数をFillした図ではない。',
                    color='2Dでは各パネル名の位置別集計値。1Dでは系列・電極領域。', operation='position_values',
                    aggregation='各位置のイベントから中央値・割合を計算。', sources=['point_features.csv', 'electrode_candidates.csv', 'geometry.json'],
                    notes=['候補中心の推定区間と100 µm角の電極表示領域は別物。未対応の候補をGNDとは断定しない。'])
    if is_position:
        pop = population(name)
        axis = re.search(r'_(x|y)_', name)
        varying = read_json(directory/'geometry.json').get('varying_axes', [])
        a = axis[1].upper() if axis else varying[0].upper() if len(varying) == 1 else 'X/Y'
        notes = [METHODS, '描画マスク・最低有効数は保存条件を参照。灰色／欠測は無効または未測定。',
                 'leading信号に波高・S/Nを要求。弱いchに同じ波高カットは追加しない。選択chの飽和・窓端ピーク・負の波高などを除外し、Qでは積分交点の成立も要求する。']
        if 'reconstruction_hist2d' in name:
            return spec(f'{a}再構成座標のイベント分布（9方法）', f'stage {a} [µm]', f'reconstructed {a} [µm]',
                        f'各採用イベントについて TH2.Fill(stage_{a.lower()}, reconstructed_{a.lower()}, 1)。',
                        color='各ビンのイベント数（生の件数、確率密度への規格化なし）。', operation='event_histogram',
                        population=pop+' 位置ごとのmin_validを満たしたものだけ描画。',
                        aggregation='同じstage座標のイベントを合算。直交するもう一方のstage軸はまとめる。',
                        sources=['reconstruction.csv', source, 'xy_outputs.json'], notes=notes+['破線はreconstructed = stage。電極帯はstage軸への射影。'])
        if 'reconstruction_scatter' in name:
            return spec(f'{a}再構成座標のイベント散布図', f'stage {a} [µm]', f'reconstructed {a} [µm]',
                        '各採用イベントの(stage座標, 再構成座標)を1点として描く。TH2のFillや平均値ではない。',
                        population=pop+' 位置ごとのmin_validを満たしたものだけ描画。', sources=['reconstruction.csv', source, 'reconstruction_scatter.json', 'common_9_scatter_overlays.json'],
                        notes=notes+['破線はreconstructed = stage。'+overlay_note(name)])
        metric = next((m for m in ('stddev', 'bias', 'rms', 'reconstructed', 'valid_fraction', 'n_valid') if m in name), None)
        if metric:
            definition = DEFINITIONS[metric]
            if '_projection_overlay_' in name:
                return spec(f'{a}射影：{metric}の重ね書き比較', f'stage {a} [µm]',
                            '位置別統計値の等重み平均：'+definition,
                            'イベントごとのFillは行わない。同じstage X/Yにある有効なXY位置の統計値を算術平均して1点描く。',
                            population=pop+' 位置ごとのmin_validを満たした位置のみ。',
                            aggregation='寄与するXY位置を等重み。イベント数で重み付けしない。全イベントを混ぜた標準偏差ではない。',
                            sources=['xy_projections.csv', source, 'xy_outputs.json'], notes=notes+[overlay_note(name)])
            is_xy = position_is_xy(directory)
            return spec(f'位置別{metric}の9方法比較', f'stage {a if not is_xy else "X"} [µm]',
                        'stage Y [µm]' if is_xy else definition,
                        '位置ごとの有効イベントから統計値を計算し、位置に対応する色／グラフの縦軸へ設定。イベント数のFillではない。',
                        color=definition if is_xy else '凡例の方法別系列。', operation='position_values',
                        aggregation=definition, population=pop+(' 有効率・件数は失敗位置も記録。' if metric in ('valid_fraction', 'n_valid') else ' min_valid未満は描画しない。'),
                        sources=[source, 'common_9_overlays.json'], notes=notes+[overlay_note(name)])
    if name.startswith('delay_vs_'):
        match = re.fullmatch(r'delay_vs_(x|y|voltage)_(leading|all_channels|C[1-4])', name)
        if match:
            a, selection = match.groups()
            x = f'stage {a.upper()} [µm]' if a in ('x', 'y') else 'その位置・chの品質カット前の平均波形の波高 [mV]'
            return spec('CFD伝搬遅延のイベント分布：'+selection, x, 'トリガー基準の個別イベントCFD到達時刻 [ns]',
                        '各採用イベント／chについて TH2.Fill(横軸の値, delay_ns, 1)。Voltage横軸は個別イベントの波高ではない。',
                        color='各ビンのイベント／ch件数（生の件数）。', operation='event_histogram',
                        aggregation='stage X/Yでは直交するstage軸をまとめる。all_channelsでは4chを合算する。',
                        population='各chのCFD・品質条件に成功し、その位置・chのmin_validを満たすイベント。'+leading_note(selection),
                        sources=['all_channels_delay.csv', 'channel_position_values.csv', 'xy_outputs.json'],
                        notes=['CFD交点・非飽和・窓端ピーク除外などの成立条件は保存条件に従う。',
                               '電極候補がある場合、位置軸には電極帯を表示。Voltage横軸の図には電極領域を表示しない。'])
    if name.startswith('propagation_delay_vs_'):
        all_channels = name.endswith('_all_channels')
        voltage = '_voltage' in name
        return spec('位置別平均CFD遅延（全ch）' if all_channels else '位置別平均CFD遅延（leading ch）',
                    ('各ch自身' if all_channels else 'leading ch')+'の品質カット前平均波形の波高 [mV]' if voltage else '走査軸のstage座標 [µm]',
                    '有効イベントの平均CFD遅延 [ns]',
                    '位置×ch（leading図は位置ごと）に1点。TGraphErrors.SetPoint(x, mean_delay)。イベント単位のFillではない。',
                    aggregation='縦誤差 = 標本標準偏差 / sqrt(N_valid)。横誤差なし。',
                    population='min_valid以上の位置・ch。'+('4chを独立に評価。' if all_channels else leading_note('leading')),
                    sources=['channel_position_values.csv' if all_channels else 'position_values.csv', 'graphs.root'],
                    notes=['標準誤差は平均遅延の不確かさで、イベントの時間分解能とは異なる。'])
    m = re.fullmatch(r'(mean_delay_ns|stddev_ns|stderr_ns)_(x|y)_projection', name)
    if m:
        metric, a = m.groups()
        return spec('各chの遅延統計の'+a.upper()+'射影', f'stage {a.upper()} [µm]', metric+'の位置等重み平均 [ns]',
                    '同じstage X/Yにあるmin_valid以上のXY位置の統計値を平均し、chごとに1点。Fillではない。',
                    aggregation='平均遅延／位置別標準偏差／位置別標準誤差を、それぞれ位置等重みで平均。全イベントの幅ではない。',
                    population='chごとのgraph_valid=1の位置。', sources=['xy_projections.csv', 'channel_position_values.csv'])
    if is_propagation and ('_xy' in name):
        metric = re.sub(r'_xy(?:_C[1-4])?$', '', name)
        values = {
            'propagation_delay': '有効イベントの平均CFD遅延 [ns]', 'mean_delay_ns': '有効イベントの平均CFD遅延 [ns]',
            'median_delay': '有効イベントのCFD遅延中央値 [ns]', 'median_delay_ns': '有効イベントのCFD遅延中央値 [ns]',
            'delay_stddev': 'イベント到達時刻の標本標準偏差 [ps]', 'stddev_ns': 'イベント到達時刻の標本標準偏差 [ns]',
            'delay_stderr': '平均到達時刻の標準誤差 = SD/sqrt(N_valid) [ps]', 'stderr_ns': '平均到達時刻の標準誤差 [ns]',
            'valid_fraction': DEFINITIONS['valid_fraction'], 'n_valid': DEFINITIONS['n_valid'],
            'valid_mask': 'min_valid以上なら1、未満なら0。', 'graph_valid': 'min_valid以上なら1、未満なら0。',
            'leading_channel': '平均波形のbaseline差引き波高が最大のch番号（1〜4）',
            'leading_amplitude': 'leading chの平均波形のbaseline − minimum [mV]',
            'leading_amplitude_gap': 'leading − subleadingの平均波形波高差 [mV]',
        }
        if metric in values:
            channel = re.search(r'_C([1-4])$', name)
            return spec('CFD解析のXYマップ：'+metric, 'stage X [µm]', 'stage Y [µm]',
                        '各XY位置の統計値・診断値を対応ビンへ設定。SetBinContent型の値マップであり、イベントごとのFill件数ではない。',
                        color=values[metric], operation='position_values', aggregation=values[metric],
                        population=(f'C{channel[1]}を独立に評価。' if channel else leading_note('leading'))+
                        ' 時間統計はmin_valid以上。件数・割合・マスク・平均波形診断値は不採用位置も保存。',
                        sources=['channel_position_values.csv' if channel else 'position_values.csv', 'channel_maps.root' if channel else 'maps.root'],
                        notes=['時間の無効ROOTビンは0の仮値。valid_mask_xyまたはgraph_valid_xy_C*を併用。PNGでは灰色。',
                               '標本標準偏差・標準誤差には2件以上が必要。',
                               '到達時刻のSDは同期系の揺らぎも含み、センサー単体の時間分解能ではない。'])
    if analysis in ('scan_xy_maps', 'scan_amplitude'):
        if name.startswith('amplitude_vs_'):
            return spec('1D走査の平均波形Voltage', '走査軸のstage座標 [µm]', '平均波形のbaseline − minimum [mV]',
                        '各位置の品質カット前平均波形から波高を計算し、位置ごとに1点。イベント単位のFillではない。',
                        aggregation='C1〜C4、Total Voltage、leading+subleadingの系列（存在する系列はROOT/CSV参照）。',
                        population='選択した全イベント。性能評価用の波高・S/Nカットは適用しない。', sources=['amplitudes.csv', 'position_values.csv'],
                        notes=['Totalは各chの独立ピーク波高の和。波形を足してからピークを取る定義ではない。'])
        values = {'leading_amplitude': 'leading chの波高 [mV]', 'subleading_amplitude': 'subleading chの波高 [mV]',
                  'total_amplitude': '4chの独立ピーク波高の和 [mV]', 'leading_subleading_amplitude': 'leadingとsubleadingの独立ピーク波高の和 [mV]',
                  'leading_channel': 'leading ch番号（平均波形の生の最小電圧の昇順）', 'subleading_channel': 'subleading ch番号（同順位なら小さいch番号）',
                  'leading_tie': 'leading順位の同値フラグ', 'subleading_tie': 'subleading順位の同値フラグ',
                  'clipped': 'どれかのchに飽和イベントがあることを示すフラグ', 'peak_at_window_edge': 'どれかのchの平均波形ピークが信号窓端にあるフラグ',
                  'negative_amplitude': 'どれかのchの平均波形のbaseline差引き波高が負のフラグ', 'amplitude_maps': '複数パネルの波高・ch番号（各パネル名を参照）'}
        metric = re.sub('_xy$', '', name)
        if metric in values:
            return spec('平均波形VoltageのXYマップ：'+metric, 'stage X [µm]', 'stage Y [µm]',
                        '各XY位置の平均波形から算出した値を対応ビンへ設定（SetBinContent）。イベント件数のFillではない。',
                        color=values[metric], operation='position_values', population='選択した全イベントを平均。性能評価カット前。',
                        aggregation='波高 = baseline(mean waveform) − minimum(mean waveform)。順位は生の最小電圧順で、CFDのleading定義と区別。',
                        sources=['channel_values.csv', 'position_values.csv', 'maps.root'])
    if analysis == 'average_waveforms' or (name.startswith('event_') and 'waveforms' in relative.parts):
        return spec('位置ごとの平均波形', 'トリガー基準時刻 [ns]', '平均電圧 [mV]',
                    '選択イベントの波形を保存条件のalignmentで平均し、時刻サンプルごとにTGraphへ設定。イベント数をFillしない。',
                    population='選択した全イベント。飽和も含む（件数はsummary参照）。性能評価カット前。',
                    sources=['summary.csv', str(relative.with_suffix('.csv')), 'averages.root'])
    if analysis == 'initial_template_first_fit_check':
        if name == 'chi2_distributions':
            return spec('初期テンプレートへの最初のfitのχ²分布・累積分布', 'χ²/ndfまたはχ²（パネル別）', '候補件数／対数ビン、または累積割合',
                        '有限fitのχ²/ndfとχ²を各候補につき1回TH1.Fill。CDFはソートしたχ²/ndfと累積割合をTGraphへ設定。',
                        population='テンプレート作成候補。χ²>3の不採用fitも診断のため含む。', sources=['first_fits.csv'],
                        notes=['凍結中の解析の既存結果への説明追加。fit・テンプレート作成を再実行していない。'])
        if name == 'chi2_correlations':
            return spec('初期fitのχ²と位置・波高・ノイズの相関', '測定位置ID／pol2波高 [mV]／baseline noise RMS [mV]（パネル別）', 'χ²/ndf',
                        '有限fitの診断量の組を候補ごとにTGraph.SetPoint。イベント件数のTH2.Fillではない。', sources=['first_fits.csv'],
                        population='χ²で不採用のfitも含む初回fit候補。')
        if name.startswith('bin_'):
            return spec('χ²区間から選んだ代表波形・初期テンプレートfit・残差', 'トリガー基準時刻 [ns]', '波形 [mV]／(data−fit)/baseline noise（パネル別）',
                        '代表イベントの実サンプル・補間線・fit曲線を描画。下段はノイズで規格化したサンプル残差。件数Fillではない。',
                        population='ファイル名のχ²区間・rank・測定位置・イベントに対応する候補。', sources=['first_fits.csv'])
    if analysis == 'peak_timing' or 'gaussian_legacy' in str(directory) or 'exp(' in d.get('model', ''):
        return timing_description(name, d)
    return unverified('未登録のグラフ')


def unverified(title):
    record = spec(title, '未確認', '未確認', '保存資料からは確定できないため推測しない。')
    record['verified'] = False
    return record


def leading_note(selection):
    return 'leadingは各位置の品質カット前平均波形の最大波高chを選び、全イベントで固定。' if selection == 'leading' else ''


def overlay_note(name):
    if name.endswith('_weights'): return '各パネルでch数を固定し、Voltage・Voltage²・Chargeを重ねる。'
    if name.endswith('_channels'): return '各パネルで重みを固定し、2・3・4chを重ねる。'
    return '9条件を別パネルで比較。'


def position_is_xy(directory):
    geometry = read_json(directory/'geometry.json')
    if 'varying_axes' in geometry: return len(geometry['varying_axes']) == 2
    extraction = read_json(directory/'features/extraction.json')
    return bool(re.search(r'_2d', extraction.get('source_directory', ''), re.I))


def timing_description(name, d):
    gaussian = 'exp(' in d.get('model', '')
    source = ['peak_timing.csv', 'summary.csv', 'failure_counts.csv']
    notes = ['既存の凍結対象の図を説明するもの。再解析・テンプレートの更新は行っていない。']
    if name.startswith('segment_'):
        return spec('個別イベントの波形・時刻推定'+('（残差）' if name.endswith('_residual') else ''), 'トリガー基準時刻 [ns]',
                    'data−template fit [mV]' if name.endswith('_residual') else '電圧 [mV]',
                    'ファイル名のイベントの実サンプル・補間・fitと推定時刻を曲線／点で描く。件数のFillではない。',
                    population='保存条件で指定した描画イベント・ch。', sources=source, notes=notes+['zoomはピーク近傍の拡大。'])
    if gaussian:
        sample = name == 'delta_t_samples' or name.startswith('delta_vs_')
        x = {'delta_vs_amplitude': 'ガウスfit振幅 [mV]', 'delta_vs_snr': 'S/N', 'delta_vs_residual': 'fit残差RMS [mV]'}.get(name)
        if name in ('delta_t', 'delta_t_samples') or x:
            delta = 'サンプル最小時刻 − ガウスfit中心µ ['+('samples' if sample else 'ps')+']'
            return spec('旧ガウスfitとサンプル最小時刻の差', x or delta, delta if x else 'イベント数／ビン',
                        '各イベントの(横軸診断量, 時刻差)をTGraphへ設定。' if x else '各fit成功イベントの時刻差をTH1.Fill。主解析・全fit成功・飽和の系列を分ける。',
                        operation='graph' if x else 'event_histogram', population='旧conditions.jsonのprimary条件（現行の15 mV条件を遡及適用しない）。',
                        sources=source, notes=notes)
    definitions = {'arrival_times': ('CFD50到達時刻の比較', '時刻 − 共通原点 [ps]', '線形CFD50とテンプレートCFD50の時刻から同じ原点を引いてTH1.Fill。'),
                   'peak_times': ('ピーク時刻の比較', '時刻 − 共通原点 [ps]', 'サンプル最小時刻とテンプレートピーク時刻から同じ原点を引いてTH1.Fill。'),
                   'cfd_delta': ('CFD50の手法間差', 'template CFD50 − linear CFD50 [ps]', '各共通イベントのCFD50差をTH1.Fill。'),
                   'peak_delta': ('ピーク時刻の手法間差', 'sample minimum − template peak [ps]', '各共通イベントのピーク差をTH1.Fill。'),
                   'peak_delta_samples': ('ピーク時刻差（サンプル単位）', 'sample minimum − template peak [samples]', '各共通イベントのピーク差をサンプリング間隔で規格化してTH1.Fill。')}
    if name in definitions:
        title, x, fill = definitions[name]
        return spec(title, x, '共通イベント数／ビン', fill, operation='event_histogram',
                    population='線形CFDとfitが両方成功した共通評価イベント。保存されたsplit・品質条件を参照。',
                    sources=source, notes=notes+['共通原点を用いる図は手法間の平均差を保持。分布幅は同期系を含み、センサー単体の分解能ではない。'])
    diagnostics = {'cfd_delta_vs_amplitude': ('サンプル波高 [mV]', 'template − linear CFD50 [ps]'),
                   'cfd_delta_vs_phase': ('線形CFD50のサンプリング位相 [0,1)', 'template − linear CFD50 [ps]'),
                   'residual_vs_amplitude': ('サンプル波高 [mV]', 'fit残差RMS [mV]'),
                   'chi2_vs_amplitude': ('サンプル波高 [mV]', 'χ²/ndf（不採用fitも含む）')}
    if name in diagnostics:
        x, y = diagnostics[name]
        return spec('テンプレート時刻推定の診断相関', x, y, '各イベントの有限な診断量の組をTGraph.SetPoint。件数のTH2.Fillではない。',
                    sources=source, notes=notes, population='fit成立イベント。χ²図は有限χ²の不採用fitも含む。詳細は保存条件とfailure_countsを参照。')
    return unverified('未登録の時刻解析図')


def own_images(directory):
    """Stop at nested analyses; their own guides are linked from the parent."""
    for path in sorted(directory.rglob('*')):
        if not path.is_file() or path.suffix.lower() not in IMAGE_SUFFIXES: continue
        relative = path.relative_to(directory)
        if any(part.startswith('.') for part in relative.parts): continue
        if any((parent/'conditions.json').is_file() for parent in path.parents if parent != directory and directory in parent.parents): continue
        yield relative


def root_objects(relative, directory, analysis):
    """Known object names for current ROOT products; never invent legacy objects."""
    name = relative.stem
    methods = [(n, w) for n in (2, 3, 4) for w in ('A', 'A2', 'Q')]
    references = []
    if (directory/'xy_histograms.root').is_file():
        if name.startswith('delay_vs_'):
            references.append(dict(file='xy_histograms.root', objects=[name]))
        if analysis == 'pixel_position_check':
            m = re.fullmatch(r'(method_valid|common_9)_(x|y)_reconstruction_hist2d', name)
            if m:
                prefix, a = m.groups()
                references.append(dict(file='xy_histograms.root', objects=[f'{prefix}_{a}_reconstruction_n{n}_{w}' for n, w in methods]))
            m = re.fullmatch(r'(method_valid|common_9)_(x|y)_(stddev|bias|rms|valid_fraction|reconstructed)_projection_overlay_(weights|channels)', name)
            if m:
                pop, a, metric, layout = m.groups()
                references.append(dict(file='xy_histograms.root', objects=[f'{pop}_{a}_{metric}_n{n}_{w}_{layout}' for n, w in methods]))
            m = re.fullmatch(r'(method_valid|common_9)_(.+)', name)
            if m and not references:
                pop, metric = m.groups()
                if metric in ('x_bias_um', 'y_bias_um', 'x_stddev_um', 'y_stddev_um', 'x_rms_um', 'y_rms_um', 'valid_fraction', 'n_valid'):
                    references.append(dict(file='xy_histograms.root', objects=[f'{pop}_{metric}_n{n}_{w}' for n, w in methods]))
        m = re.fullmatch(r'(mean_delay_ns|stddev_ns|stderr_ns)_(x|y)_projection', name)
        if m:
            metric, a = m.groups()
            references.append(dict(file='xy_histograms.root', objects=[f'{metric}_{a}_projection_C{ch}' for ch in range(1, 5)]))
    if (directory/'channel_maps.root').is_file() and re.fullmatch(r'.+_xy_C[1-4]', name):
        references.append(dict(file='channel_maps.root', objects=[name]))
    if (directory/'maps.root').is_file() and name.endswith('_xy') and name != 'amplitude_maps_xy':
        references.append(dict(file='maps.root', objects=[name]))
    if (directory/'graphs.root').is_file() and name.startswith('propagation_delay_vs_'):
        references.append(dict(file='graphs.root', objects=[name]+[f'{name}_C{ch}' for ch in range(1, 5)]))
    return references


def write_plot_descriptions(directory, *, strict=True, overrides=None):
    directory = Path(directory)
    d = read_json(directory/'conditions.json')
    if not d and (directory/'geometry_summary.csv').is_file(): d = {'analysis': 'geometry_check'}
    children = sorted(p.parent.relative_to(directory).as_posix() for p in directory.rglob('conditions.json')
                      if p.parent != directory and not any(s.startswith('.') for s in p.relative_to(directory).parts))
    # Only direct nested analyses in the guide index; avoid listing grandchildren twice.
    children = [p for p in children if not any(p.startswith(q+'/') for q in children if p != q)]
    entries = []
    evidence = {p.name: read_json(p) for p in directory.glob('*.json') if p.name not in ('plot_descriptions.json', 'conditions.json')}
    evidence = {name: value for name, value in evidence.items() if isinstance(value, dict)}
    for relative in own_images(directory):
        record = (overrides or {}).get(relative.as_posix()) or describe(relative, d, directory)
        record = dict(record, file=relative.as_posix())
        resolved_sources = []
        for source in record['sources']:
            if (directory/source).is_file():
                resolved_sources.append(source)
            else:
                for parent in relative.parents:
                    if (directory/parent/source).is_file():
                        resolved_sources.append((parent/source).as_posix()); break
        record['root_objects'] = root_objects(relative, directory, d.get('analysis'))
        resolved_sources += [r['file'] for r in record['root_objects']]
        record['sources'] = list(dict.fromkeys(resolved_sources))
        # Retain per-plot counts/axis ranges already saved by the plotting code.
        for filename, data in evidence.items():
            candidates = []
            for key in ('densities', 'figures'):
                if isinstance(data.get(key), list): candidates.extend(data[key])
            for candidate in candidates:
                if not isinstance(candidate, dict): continue
                if candidate.get('name') == relative.stem or candidate.get('file') == relative.name:
                    record.setdefault('saved_plot_metadata', {})[filename] = candidate
        entries.append(record)
    unknown = [r['file'] for r in entries if not r['verified']]
    if strict and unknown:
        raise ValueError('Register graph definitions before completing the analysis: '+', '.join(unknown[:10]))
    conditions_file = directory/'conditions.json'
    document = dict(schema_version=SCHEMA_VERSION, analysis=d.get('analysis') or 'gaussian_legacy',
                    conditions_file='conditions.json' if conditions_file.is_file() else None,
                    conditions_sha256=hashlib.sha256(conditions_file.read_bytes()).hexdigest() if conditions_file.is_file() else None,
                    generator_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                    policy='Descriptions only; figures, ROOT/CSV, conditions and COMPLETE remain untouched. Effective values come from saved conditions, never current defaults.',
                    effective_conditions=quality_context(d), plots=entries, child_guides=[p+'/PLOTS.md' for p in children],
                    unverified_plots=unknown)
    lines = ['# グラフの説明', '', f'解析：`{document["analysis"]}`。図 {len(entries)} 件。', '',
             '各図の軸・Fillする値・集計単位・母集団を以下に示します。元の結果や解析条件は変更していません。', '',
             '## 用語と読み方', '',
             '- reconstruction：再構成した座標そのもの。bias：再構成座標−stage座標の平均的なずれ。',
             '- 位置再構成のstddev：位置ごとの残差の標本標準偏差。RMS：biasを含む残差の二乗平均平方根。時刻解析のstddevは到達時刻の標本標準偏差。',
             '- 重心再構成座標 = Σ(wᵢ×電極座標ᵢ)/Σwᵢ。重みはVoltage、Voltage²、Charge。Chargeは保存条件の閾値交点間の波形積分 [mV ns]。',
             '- TH1/TH2.Fill：イベントごとにビンへ加算。色が件数の2D分布と、位置別統計値のマップを区別してください。',
             '- SetBinContent型マップ：各位置の平均・幅・割合などをビンの値に設定。色はイベント件数とは限りません。',
             '- 射影比較：有効なXY位置の統計値を同じX/Yごとに等重み平均。全イベントを混ぜた標準偏差ではありません。', '',
             '電極表示がある図では、stage軸の半透明帯やXYの輪郭は電極領域です。候補中心のサンプリング区間（幾何診断の赤枠）とは区別します。電極の座標・対応は保存されたgeometry／electrode CSVを参照してください。', '',
             '## この実行の保存条件', '',
             '条件は当時の保存値です。未記録の値を現在の既定値で補完していません。個別図の母集団・追加条件も参照してください。', '',
             '```json', json.dumps(document['effective_conditions'], ensure_ascii=False, indent=2), '```', '']
    if conditions_file.is_file(): lines += ['詳細：[conditions.json](conditions.json)。', '']
    if children:
        lines += ['## 子解析の説明', '']+[f'- [{p}]({quote(p)}/PLOTS.md)' for p in children]+['']
    lines += ['## 図ごとの説明', '']
    if not entries: lines += ['このディレクトリ直下の解析が所有する画像はありません。子解析の説明を参照してください。', '']
    for r in entries:
        lines += [f'### [{r["file"]}]({quote(r["file"])})', '', r['title'], '',
                  f'- 横軸：{r["x"]}', f'- 縦軸：{r["y"]}', f'- 色・系列：{r["color"]}',
                  f'- Fill／描画する値：{r["fill"]}', f'- 集計：{r["aggregation"]}', f'- 母集団・選別：{r["population"]}']
        lines += [f'- 補足：{note}' for note in r['notes']]
        if r['sources']: lines += ['- 数値・定義の参照：'+ '、'.join(f'[{p}]({quote(p)})' for p in r['sources'])]
        if r['root_objects']:
            lines += ['- 対応ROOTオブジェクト：'+ '、'.join(f'`{q["file"]}` 内の '+ ' / '.join(f'`{o}`' for o in q['objects']) for q in r['root_objects'])]
        if r.get('saved_plot_metadata'): lines += ['- この図の保存済み件数・軸情報：`plot_descriptions.json` の同名エントリを参照。']
        lines += ['']
    # Generate both contents before writing either file; callers finalize only on success.
    (directory/'plot_descriptions.json').write_text(json.dumps(document, ensure_ascii=False, indent=2)+'\n')
    (directory/'PLOTS.md').write_text('\n'.join(lines))
    return document


def backfill(base):
    base = Path(base)
    dirs = {p.parent for p in base.rglob('conditions.json') if not any(s.startswith('.') for s in p.relative_to(base).parts)}
    dirs.update(p.parent for p in base.rglob('geometry_summary.csv') if not any(s.startswith('.') for s in p.relative_to(base).parts))
    records = []
    for directory in sorted(dirs, key=lambda p: (-len(p.parts), str(p))):
        # Historical results can predate COMPLETE, but incomplete staging runs are excluded above.
        data = write_plot_descriptions(directory, strict=False)
        records.append(dict(directory=directory.relative_to(base).as_posix(), plots=len(data['plots']), unverified=data['unverified_plots']))
    lines = ['# 解析結果のグラフ説明一覧', '', '各リンク先で、軸・色・Fill値・集計・母集団・保存条件を確認できます。', '',
             '元のPNG・ROOT・CSV・conditions.json・COMPLETEは変更せず、説明ファイルだけを追加しています。', '']
    lines += [f'- [{r["directory"]}]({quote(r["directory"])}/PLOTS.md)（図{r["plots"]}件）' for r in sorted(records, key=lambda r: r['directory'])]
    (base/'PLOTS.md').write_text('\n'.join(lines)+'\n')
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path)
    parser.add_argument('--backfill', action='store_true', help='Add/update guides for every non-staging analysis below this results directory')
    parser.add_argument('--allow-unverified', action='store_true', help='Historical metadata only: mark unknown definitions explicitly instead of failing')
    args = parser.parse_args()
    if args.backfill:
        records = backfill(args.directory)
        print(json.dumps(dict(analyses=len(records), plots=sum(r['plots'] for r in records), unverified=[r for r in records if r['unverified']]), ensure_ascii=False))
    else:
        doc = write_plot_descriptions(args.directory, strict=not args.allow_unverified)
        print(f'Graph descriptions: {len(doc["plots"])} figures in {args.directory}')


if __name__ == '__main__':
    main()
