# ピクセルセンサーの位置再構成チェック

通常解析とは独立した試作です。1D/2Dの実測ステージ座標を使い、
ステージ0、走査範囲の中心、センサー中心が一致するとは仮定しません。
波形入力は既存ROOT形式の4chですが、ピクセル配置を2×2には限定しません。
1×4、L字、離れた4ピクセルの読み出しや、走査格子の非正方形にも対応します。
読み出していない電極を含め、電極候補数は4に制限しません。

## ビルドと電極位置の確認

```bash
conda activate root_env
make -j2 check-position-resolution
python checks/position_resolution/check_position.py data/scan_20261021_154341.root \
  --segments 0:99 \
  --output-dir results/scan_20261021_154341/position_resolution_check/geometry_100shots_v1
```

`--pixels` を省略すると、波形から電極位置を調べるところまで実行します。
`--segments` 省略時は全ショットです。`--events` で測定点も指定できますが、
電極候補検出には走査線全体、または完全なXY格子を選んでください。
1D/2Dの判別には実際のX/Y座標の変化を使います。Z追従は許容します。

既定値の定義元は共通設定 `config/analysis_quality.json` です。
Voltage選別の `--min-amplitude-mv` は既定15 mV、Charge積分の `--threshold-mv` は `charge_threshold_mv` に従い既定8 mVです。
`--min-amplitude-mv 0 --min-snr 0` で位置再構成の波高・S/N選別を無効化できます。
電極候補の信号検出率には共通の波高・S/N条件を使い、Charge積分閾値から独立させます。

既定の波形窓は既存解析と同じ、baseline 48–51 ns、signal 51.5–56.5 nsです。
`--baseline-window-ns` と `--signal-window-ns` で変更できます。

### 電極候補の意味

- 各測定点で、どれかのchが15 mVより大きくS/N≥5となるショットの割合を求めます。
  飽和信号は「信号あり」に数えますが、位置再構成では使いません。
- 有効測定ショット20件以上、信号検出率≤0.1の連続領域を抽出します。
- 等間隔の走査では、一時的に15 mVを超える点による分断を抑えるため、
  電極幅の40%以下の短い切れ目を連結します。元の信号検出率は図・CSVに残します。
- 電極幅100 µmと前後の測定座標から、電極中心が取り得る区間を求めます。
  前後の測定点に挟まれない領域や、大きすぎる無信号領域は採用しません。
  周囲の信号検出率も確認し、走査範囲外縁の無信号領域を電極と誤認することを抑えます。
- 電極候補間で500 µmピッチと整合する原点位置の区間を調べます。
  ピッチとの整合性は診断情報として出し、不整合を無理に補正しません。
- 周囲の振幅からchの対応候補を出しますが、自動で確定しません。

`--pad-size-um 100`、`--pitch-um 500`、`--max-dark-hit-fraction 0.1` は変更可能です。
部分照射で電極上でも信号が残る場合は、`--max-relative-amplitude 0.6` を追加できます。
この場合、局所最大振幅に対して60%以下に落ち、前後で応答が回復する狭い谷も
候補に含めます。`evidence=local_amplitude_minimum_approximate` として区別し、
谷の最小点を中心候補、電極半幅＋半ステップを暫定の位置幅として出します。
これは厳密な位置区間ではなく、部分照射・応答分布によるずれがあり得ます。
無信号領域からの候補は `bounded_dark_block` です。相対振幅による候補抽出は既定では無効です。
現段階の自動検出は**ステージ軸と平行な正方形電極**が対象です。
回転や不完全なXY格子がある場合も、既知のピクセル座標をCSVで与える位置再構成は可能です。
回転角の自動推定、部分遮光の光学モデル、未観測電極の自動補完は行いません。

粗いスキャンでも、測定間隔を用いて中心の候補区間を作れます。
ただし100 µm電極を全く踏まなかった場合、そのRunだけでは電極位置を確定できません。
候補がなければ候補0件を出し、走査範囲の中心やステージ0から電極位置を捏造しません。
別Runの座標を使う場合は、取り付け・ステージ座標系が共通であることを確認してください。

1Dでは走査と直交する座標を空欄にします。走査線の固定座標を電極中心とはみなしません。
候補区間はサンプリング上の区間であり、ビーム径、部分照射、閾値による境界のずれを
含む信頼区間ではありません。また無信号領域には電極以外の原因もあり得るので図を確認してください。

## ピクセル座標を与えた9通りの比較

`pixels_template.csv` を作業用ファイルにコピーし、各chの代表座標を記入します。
設計上、電極中心とピクセル中心が一致するかも確認してください。
単位はµm、座標系は**ステージ座標系**です。例えば1×4配置なら次の形式です
（以下の数値は書式例で、実測した座標ではありません）。

```csv
channel,x_um,y_um
1,1200,-800
2,1700,-800
3,2200,-800
4,2700,-800
```

1Dで直交方向が未確定なら、その軸は全chを空欄にできます。
未確定軸の再構成・残差は出しません。走査している軸の座標は全ch必要です。
座標を全て与えた場合は1D測定でもX/Y両方の残差を保存します。

```bash
python checks/position_resolution/check_position.py INPUT.root \
  --pixels /path/to/pixels.csv --segments 0:99 \
  --output-dir results/RUN/position_resolution_check/centroid_100shots_v1
```

各ショットのbaseline差し引き振幅で順位を決め、上位2ch、上位3ch、全4chについて
重みA、A²、Qの9通りを比較します。Qでもch選択は振幅順位のままです。
完全同値は小さいch番号を優先します。X/Yそれぞれ重み付き平均を取り、
位置の非線形校正や、残差を小さくするための座標オフセット調整は行いません。

### chargeの暫定定義

負パルスを `s(t)=baseline−V(t)` として正向きに扱い、
各ショット・各chのbaseline−8 mV（`--threshold-mv 8`）を使います。
主ピークを挟む最寄りの前後の交点を、隣接サンプル間の線形補間で求めます。
左交点はbaseline窓終了以降、右交点はsignal窓終了以前に必要です。
ノイズで閾値を下回る切れ目があれば、主ピークを含む連続した部分だけを使います。

```text
Q = 閾値より上の積分 + 8 mV × (右交点時刻 − 左交点時刻)
```

内部は実サンプルの超過電圧をdt付きで足し上げ、内部両端の半サンプル分を調整し、
交点までの端数区間を線形な三角形で加算します。
これは交点と実サンプルを結ぶ区分線形波形の積分と等価ですが、
波形フィット・平滑化・新しい時間格子への再サンプリングはしません。
下側は交点間の長方形です。交点の斜面をbaselineまで外挿する定義ではありません。
この解釈は暫定として `conditions.json` に記録します。

Qの単位はmV nsです。共通の電圧→電荷換算係数は重心で相殺されるため適用しません。
ch間のゲイン補正は未実装です。読み出し系の相対ゲインが同じか確認が必要です。
8 mV以下のchはQ=0とし、失敗とは区別します。8 mVを超えて交点が得られない場合は失敗です。
選んだch数と、実際に正の重みを持つch数を両方保存します。

### 品質と統計

- leading chに振幅≥15 mV、S/N≥5を要求します（`--min-amplitude-mv`、`--min-snr`）。
- 選択したchの飽和、窓端ピーク、不正な波形・窓、負の振幅はその方法で除外します。
  弱いchごとのS/N閾値は課しません。
- A²でも負の振幅を二乗して採用しません。重み和が非正・非有限なら除外します。
- Qでは選択chの交点不成立も除外します。閾値以下のQ=0とは区別します。
- 各方法の有効ショットと、9方法すべて成功した共通ショットでそれぞれ評価します。
- 各測定点で、残差dut−stageの平均（bias）、標本標準偏差（N−1）、RMSを保存します。
  標準偏差を√Nで割りません。異なる位置の残差を混ぜて分解能にはしません。
- 表示は20件以上を既定とし（`--min-valid`）、少数例の計算可能な統計値もCSVに残します。
  ビーム径やステージ揺らぎの差し引き、校正座標の系統誤差伝播は行いません。

## 出力

| ファイル | 内容 |
|---|---|
| `features/features.csv` | 全選択ショット×chの振幅、ノイズ、Q、上側面積、長方形面積、交点、品質理由 |
| `point_features.csv` | 位置別の信号検出率、ch別振幅中央値、飽和率 |
| `electrode_candidates.csv` | 電極中心候補とサンプリング区間、chの対応候補 |
| `geometry.json`、`geometry_check.png` | 走査範囲・中点、ピッチ整合性、座標未確定の理由、診断図 |
| `pixels_template.csv` | 空欄の座標入力ひな形 |
| `pixels_used.csv` | `--pixels` で与えた座標の記録 |
| `reconstruction.csv` | 各ショット×9方法の使用ch、重み、再構成座標、残差、採否・共通採否 |
| `position_summary.csv` | 位置×方法×標本集団の分解能・バイアス・RMS・有効率 |
| `failure_counts.csv` | 位置×方法の最初の失敗理由別件数 |
| `method_valid_*.png`、`common_9_*.png` | 各評価量の9方法比較（1Dグラフ／2D点マップ） |
| `method_valid_<axis>_reconstruction_scatter.png`、`common_9_<axis>_reconstruction_scatter.png` | 1Dのみ。ステージ座標に対するイベントごとの再構成位置を9方法で比較 |
| `reconstruction_scatter.json` | 散布図の軸範囲・各パネルのイベント数・選択定義 |
| `common_9_<axis>_stddev_overlay_weights.png` | 1Dのcommon_9分解能。2/3/4chの各パネルでVoltage・Voltage²・Chargeを重ね書き |
| `common_9_<axis>_stddev_overlay_channels.png` | 1Dのcommon_9分解能。Voltage/Voltage²/Chargeの各パネルで2・3・4chを重ね書き |
| `common_9_<axis>_bias_overlay_weights.png` | 1Dのcommon_9バイアス。2/3/4chの各パネルでVoltage・Voltage²・Chargeを重ね書き |
| `common_9_<axis>_bias_overlay_channels.png` | 1Dのcommon_9バイアス。Voltage/Voltage²/Chargeの各パネルで2・3・4chを重ね書き |
| `common_9_<axis>_reconstruction_scatter_overlay_weights.png` | ch数ごとにVoltage・Voltage²・Chargeの再構成位置散布図を重ね書き |
| `common_9_<axis>_reconstruction_scatter_overlay_channels.png` | 手法ごとに2・3・4chの再構成位置散布図を重ね書き |
| `common_9_scatter_overlays.json` | 重ね書き散布図の系列別件数・座標範囲・表示条件 |
| `common_9_overlays.json` | 重ね書き図の系列・軸範囲・表示条件 |
| `electrode_bands.csv`、`plot_conditions.json` | 電極の色帯定義、読み出し/GNDの対応、分解能図の縦軸範囲 |
| `conditions.json` | 実行条件、暫定定義、入力MD5、ソース・抽出バイナリSHA256 |
| `COMPLETE` | `geometry_only` または `evaluated` の正常終了記録 |

`--pixels` なしでは再構成以降の出力は作りません。
2Dマップは測定座標の中点をビン境界とする隙間のない面表示で、無効・未測定ビンは灰色です。
既存の出力先には上書きしません。失敗時は `.名前.partial_*` に診断用の途中結果を残します。
正式な保存先への確定は全処理が成功した後です。

1Dグラフでは標準偏差の縦軸を0〜100 µmに固定し、RMS・電圧は0始まり、有効率・信号検出率・飽和率は0〜1で表示します。
バイアスは符号を含めて表示します。2Dマップの縦軸はステージ座標です。

電圧・バイアス・標準偏差・RMS・有効率・散布図に電極領域の色帯を描きます。
既知Runの定義は `config/electrodes/<Run>.csv` で共通管理し、読み出しch別の色とGNDの灰色をROOT・Python両方で使います。
中心は15 mV条件の全イベントから検出した候補位置、帯幅は既存の電極幅100 µmです。色帯は電極領域を表し、電極中心の推定区間とは区別します。
定義がないRunのPython図では、候補中心と `--pad-size-um` から候補の帯を描きます。

`scan_20261022_112522` のYスキャンは、座標の低い順にGND・C4・C3・C2・C1・GNDです。
約−2020/450 µmを両端のGND、約−1570/−1070/−560/−60 µmを中央4読み出し電極として表示します。
`electrode_candidates.csv` の `electrode_role`・`readout_channel`・`electrode_label` にこの対応を記録し、GNDのch番号は0にします。

1Dでは既存のバイアス図に加え、横軸をステージ座標、縦軸を再構成座標とする散布図を追加します。
走査軸について、各方法で成功したイベントと9方法共通のイベントを別々に描画し、既存の `min_valid` 条件を適用します。
各点は平均値ではなく1イベントで、破線は再構成座標＝ステージ座標です。座標は負値も含めた元のステージ座標系で表示します。
method_validのNは「成功イベント数／入力イベント総数」です。全測定点の件数を合計し、成功件数が `min_valid` 未満で描画から除かれる測定点も集計に含めます。成功数と描画数が異なる場合は `Plotted` も併記します。common_9のNは従来どおり描画イベント数です。

common_9の位置分解能とバイアスには、手法を重ねる図と使用ch数を重ねる図を追加します。各図は3パネルで、既存のcommon_9・最低件数条件を使います。stddevの縦軸は0〜100 µm、biasは符号を含む共通の自動範囲とし、0の基準線を表示します。stddev・biasの重ね書き図には電極領域の色帯と凡例を表示します。

再構成位置の散布図にもcommon_9の同じ2種類の重ね書きを追加します。各点は1イベントで、間引き・座標ジッター・平均化は行いません。3系列を色とマーカーで区別し、半透明で表示します。Nは各系列の描画イベント数で、電極の色帯と再構成座標＝ステージ座標の破線も表示します。

## 検証

```bash
./build/test_position_charge
python checks/position_resolution/test_check.py
```

解析解のある三角パルスで積分・端数交点・長方形・閾値以下・交点不足・飽和を確認します。
Python検証では、原点を含まない2×3電極配置、1Dの4電極、粗い走査での位置区間、
未観測電極、非2×2のch座標、9重心の数値、同順位、方法別・共通の採否を検査します。
人工ROOTの非正方形2×3走査からCSV・PNG出力、残差の符号、上書き拒否まで確認します。

## 今回の実データ試行

以下は旧条件（Voltage 8 mV、Charge 20 mV）による試行記録です。
既存3Runについて、全測定点のsegment 0–99を使って試行しました。
出力先は `results/<Run>/position_resolution_check/centroid_provisional_100shots_v1/` です。
座標入力は `results/position_resolution_check_inputs/<Run>_provisional.csv` にあります。

| Run | 走査 | 試行に使ったch中心座標（C1→C4） |
|---|---|---|
| `scan_20261021_154341` | XY | (−50,−50), (−550,−50), (−50,−550), (−550,−550) µm |
| `scan_20261021_164141` | X | X=−50,−550,−1050,−1550 µm、Y未確定 |
| `scan_20261022_112522` | Y | Y=−50,−550,−1050,−1550 µm、X未確定 |

**これらはチェック用の暫定座標です。** 波高・信号検出率の落ち込み、周囲のch応答と
500 µmピッチから対応づけたもので、設計図や独立測定による最終確定ではありません。
特にXYの位置は50 µm刻みの振幅の谷に基づき、1Dの直交方向は推定していません。
Y走査では読み出し4chより外側にも電極候補が1つ出ます。候補数を4には制限していません。
試行では `--max-relative-amplitude 0.6` も指定しています。

各Runで9通りの位置別バイアス・標準偏差・RMS・有効率と、全ショットの再構成CSVを
保存しています。最終的な性能の判断には、電極位置の確認と、低信号領域・閾値による
選別の影響を調べる必要があります。

## 現行の2D解析（テンプレート解析は凍結）

```bash
conda activate root_env
make -j2 bin/propagation_xy_maps bin/scan_xy_maps check-position-resolution
python tools/analyze_xy.py data/scan_20261021_154341.root --tag shared_quality15_xy_20261205
```

既定で全イベントを解析します。1Dと同じ共通品質条件を使い、CFD50、各ch独立の遅延評価、
9通りの位置再構成を実行します。テンプレート作成・フィット・評価は実行しません。
`--segments 0:99` は試行用、`--output-dir` は出力先全体の変更です。
`--min-amplitude-mv`、`--min-snr`、`--min-valid`、時間窓は両解析へ同じ値を渡し、
`--threshold-mv` はCharge固有の上書き、`--cfd-fraction` はCFD固有の上書きです。
平均波形によるVoltageマップと遅延図のVoltage横軸には性能評価カットをかけません。

出力先は `results/<Run>/xy_analysis/<tag>/` で、以下の3ディレクトリをまとめます。

- `position_resolution/`：各イベントの再構成、9条件マップ、ROOTイベント分布、X/Y射影比較。
- `propagation/`：leading chおよびC1〜C4のCFD時刻・採否、各chのXYマップ、
  stage X/Y・平均波形Voltageを横軸にしたイベント遅延の2Dヒストグラム、X/Y射影。
- `voltage_maps/`：選択した全イベントの平均波形に基づく波高マップ。Total Voltageも含む。

`xy_histograms.root` のイベント分布はイベントごとにTH2へFillし、色はイベント数です。
性能評価の最低有効数を満たす位置から、採用イベントを間引かず使います。
stage X/Yへの投影では、もう一方の座標をまとめます。再構成座標には元のステージ座標を使い、
イベント分布の図に再構成座標＝stage座標の破線を示します。
ROOTには分布の件数・Fill時の統計と電極領域の描画オブジェクトも保存します。

### 電極検出・ch対応

統合コマンドは `--auto-pixels` により、そのRunのデータから毎回電極位置を検出します。
固定のRun別電極座標は読みません。100 µm角の軸平行な正方形・500 µmピッチを前提とし、
1×4・L字・離れた電極など、2×2以外も扱います。候補数は4に制限しません。
無信号領域に加え、部分照射の局所的な波高の谷を既定で候補に含めます
（`--max-relative-amplitude 0.6`、0で無効）。未観測の電極を格子から自動補完しません。

各候補から50 µmより遠く150 µm以内の正方形の周囲領域について、ch別の波高中央値を使います。
読み出しchの対応を採用するには、周囲の応答が共通波高閾値以上であり、同じ候補で他chの最大応答の2倍以上、
同じchの次点候補の応答の1.25倍以上、かつ候補位置がピッチと整合する必要があります。
これらは幾何判定用の追加条件であり、イベント性能評価条件とは別に `geometry.json` に記録します。
読み出し対応が付かない候補は「unassigned」とし、GNDと断定しません。
接続しているchが4未満なら `--readout-channels 1,2,3` のように指定します。
不足するch数の方法は `insufficient_readout_channels` として無効にします。

要求したchの対応が曖昧な場合は、位置再構成を実行せず、電極診断・波高・CFD結果を保存します。
上位の `COMPLETE` と `conditions.json` は `geometry_unresolved` を明示します。
成功時は `evaluated` です。検出結果・ch対応・判断根拠は各実行の記録として保存し、別Runへ流用しません。

XY図には中心推定値に100 µm角の輪郭、stage軸の図にはそのX/Y射影を帯で表示します。
中心のサンプリング区間は `electrode_candidates.csv` と幾何診断図に別途残します。
Voltage vs delayなど位置軸のない図に電極領域は表示しません。

### 射影による重ね書き

1Dの重ね書き図に対応するものは、X/Yそれぞれの射影グラフです。
同じstage X（またはY）を持ち `min_valid` を満たす各XY位置の統計値を、**位置ごとに等重みで平均**します。
イベントをまとめ直した標準偏差や、イベント数で重み付けした標準偏差ではありません。
バイアス・標準偏差・RMS・有効率・平均再構成座標について、方法別の母集団とcommon_9を両方出力します。
平均再構成座標はstage座標＋位置別バイアスの射影です。
Voltage・Voltage²・Chargeを固定ch数で重ねる図と、2・3・4chを固定手法で重ねる図を作ります。
数値と寄与位置数は `xy_projections.csv`、グラフはROOTにも保存します。
標準偏差は0〜100 µm、有効率は0〜1です。9条件のXYマップは別途残します。

検証：`make test-xy`。完了した実データ出力の独立照合は
`python tests/verify_xy_outputs.py results/<Run>/xy_analysis/<tag>` です。

## Charge 8 mV・信号選別なし・PNGのみ（2026-12-08）

`--png-only` では中間CSV・ROOTなどをシステム一時領域に作り、終了時に削除します。
保存先はPNGだけです。実行条件と各図の説明はPNGの `conditions` / `plot_description`
iTXtメタデータに保存します。通常出力モードのJSON・PLOTS.mdは従来どおりです。
波高・S/N選別を外しても、非clipped・窓端ピーク除外・有効な重みとCharge交点の条件、
図の最低有効数20件は維持します。既存Runの同じ座標を使用します。

```bash
python checks/position_resolution/check_position.py data/scan_20261022_112522.root \
  --pixels results/scan_20261022_112522/position_resolution_check/all_runs_20261207/pixels_used.csv \
  --threshold-mv 8 --min-amplitude-mv 0 --min-snr 0 --png-only \
  --output-dir results/scan_20261022_112522/position_resolution_check/charge8_no_signal_cuts_png_20261208
python checks/position_resolution/check_position.py data/scan_20261023_120009.root \
  --pixels results/scan_20261023_120009/xy_analysis/all_runs_20261207/position_resolution/pixels_used.csv \
  --threshold-mv 8 --min-amplitude-mv 0 --min-snr 0 --png-only \
  --output-dir results/scan_20261023_120009/position_resolution_check/charge8_no_signal_cuts_png_20261208
```
