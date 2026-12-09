# リファクタリングの検証記録

## 保存と構成

当初は元のディレクトリ全体を別名で保存し、ソース24ファイルのSHA-256が変わっていないことを確認しました。照合用一覧は `backup_source_sha256.json` です。2026-12-03に旧ソース・仕様書をこのプロジェクトの `review/original_sources/`、検証記録を `review/` へ統合しました。照合用一覧の相対パスは現在 `review/original_sources/` を基準に解釈できます。旧ディレクトリは不要です。

当初は旧データへのリンクを使用しましたが、現在の `data/` は22ファイルのROOTを持つ実ディレクトリです。解析コードは旧ソースをインクルードせず、`include/`、`src/`、`app/` に独立して実装しています。比較用の旧CSV・ROOTは `tests/reference/` に統合しています。元CSV・TRCを使う再変換比較は、入力がない場合には明示的にスキップします。

## ディレクトリ統合・改名（2026-12-03）

正式なプロジェクトディレクトリを `/home/motohashi/work/analysis_tctscan` にしました。別ディレクトリや圧縮バックアップは作成していません。

- `review/` を実体として統合し、旧ソース・仕様書を `review/original_sources/`、オシロスコープのPDFを `docs/` に配置。
- 旧ガウシアン解析の全4結果ディレクトリを `results/<Run>/peak_timing/gaussian_legacy/` または `gaussian_legacy_first100/` に配置。
- 旧平均波形・1D波高・XYの結果は、回帰テスト用11ファイル（約554 kB）を `tests/reference/` に残して整理。
- 元の755ファイルのうち709ファイルについて移設先のSHA-256を照合。残る46ファイルは再生成可能な結果・旧実行ファイルとして削除し、旧ディレクトリを廃止。ファイル対応は `review/migration_20261203.json` に記録。
- ROOTデータ22ファイルはinode・サイズ・更新時刻が不変であることを確認。
- `build/project_root.h` を生成して全オブジェクトの依存先に追加。移動後の `make` で結果保存先を更新でき、同じ場所での再実行では不要な再コンパイルが起きないことも確認。
- ホームとプロジェクトのVS Code設定、コンパイルデータベース、発表資料の画像抽出スクリプトのパスを更新。当時のログ・条件ファイル内のパスは履歴として維持。

改名・旧ディレクトリ削除後、`make -j2 all test check-template-fit check-position-resolution`、`make regression`、propagationの独立検証、初期テンプレート検査、位置再構成の5テストと電荷計算テストが成功しました。回帰比較ではCSV 5,157行とROOTマップ11個が旧数値結果に一致しました。実TRC再変換だけは元CSV・TRCがなく明示的にスキップし、`build/regression_report.json` は `passed_with_skips` です。

平均波形を `--output-dir` なしでも実行し、`results/scan_20261021_154341/average_waveforms/migration_20261203/` に正常終了することと、旧ディレクトリが再作成されないことを確認しました。今回のログは `build/migration_20261203/` にあります。

## 1D合計電圧・グラフ表記（2026-12-03）

`scan_amplitude` にTotal VoltageとLeading + subleading Voltageを追加し、4chと合わせて6系列を描画します。各ch独立のベースライン差し引き後の波高を合計し、leading/subleadingは既存の最小電圧順で選択します。追加値は `position_values.csv` に保存します。全現行解析のグラフ・凡例のamplitude表記をVoltageへ変更し、既存ファイル名・CSV列名・コマンド名は維持しています。

ビルド・単体テスト、`make regression test-propagation`、初期テンプレート検査、位置再構成の5テストが成功しました。実データのX/Yスキャンで既存4chの値が従来結果と一致し、追加CSVの順位・合計値もチャンネル別CSVから独立に照合しました。6系列のPNGも目視確認しました。元CSV・TRCがない実TRC再変換のみスキップしています。今回の回帰結果は `build/regression_xt5zt7ds/`、ログは `build/voltage_*.log` です。

## 1Dグラフの縦軸下限（2026-12-03）

1D電圧、位置再構成の標準偏差・RMS・電圧診断を0始まりとし、有効率・信号検出率・飽和率は0〜1に固定しました。バイアスの符号と2Dのステージ座標軸は維持します。ビルドと位置再構成の既存5テストが成功しました。

全1DのX（161点）・Y（311点）を各点2000イベントで再実行しました。位置再構成は従来の暫定ピクセル座標・閾値を使い、`centroid_provisional_all2000_zero_axis_20261203/` に保存しました。PNG生成時の軸範囲を計測し、各Runの非負量96パネルが0始まり、有効率パネルの上限が1であることを確認しました。検証記録は `build/scan_*_zero_axis_verification.json`、実行一覧は `results/position_zero_axis_20261203_1d_report.json` です。

電圧解析は `voltage_zero_axis_20261203/` に保存し、前回の `amplitudes.csv`・`position_values.csv` と完全一致することを確認しました。

## 1Dのステージ座標・再構成位置散布図（2026-12-03）

位置再構成の1D出力に `method_valid_<axis>_reconstruction_scatter.png` と `common_9_<axis>_reconstruction_scatter.png` を追加しました。各点は有効な1イベントで、横軸は測定点のステージ座標、縦軸は `reconstruction.csv` の再構成座標そのものです。9方法を同じ軸範囲で比較し、破線は座標が一致する直線です。既存の `min_valid` 条件を適用し、元の座標・バイアス図を維持しています。

既存5テストに、符号を持つステージ座標、残差との区別、方法別・共通の採否、低件数の除外、2Dでは追加しないことを確認するテストを加え、全6件が成功しました。X/Y両Runの `centroid_provisional_all2000_zero_axis_20261203/` に保存済みの全2000イベントの結果から計4枚を追加し、全36パネルの描画件数が位置別CSVの有効件数と一致することを確認しました。各図の範囲・件数・作図コードSHA256は `reconstruction_scatter.json`、実行一覧は `results/position_scatter_20261203_1d_report.json` に保存しています。

method_validの件数表示を `N = 成功イベント数 / 入力イベント総数` に更新しました。成功数は `min_valid` による描画除外前の全測定点の `n_valid`、入力数は同じ測定点の `n_requested` の合計です。成功数と描画数が異なる場合は `Plotted` を併記します。テストで両者の違いを確認し、X/Y両Runの図とメタデータを更新しました。common_9のPNGは更新前とバイト単位で一致することを確認して維持しました。実行記録は `results/position_scatter_event_counts_20261203_1d_report.json` です。

## 位置再構成の閾値を15 mVへ統一（2026-12-03）

位置再構成の `--min-amplitude-mv`（旧8 mV）と `--threshold-mv`（旧20 mV）の既定値をともに15 mVへ変更しました。単独の波形特徴抽出プログラムも15 mVを既定値とします。Chargeの15 mV交点・上側積分・長方形・合計値を三角波形の解析値と照合し、既定値を確認する人工ROOTの検証を含め、Pythonの全6テストと電荷計算テストが成功しました。

全1DのX（161点）・Y（311点）を各点2000イベントで再解析し、`position_resolution_check/centroid_provisional_all2000_threshold15_20261203/` に保存しました。従来の暫定ピクセル座標、S/N・品質条件を使用し、両閾値が15 mVであることを条件JSON・抽出JSONで確認しました。各RunのPNG17枚、縦軸範囲、散布図の入力数・成功数・描画数を照合済みです。実行記録は `results/position_threshold15_20261203_1d_report.json` にあります。

## 1Dの電極色帯・標準偏差0〜100 µm（2026-12-03）

`config/electrodes/<Run>.csv` に観測候補中心・電極幅100 µm・読み出し/GNDの対応を保存し、ROOTのTBoxとPythonの色帯で共通利用します。Yスキャンの6電極は低い座標からGND・C4・C3・C2・C1・GNDです。両端のGNDを読み出しchに含めず、候補CSVにも役割・ch番号（GNDは0）を記録しました。

位置再構成の7テストとビルドが成功しました。15 mV・各点2000イベントのX/Y結果について、電圧・バイアス・標準偏差・RMS・有効率・散布図を更新しました。Pythonの各Run17枚の全パネルでXは4本・Yは6本の帯があり、標準偏差の全パネルが0〜100 µmであることをPNG生成時に検証しました。元の位置別数値CSV・再構成CSVは維持し、ROOT電圧解析のCSVも前回の結果と一致しました。

位置再構成図は `centroid_provisional_all2000_threshold15_20261203/`、電圧図は `voltage_electrodes_20261203/` に保存しました。作図条件・検証結果は `plot_conditions.json`、実行一覧は `results/electrode_bands_20261203_1d_report.json` と `results/voltage_electrodes_20261203_1d_report.json` にあります。

## common_9の分解能重ね書き（2026-12-03）

1Dのcommon_9位置分解能について、`common_9_<axis>_stddev_overlay_weights.png`（2/3/4chの3パネルでVoltage・Voltage²・Chargeを比較）と `common_9_<axis>_stddev_overlay_channels.png`（Voltage/Voltage²/Chargeの3パネルで2・3・4chを比較）を追加しました。両方とも縦軸0〜100 µm、電極色帯なしです。

15 mV・各点2000イベントのX/Y両Runの保存済み位置別CSVから計4枚を生成しました。PNG生成時に全36系列の座標・標準偏差・最低件数によるマスクがcommon_9のCSVと一致すること、全12パネルの縦軸範囲と色帯がないことを確認しました。位置再構成の既存7テストも成功しました。図の構成・条件・検証記録は各出力先の `common_9_overlays.json`、実行一覧は `results/common9_overlays_20261203_1d_report.json` にあります。

## common_9のbias重ね書き・電極色帯の復活（2026-12-03）

common_9のbiasにも、ch数ごとに手法を比較する `common_9_<axis>_bias_overlay_weights.png` と、手法ごとにch数を比較する `common_9_<axis>_bias_overlay_channels.png` を追加しました。biasは再構成座標−ステージ座標の位置別平均を符号付きで表示し、0の基準線を入れます。stddev・biasの両方の重ね書き図で電極領域の色帯と凡例を復活させ、stddevの0〜100 µmは維持しました。

X/Yの全1Dについて、15 mV・各点2000イベントの保存済み結果から計8枚を生成・更新しました。全72系列の座標・stddev/bias・最低件数によるマスクをcommon_9の位置別CSVと照合し、色帯数、stddev範囲、biasの0基準線を検証しました。数値CSVのSHA256は作図前後で一致し、既存7テストも成功しました。記録は各Runの `common_9_overlays.json` と `results/common9_stddev_bias_bands_20261203_1d_report.json` に保存しています。

## common_9のreconstruction_scatter重ね書き（2026-12-03）

`common_9_<axis>_reconstruction_scatter_overlay_weights.png`（2/3/4chごとにVoltage・Voltage²・Charge）と `common_9_<axis>_reconstruction_scatter_overlay_channels.png`（手法ごとに2・3・4ch）を追加しました。1点は1イベントの再構成位置で、間引きや平均化を行わず、半透明の点・電極色帯・再構成座標＝ステージ座標の破線を表示します。凡例のNは各系列の描画件数です。

既存の散布図と重ね書き図でイベント配列を共用し、通常解析ではCSVを重複して読まないようにしました。既存7テストが成功し、15 mV・各点2000イベントのX/Y両Runで計4枚を生成しました。全36系列の件数をcommon_9位置別CSV、各系列の先頭座標を再構成CSVと照合し、電極帯・一致線・全描画点が軸範囲内であることも確認しました。元の数値CSVは維持しています。

条件・各系列の件数・検証結果は各Runの `common_9_scatter_overlays.json`、実行一覧は `results/common9_scatter_overlays_20261203_1d_report.json` にあります。

## 実行した確認

- ROOT 6.40.00の環境で `make -j2 all test` が成功。最終ビルドの警告・エラーはありません。
- 既知の線形波形、時間グリッドのずれ、N=1、端点、平均方式、波高と時間窓の数値テスト。
- ガウシアン100位相と固定乱数によるノイズ、飽和・同値・窓端の時刻解析テスト。
- XY/YXの向き、非正方格子、位置の許容幅、欠損・重複、最小電圧順と波高順の区別。
- ROOTの非連続測定点番号、ショットの交互配置、欠損・重複・ブランチ不足・配列長異常。
- 平均波形のROOT保存・再読み込みで、時刻・電圧・使用番号・件数が一致。
- 結果の正常終了、失敗時の途中結果処理、既存結果の上書き拒否。

## 旧実データとの比較

| 対象 | 確認範囲 |
|---|---|
| 平均波形 | 2Run・各3測定点・各2000ショット |
| 1D波高 | X方向161点、Y方向311点、全4ch |
| XYマップ | 169点、チャンネル別・位置別CSV、全11個のROOTヒストグラム |
| 個別ショット時刻 | 3Runの旧結果にある測定点、ショット0〜19、全4ch |
| 時刻集計 | 新しい行データからPython標準ライブラリで件数・平均・標準偏差・中央値を独立計算 |
| sample-index平均 | 測定点84のショット0・10・50を元ROOTから独立計算 |
| TRC変換 | 実データの2測定点、4000ショットを再変換。5ショット/点の計8160個の生値・電圧サンプル、および時間・座標・スケール情報を旧ROOTと比較 |

旧CSVとの比較は合計5877行で、数値差はありませんでした。ROOTマップの全ビン内容と軸境界も完全一致しました。PNG79枚の形式を確認し、平均波形・XY比較図・時刻フィット図を目視確認しました。

検証プログラムは `tests/regression.py`、機械可読な要約は `build/regression_report.json` です。全測定の全ショットを再解析した検証ではなく、上表の範囲で比較しています。

## 新しい結果構成の実行例

`results/scan_20261021_154341/average_waveforms/all_shots_trigger/` に、測定点0・84・168、ショット0〜1999の平均波形を出力しました。`conditions.json`、`summary.csv`、`averages.root` と測定点ごとのPNG・CSVを確認できます。

## Leading ch propagationマップ（2026-11-20）

- `make -j2 all test` が警告・エラーなく成功。既存のテストに加え、既知の三角波のCFD交点、
  10–90%時間差、ベースライン・振幅変更への不変性、ショットの時間オフセット、品質条件、
  複数・欠落交点、amplitude順と既存の最小電圧順の区別、平均・中央値・標本標準偏差・標準誤差を確認しました。
- `tests/regression_propagation.py` による2×3の非正方XY・非連続event番号・24ショットのROOT入力から、
  CFD時刻と統計値をPythonで独立計算し、CSVとROOTの配置・値を照合しました。
  毎ショットの最大amplitude chが入れ替わっても平均波形によるleading chが位置ごとに固定されること、
  低振幅位置と全位置マスク、除外件数、PNG、解析条件、無効引数・上書き拒否を確認しました。
  最終記録は `build/propagation_e2e_final.log`、生成物はログに示した検証ディレクトリです。
- 共有描画・出力処理を変更したため、既存の `make regression` も実行し、全検証が成功しました。
  記録は `build/propagation_existing_regression.log` と `build/regression_report.json` です。
- 実データ `scan_20261021_154341` の全169位置・各100ショット（0–99）で実行しました。
  有効ショット15,867 / 16,900、有効位置160 / 169、表示平均時刻52.4063–52.6202 nsでした。
  除外はclipped 1,027件、低振幅3件、低S/N 3件です。位置別の件数・平均を行CSVから独立に再計算し一致しました。
  結果は `results/scan_20261021_154341/propagation_xy_maps/cfd50_leading_100shots/` です。
  実データと検証用データの主マップを目視し、凡例と灰色マスクを確認しました。

これは100ショットを使った実行確認であり、全2000ショットの新解析結果ではありません。
既存のamplitude順位と解析定義は維持し、propagation解析に限ってamplitude最大のchを選択しています。

## テンプレートCFD50比較（2026-11-24）

- `root_env`（ROOT 6.40.00）で `make -j2 all test` 成功、最終ビルドに警告・エラーなし。
  記録: `build/template_checks_final.log`。
- 非対称パルスの人工波形で、偶数からの作成・ディザ・2回更新・規格化・固定seed再現性を確認。
  独立した小振幅100波形のToA誤差RMSEは5.09 ps。元の時間軸の37 fsシフトへの追従、
  振幅・ベースライン変更への不変性、飽和・非等間隔・短い記録・二重パルス・候補不足の除外、
  位置ごとの採用数の均衡、保存・読込の一致、破損ファイル・上書き拒否を確認。
- ROOT入出力を含む独立検証は `tests/regression_template.py`（`make test-template`）。
  3つの非連続測定点IDから、評価で指定していない強信号点もテンプレート作成へ使い、
  弱信号点は作成に使わないこと、候補の偶奇分離と位置均衡、線形CFD50・最小サンプル・集計値の
  Python独立再計算、既知時刻に対する精度、24枚のPNG、再読込後のCSV完全一致、
  ROOT識別子不一致・設定上書き・候補不足・偶数描画指定・既存出力への上書きの拒否を確認。
  320評価波形中302波形が共通比較対象、人工波形のToA RMSEは3.70 ps。
  要約は `build/template_regression_report.json`。このRMSEは人工波形での検証値であり、実測の時間分解能ではない。
- 共通出力・描画・引数処理を変更したため `make regression test-propagation` も実行し、すべて成功。
  ガウシアン時刻解析は意図的に置き換えたため、旧時刻CSVとの一致検証は新しいテンプレート検証へ変更。
  平均波形・波高・XY・変換の従来比較は維持。記録は `build/template_regressions_final.log`。
- 実データ `scan_20261021_164141` はラン全体の偶数からC2–C4のテンプレートを作成し、
  測定点60,80,110,140,160の奇数1–99（50ショット/点）を評価。
  750波形中306波形が共通対象。除外はhigh_chi2=316、low_amplitude=80、low_snr=42、
  minimum_ties=2、search_boundary=2、peak_at_signal_edge=2。
  完成後の作成用最終検査通過数はC2=267、C3=196、C4=134。
  出力: `results/scan_20261021_164141/peak_timing/template_comparison_v1/`。
  `summary.csv` の平均・標準偏差を行CSVからPythonで独立再計算して照合。
  要約は `build/template_real_report.json`、実行ログは `build/template_real_final.log`。
- C1は初回実データ確認時に更新2で89本となり最低100本を満たさず停止した。
  閾値を自動緩和せず、上記の実行確認はC2–C4に限定した。
  振幅・位置で形状が一致しない例があり、テンプレート導入による実測分解能の改善を確認したという結果ではない。
  波形重ね図・到達時刻分布を目視確認し、品質不合格のフィットもその理由を表示することを確認。

全ラン・全測定点・全奇数ショットでの性能評価はまだ行っていません。

## 初期テンプレート・初回χ²チェック（2026-11-24）

`checks/template_fit/check_initial_fit.cpp` を追加。`make check-template-fit` で `build/check_initial_fit` を作る。
通常アプリには追加せず、共通ライブラリに `BuildInitialPulseTemplate` の取得口だけを追加した。
同じ内部処理から初期作成直後に戻るため、通常の更新・品質選別条件は変更していない。

- `make -j2 all test` 成功。初期テンプレートでの全フィットと、通常ビルダーstage=1のχ²・採否・理由の一致も検査。
- `make test-template` 成功。既存テンプレート解析の入出力・独立時刻検証も通過。
- `python3 checks/template_fit/test_check.py` 成功。人工ROOTの120候補について、χ²>3も保存されること、
  区間・代表例順位、元サンプルとモデル補間、各点のχ²寄与と総和、ROOTのエントリー数、上書き拒否を独立確認。
  要約: `build/check_initial_fit_test_report.json`。
- ビルドの警告なし。ログ: `build/check_initial_fit_build.log`、`build/check_initial_fit_production_test.log`、
  `build/check_initial_fit_template_regression.log`、`build/check_initial_fit_e2e.log`。
- 実データ3ラン×4chで実行。出力は各ランの `template_fit_check/initial_chi2_v1/`。
  χ²の区間別合計と有限フィット件数、χ²=SSE/noise²、χ²/ndf、採否件数をCSVから独立再計算して一致。
  要約: `build/initial_fit_checks_summary.csv` と同名JSON。
- `scan_20261021_164141` の現行C1候補は989本、初回判定通過107本、χ²/ndf中央値9.35。
  全989本の有限χ²を残し、9区間から合計26例の重ね図を保存。
  χ²分布と10–20区間の代表例を目視し、曲線と標準化残差、元の判定理由の表示を確認。

以前のC1「975→108」は初回試行時の実装による記録。
その後の現行実装では候補振幅範囲をpol2振幅で判定しており、先にサンプル波高200 mV以上を要求する
旧試行の判定を外しているため、現在の候補数は989本になる。今回のチェックは現行 `peak_timing` と同じ選択である。
テンプレート作成用の波形自体への初回適合を調べたものであり、独立評価の分解能を示すものではない。

## 2026-12-05 性能評価の共通品質条件

位置再構成だけ15 mV、時刻解析8 mVという既定値の不一致を解消しました。
`config/analysis_quality.json` をC++の生成ヘッダとPythonの共通読込で参照し、
波高15 mV・S/N 5・有効数20・共通時間窓を性能評価の既定値としました。
ユーザーの指示により直接の波形確認と全ショット平均は維持しています。
`AGENTS.md` に今後の共通設定・変更・検証ルールを記録しました。

`make test test-propagation test-template check-position-resolution`、位置再構成のPython全8テストと
電荷計算の数値検証が成功しました。14/15/16 mVの境界、位置・時刻で共通のbaselineノイズ、
条件JSONの共通設定スナップショット、有効数不足時の `performance_valid` を検証しています。
ログは `build/shared_quality_final_checks.log` と `build/shared_quality_position_tests.log` です。

X（161位置）・Y（311位置）を各位置2000ショットで再解析し、到達時間・位置分解能を
各Runの `propagation_scan/shared_quality15_20261205/` と
`position_resolution_check/shared_quality15_20261205/` に保存しました。
共通設定のスナップショット、実効閾値、件数、描画マスク、平均・標準誤差とROOT系列を照合済みです。
到達時間の品質カット前の平均波高・leading chと個別ショットの波高・baseline・ノイズは旧結果と一致し、
旧有効ショットのうち15 mV未満だけが新たに除外されることを全chで確認しました。
実行検証記録は `results/shared_quality15_20261205_report.json` と
`results/shared_quality15_20261205_position_report.json` です。

## 2Dへの現行解析の展開（2026-12-05）

テンプレートを使用する解析は凍結し、検証でも実行していません。
`tools/analyze_xy.py` を追加し、Runごとの電極検出、9方法の位置再構成、
全ch独立のCFD、イベント分布TH2、X/Y射影と電極領域表示を実行しました。

- 新規 `tests/test_xy_analysis.py`：7件通過。6候補中4chのL字配置、1×4、Run座標移動、
  対応不明、接続ch不足、位置等重みの射影、TH2のFill統計・領域、空グラフを検証。
- 既存 `checks/position_resolution/test_check.py`：8件通過。既知重心、品質境界、
  非正方XYのROOT入出力、既存1D散布図、電極検出など。
- `build/test_propagation`、`build/test_position_charge` と
  `tests/regression_propagation.py`：通過。非正方XYの独立CFD計算、1DのX/Y/Z、
  平均・標準誤差・品質マスク・全ch系列・空／1イベント・上書き拒否を確認。
- 電極候補のない人工ROOTについて、統合処理が `geometry_unresolved` として正常保存し、
  再構成を実行せず、CFD・波高・診断を残すことを確認。

実データ `scan_20261021_154341` の169位置・各2000イベントを、共通15 mV条件で解析しました。
結果は `results/scan_20261021_154341/xy_analysis/shared_quality15_xy_final_20261205/` です。
4つの観測候補が読み出しchへ一意に対応し、`COMPLETE` は `evaluated` です。
自動検出された座標はC1=(-50,-50)、C2=(-550,-50)、C3=(-50,-550)、C4=(-550,-550) µmでした。
固定座標を入力した結果ではありません。局所振幅の谷による概算中心であることと、
中心のサンプリング区間を `electrode_candidates.csv`・`geometry.json` に保存しています。

出力はPNG135枚、ROOT5ファイルです。再構成のcommon_9は各方法315792イベント、
CFDはleading 315980イベント、全ch合計1253073 chイベントをヒストグラムに採用しています。
件数は各位置の最低有効数条件を適用した描画対象の数です。

```bash
python tests/verify_xy_outputs.py \
  results/scan_20261021_154341/xy_analysis/shared_quality15_xy_final_20261205
```

上記独立照合は通過しました。生のCFDイベントCSVから位置別平均・標準偏差を再計算し、
ROOTマップ・マスクと比較しました。採用イベント数・ヒストグラムのEntriesと積分・
時刻とVoltage/stage軸のFill統計、再構成の方法別／共通件数、射影の位置等重み平均も一致しました。
全採用イベントが通常ビン内にあり、アンダーフロー／オーバーフローへの欠落がないことと、
位置軸だけに電極領域オブジェクトがあることも確認しています。
100イベントの試行版と、電極未確定の人工入力も同じ独立照合を通過しています。

以前からある結果・条件JSONは変更していません。途中で中断した `.partial_*` は診断用の記録であり、
正式な結果として使用するのは上記の `COMPLETE` があるディレクトリです。

## グラフ説明書の共通出力（2026-12-05）

`tools/plot_descriptions.py` に共通の図定義と日本語説明書の出力を追加しました。
C++は `ResultWriter::Finish()`、Pythonは解析の確定前に呼び出します。
統合XY解析は補足図の追加後に子解析の説明を更新し、親に子の説明へのリンクを出します。
新規解析で未登録の図がある場合は完了を確定しません。

既存 `results/` の65解析ディレクトリ・1981画像に `PLOTS.md` と
`plot_descriptions.json` を追加しました。一覧は `results/PLOTS.md` です。
保存済みの旧条件をそのまま参照し、現行既定値による補完は行っていません。
`.partial_*` は対象外です。凍結中のテンプレート解析と旧ガウス解析は説明の追加だけで、再実行していません。
追加前の2686ファイルについてサイズ・更新時刻の一致を確認しました。

検証結果：

- `tests/test_plot_descriptions.py`：7件通過。旧8 mVの保存値、元ファイルのバイト不変、
  個別イベントのFillと平均波形Voltageの区別、bias／reconstruction／位置等重み射影、
  子解析リンク、途中結果の除外、未登録図の拒否、保存済み件数、既存全図の定義、
  引用符と空白を含むパスでのC++の正常終了前自動出力を検証。
- `checks/position_resolution/test_check.py`：8件通過。Pythonの位置再構成から説明書まで正常保存。
- `tests/regression_propagation.py`：1D X/Y/Zと非正方XYが通過。数値結果と画像件数は維持。
- 人工ROOTから `tools/analyze_xy.py` を実行し、電極未確定でも診断・CFD・波高の図と説明が揃い、
  親子の説明書とCOMPLETEが保存されることを確認。
- 幾何チェックの新規出力にも説明書が同時作成されることを確認。
- 既存説明書の対応ROOTオブジェクト1398個を20ファイルで照合し、全件存在を確認。

新規図を追加・変更するときは `make test-plot-descriptions`、既存結果への説明更新は
`python tools/plot_descriptions.py results --backfill` を使用します。
