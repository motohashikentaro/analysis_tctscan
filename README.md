# analysis_tctscan

Runの測定目的・センサー番号・原点の共有関係は [Run台帳](docs/run_catalog.md) を参照してください。
2026-12-07のユーザー説明に基づき、先行研究、#4/#3センサーの測定群、テスト／ミス測定、T字スキャンを区別して記録しています。
容量対策でWSLを終了する際の保存済み進捗と再開手順は [ストレージ整理後の再開メモ](docs/restart_after_storage_cleanup.md) に記録しています。

TRCと測定点CSVをROOTへ変換し、平均波形、1D波高、XYマップ、個別ショットの時刻を解析します。

解析コード・ROOTデータ・結果・旧検証記録をこのプロジェクト内に統合しています。`data/` と `review/` は実ディレクトリです。旧ソースと仕様書は `review/original_sources/`、旧ガウシアン時刻解析の結果は `results/<Run>/peak_timing/gaussian_legacy/`（100ショット版は `gaussian_legacy_first100/`）に置いています。通常の解析は `bin/` のプログラムを使用してください。

`review/` 内の従来のスクリプト・ログは、旧構成と当時の入力を使った検証記録です。現在のコードの再検証には以下の `make test`、`make regression` などを使用します。統合時のファイル対応とSHA-256は `review/migration_20261203.json` に記録しています。

## ビルドと検証

```bash
conda activate root_env
make -j2
make test
make test-template
```

`root-config` が示すコンパイラ・C++規格・ROOTライブラリを使用します。ビルドはプロジェクトのルートで行います。
プロジェクトを移動・改名した場合も `make` を実行してください。出力先の基準パスを更新し、必要なオブジェクトを自動で再ビルドします。

既存の実データ・数値結果との比較は次のコマンドです。

```bash
make regression
```

`tests/reference/` の旧数値結果（CSV・ROOT計11ファイル、SHA-256付き）と `data/` の既存3Runを読み、新しい検証結果を `build/regression_*/` に保存します。要約は `build/regression_report.json`、各コマンドのログは検証ディレクトリに残ります。比較用データ以外の旧平均波形・1D波高・XY結果は整理済みで、必要に応じて現行コードで再生成します。

実TRCの再変換比較には、`data/scan_20261021_154341.csv` と同Runの `_2dYX/` 内のTRCも必要です。現在は変換済みROOTだけを置いているため、この比較は `SKIP` と表示し、要約を `passed_with_skips` にします。CSV・TRCを配置すると自動で比較を再開します。

## 共通の品質条件

**現行のfeature入力解析は [feature解析の手順とcondition](docs/feature_analysis.md) を参照してください。**
`config/feature_analysis_conditions.json`の名前付きconditionを組み合わせ、既定の信号選別は8 mVです。
波高・leading chはイベント波高の平均を使います。出力はPNG・PLOT.md・CONDITIONS.mdと下位の最小検証記録です。
旧Resultに依存せず、電極設定がないRunの位置再構成は明示的に省略します。
以下に残る15 mV、生波形からの性能解析、イベントCSV、特定日付の手順は旧経路・比較用の記録です。
これらの全面整理は⑤で行い、現在の標準手順と混同しないでください。

性能評価の既定値は [`config/analysis_quality.json`](config/analysis_quality.json) に集約しています。
現在は波高15 mV以上、S/N 5以上、有効数20以上、baseline 48–51 ns、signal 51.5–56.5 nsです。
C++のCFD・テンプレート時刻評価、Pythonの位置再構成、Charge積分閾値の既定値はこの設定を参照します。
設定変更後は `make` と `make check-position-resolution` で再ビルドしてください。
CLIで明示した条件はその実行に限った上書きとして条件JSONに保存します。

全ショットの平均波形・波高マップ・leading ch選択用の平均波形は、品質カット前の選択ショットで計算します。
性能評価では非clipped・ピークが信号窓端でないことも要求し、各手法が必要とする信号に共通閾値を適用します。
位置再構成は従来どおりleading信号に波高・S/Nを要求し、重心に含める弱いchには同じ波高カットを追加しません。
CFD交点、Chargeの積分境界、テンプレートfitのchi2/ndfなどは手法固有の追加条件です。
テンプレート作成用の200–350 mV・S/N 20は性能評価の閾値とは別の学習条件です。
条件JSONには共通設定のスナップショットも保存します。詳細と今後の変更ルールは [AGENTS.md](AGENTS.md) を参照してください。
旧出力の `conditions.json` は当時の条件の記録であり、設定変更だけでは更新されません。

## 使い方

### 生波形ROOTからfeature ROOTへの抽出

```bash
conda activate root_env
make -j2 bin/extract_features
./bin/extract_features data/scan_20261021_154341.root \
    data/features/scan_20261021_154341.linear_cfd50_v1.root \
    --condition linear_cfd50_v1
make test-features
```

1サンプル（測定点）の各イベントを、1エントリー＝1イベント・ch別4要素配列の`features` TTreeへ保存します。
波高・S/Nなどによる採用判定を含めず、8 mVのCharge、8 mV／波高50%のToT、CFD50などを計算します。
抽出条件と入力・コードの識別情報はROOT内のJSONに保存します。既存ファイルは上書きしません。
枝一覧・計算定義・確認用の一部抽出は [feature ROOT仕様](docs/feature_root.md) を参照してください。
現在は共通schema 2の`linear_cfd50_v1`を実装しています。時刻はDouble_tで、整数のピーク番号は保存しません。
fit診断枝も共通形式に含めます。`template_fit_v1`は将来用の予約で、現時点では明示エラーになります。

### 測定ジオメトリの簡易チェック

```bash
conda activate root_env
python tools/check_scan_geometry.py
# 特定のファイルだけ確認する場合
python tools/check_scan_geometry.py data/scan_20261023_102045.root
```

引数なしでは `data/*.root` を対象に、`scan_info` の座標だけを読みます。
各軸の点数・最小値・最大値・範囲（最大−最小）・隣接座標間隔を端末と
`results/geometry_check/geometry_summary.csv` に出力します。単位はµmです。
一定でないピッチは全種類を `;` 区切り、固定軸は `fixed` と表示します。
座標は浮動小数点誤差を避けるため小数点以下6桁に丸めて比較します。

XとYの両方が変化する測定では、実際の測定点のXY投影を
`<Run>_geometry.png` に保存します。図にはX×Yの点数・範囲・ピッチとZ範囲を記載します。
Zが変化する場合もXY投影であり、独立した3D格子とは仮定しません。
`xy_missing_grid_points` はX座標集合×Y座標集合に対する未測定座標数で、
途中終了や非矩形領域の確認に使えます。未測定座標があるときのピッチは、
保存された座標の間隔であり、取得時の設定値を保証するものではありません。
`xy_duplicate_entries` は同一XYへの追加測定数です。`--output-dir` で保存先を変更できます。
マップは測定点配置の確認用で、信号強度のマップではありません。

平均波形：

```bash
./bin/average_waveforms data/scan_20261021_154341.root \
    --events 0,84,168 --segments 0:1999 --tag all_shots_trigger
```

1D波高：

```bash
./bin/scan_amplitude data/scan_20261021_164141.root \
    --baseline-window-ns 48:51 --signal-window-ns 51.5:56.5 \
    --tag standard
```

threshold確認用のショット別Voltage・Chargeヒストグラム（既存の全ショット特徴量を使用）：

```bash
python tools/plot_threshold_histograms.py \
    results/scan_20261022_112522/position_resolution_check/all_runs_20261207/features/features.csv \
    results/scan_20261022_112522/threshold_histograms/all_shots_20261208_v2 \
    --channel 1 --electrodes config/electrodes/scan_20261022_112522.csv
```

横軸に主目盛・補助目盛を付け、全範囲・低信号域の各ヒストグラムを対数／線形の縦軸で保存します。
指定chの距離別Voltage・Chargeはイベント数の2D分布と、距離ごとの平均・中央値・16–84百分位を表示します。
距離は電極中心からの走査軸Yの差（符号付き／絶対値）。絶対距離では同じ距離の両側を合算します。
Voltageは全有限値、Chargeは既存の積分値（閾値以下のQ=0を含み、定義不能は除外）を使います。
Charge積分閾値・時間窓は入力の`extraction.json`を参照します。出力先は未作成のディレクトリを指定してください。

1chのVoltage分布を電極間の区間ごとに重ね書きする場合：

```bash
python tools/plot_electrode_voltage_overlay.py \
    results/scan_20261022_112522/position_resolution_check/all_runs_20261207/features/features.csv \
    results/scan_20261022_112522/threshold_histograms/C1_electrode_intervals_20261208 \
    --channel 1 --electrodes config/electrodes/scan_20261022_112522.csv
```

電極中心Yを境界とした区間（両端の電極外側も含む）で全ショットを分けます。
境界上の測定点はYが大きい側の区間に含め、電極上の測定点も残します。
全範囲・低波高拡大について、生の件数／各区間の全有限件数で面積を1に揃えた確率密度を保存し、
各図の左右に線形／対数の縦軸を並べます。拡大表示でも規格化の分母は全範囲の件数です。

Charge積分閾値8・10・15 mVの比較（CSVを作らず、結果はPNGのみ）：

```bash
make build/charge_threshold_histograms
mkdir -p build/charge_threshold_comparison_20261208
./build/charge_threshold_histograms data/scan_20261022_112522.root \
    build/charge_threshold_comparison_20261208/histograms.json
python tools/plot_charge_threshold_comparison.py \
    build/charge_threshold_comparison_20261208/histograms.json \
    results/scan_20261022_112522/threshold_histograms/charge_thresholds_8_10_15_20261208
```

1回のROOT走査で、共通の`pulse_charge.h`を使用して3閾値のChargeを再計算し、メモリ内で集計します。
波高・S/Nの性能カットを追加せず、各閾値以下のQ=0を含め、積分不能は除外して件数を凡例に示します。
全範囲・0–100 mV nsの各図を線形／対数で出力します。結果ディレクトリにはPNGだけを保存し、
条件・集計JSON・図の説明書は`build/`の監査ディレクトリに保存します（PNGにも説明・条件を埋め込み）。
出力先のJSONと結果ディレクトリは既存結果を上書きしない新しい名前を指定してください。

1 mVも加える場合は、集計コマンドの末尾に`1 8 10 15`を指定します。
例えば監査JSONを`build/charge_threshold_comparison_1_8_10_15_20261208/histograms.json`、
PNG出力先を`results/scan_20261022_112522/threshold_histograms/charge_thresholds_1_8_10_15_20261208`
とし、親の監査ディレクトリを作成してから同じ2コマンドを実行します。
従来の8・10・15 mVの色は維持し、1 mVを赤で追加します。

XYマップ：

```bash
./bin/scan_xy_maps data/scan_20261021_154341.root \
    --baseline-window-ns 48:51 --signal-window-ns 51.5:56.5 \
    --tag standard
```

leading chのpropagation delayマップ：

```bash
./bin/propagation_xy_maps data/scan_20261021_154341.root \
    --cfd-fraction 0.5 --min-amplitude-mv 15 --min-snr 5 --min-valid 20 \
    --tag cfd50
```

各位置で、トリガー基準で平均した4ch波形の `baseline - minimum` が最大のchを選びます。
そのchを位置ごとに固定し、個別ショットの立ち上がりCFD時刻を計算します。
トリガーからの到達遅延をpropagation delayとし、基準位置との差やch間の固定遅延補正は行いません。
既存のamplitudeマップの順位（最小電圧順）とは区別しています。同じamplitudeなら小さいch番号を優先します。

表示値は有効ショットの到達時刻の平均［ns］です。既定の品質条件は振幅15 mV以上・S/N 5以上、
clippedでない・ピークが信号窓端でない・CFD交点が存在することです。各閾値とCFD割合は上の引数で変更できます。
有効ショットが `--min-valid` 未満の位置は灰色で表示します。平均化はtrigger方式に固定します。
`--segments`、時間窓、`--tag`、`--output-dir` は既存解析と共通です。

出力は `results/<Run>/propagation_xy_maps/<tag>/` です。

- `propagation_delay.csv`：選んだchの各ショットの時刻、振幅、ノイズ、S/N、採否・理由。
- `position_values.csv`：leading/subleading ch、amplitude差、同値フラグ、件数、平均・中央値・標準偏差・標準誤差［ns］。
- `failure_counts.csv`：位置別の除外理由と件数。
- `maps.root` と10枚のPNG：平均・中央値の到達遅延、標準偏差・標準誤差［ps］、有効率・件数、leading ch・振幅・振幅差、有効マスク。
- `conditions.json`、`COMPLETE`：条件・定義・ソース識別情報と正常終了の記録。

ROOT内のマスクされた時間ビンは0を仮置きするため、必ず `valid_mask_xy` と併せて使用してください。
標準偏差・標準誤差には2件以上が必要です。`--min-valid 1` の場合も1件だけの位置ではこれらを描画しません。
CSVは件数が少なくても計算可能な統計値を保存し、`map_valid` で描画対象かを区別します。
leading chの切替による段差には読み出し系のch間遅延差も含まれます。

既知波形による検証は `make test`、非正方XY入力からCSV・ROOT・PNGまでの独立照合は `make test-propagation` で実行できます。

1Dスキャンのpropagation delay：

```bash
./bin/propagation_scan data/scan_20261021_164141.root \
    --segments all --cfd-fraction 0.5 --min-amplitude-mv 15 --min-snr 5 --min-valid 20 \
    --tag cfd50_1d
```

XYマップと同じleading chの選択・CFD・品質条件・時間窓を使います。
スキャン軸は入力の `source_trace_directory` の `1dX` / `1dY` / `1dZ` から判定します。
出力先は `results/<Run>/propagation_scan/<tag>/` です。CSV3種・`conditions.json`・`COMPLETE` に加え、次を保存します。

- `propagation_delay_vs_voltage.png`：横軸は各位置のleading chの平均波形の信号波高（baseline − minimum）［mV］。
- `propagation_delay_vs_stage_position.png`：横軸はスキャン軸のステージ位置［µm］。既存の `config/electrodes/<Run>.csv` があれば電極領域も表示し、設定を `electrode_bands.csv` として保存します。
- `graphs.root`：上の2グラフ（PNGと同じ名前の `TGraphErrors`）と、各leading ch別の `_C1`〜`_C4` 系列。

どちらも各位置につき1点、有効ショットの平均遅延［ns］を描き、縦の誤差棒は標準誤差です。
leading chごとに色・マーカーを分け、`--min-valid` 未満の位置は描画から除外します。
有効位置がなくても空のグラフと説明を出力します。`--min-valid 1` で1ショットだけ有効な場合は平均のみを描画し、
標準誤差はCSVで空欄、ROOTで誤差0（誤差棒なし）とします。横方向の誤差棒は付けません。
leading chに限定せず、各位置のC1〜C4を独立に解析したグラフも出力します。
各chに同じ品質条件と `--min-valid` を適用し、各ch自身の信号波高を使用します。
いずれも位置・chごとの平均遅延＋標準誤差で、4chを色・マーカーで分けて重ねます。

- `propagation_delay_vs_voltage_all_channels.png`：各chの平均波形の信号波高［mV］に対する遅延。
- `propagation_delay_vs_stage_position_all_channels.png`：ステージ位置に対する各chの遅延。電極領域も表示。
- `graphs.root`：同名のグラフと各chの `_C1`〜`_C4` 系列も保存。
- `all_channels_delay.csv`：全位置・全ショット・4chのCFD時刻と採否・理由。
- `channel_position_values.csv`：位置・chごとの信号波高、件数、平均・中央値・標準偏差・標準誤差、描画可否 `graph_valid`。
- `all_channels_failure_counts.csv`：位置・ch別の除外理由と件数。

`position_values.csv` の `map_valid` は1Dでも描画対象を示します（`ix` / `iy` はXY用のため0）。
`make test-propagation` では1DのX・Y・Z、品質条件による除外、平均・標準誤差、ROOT・PNG出力も検証します。

個別ショットの時刻解析（テンプレートCFD50と線形CFD50の比較）：

```bash
./bin/peak_timing data/scan_20261021_164141.root \
    --events 80,110,140 --segments 0:1999 --channels 2,3,4 \
    --plot-segments 1,11,51 --tag template_comparison
```

テンプレートは評価対象点によらずラン全体の偶数ショットから作り、比較は指定範囲の奇数ショットのみで行います。
`--plot-segments` にも奇数を指定してください。通常のサンプル・区分線形補間・テンプレート曲線、CFD50・ピーク位置、
残差を重ねて確認できます。ガウシアン解析は削除しました。既存の結果ファイルは変更しません。

作成条件はpol2振幅200–350 mV、S/N 20以上、非飽和などの品質条件です。
各位置・chから一様reservoir samplingで最大100本、位置間のラウンドロビンで最大2000本/chを選び、
初期作成および各更新・最終検査で最低100本必要です。足りなければ条件を自動緩和せず停止します。
`--template-amplitude-mv`、`--template-min-snr`、`--template-min-count`、`--template-max-count`、
`--template-per-position`、`--template-seed` で設定できます。詳細は `--help` を参照してください。

評価の品質条件は振幅15 mV・S/N 5以上、フィットchi2/ndf ≤3です。作成用の200 mV下限は評価には使いません。
線形CFD50とフィットCFD50は両方成功した同じショットで比較し、成功率・失敗理由も保存します。
`summary.csv` の `performance_valid` は共通有効数が `--min-valid`（共通既定20）以上かを示します。
不足時は診断用の統計値をCSVに残しますが、性能分布図には不足を表示します。
到達時刻分布とピーク時刻分布は共通の原点だけを引いて表示し、手法間の平均差を保持します。
CSVの時刻は元のトリガー基準のns、時刻差は列名どおりpsまたはsamplesです。
分布の標準偏差は同期系の揺らぎを含み、センサー単体の時間分解能ではありません。

保存したテンプレートを同じランの別位置へ再利用する例：

```bash
./bin/peak_timing data/scan_20261021_164141.root \
    --events 60 --segments 0:1999 --channels 2,3,4 --plot-segments 1 \
    --template-input results/scan_20261021_164141/peak_timing/template_comparison/templates \
    --tag template_reuse
```

`--template-input` とテンプレート作成条件の同時指定は拒否します。ROOT内容・ch・時間窓が一致する必要があります。
初期条件で全chが作成成功するとは限りません。今回のランのC1は残差選別後の候補不足で停止することを確認しています。
関数の使い方は `docs/reuse.md`、数値定義は `docs/numerical_definitions.md` を参照してください。

時間窓の既定値はベースライン `48:51 ns`、信号 `51.5:56.5 ns` です。上の時間窓の引数は省略できます。別の値を指定すると、その窓だけを変更できます。

TRC変換の書式は `./bin/trc_to_root INPUT_BASE [OUTPUT.root]` です。`INPUT_BASE` にはCSVの `.csv` とトレースディレクトリの `_1dX` / `_2dYX` などを除いた共通名を指定します。既存のROOTファイルは上書きしません。既存3Runの変換済みROOTは `data/` から参照できます。

詳細な引数は各実行ファイルの `--help` で表示できます。従来の `--events`、`--segments`、`--segment-start`、`--nsegments`、`--alignment`、`--output-dir` も利用できます。`--segments` と個数による指定は併用できません。

## 結果

既定の保存先は `results/<Run名>/<解析名>/<条件ラベル>/` です。`--tag` が条件ラベルで、既定値は `standard` です。

```text
results/scan_20261021_154341/
    average_waveforms/all_shots_trigger/
        conditions.json
        summary.csv
        averages.root
        waveforms/event_00084.png
        waveforms/event_00084.csv
        COMPLETE
    scan_xy_maps/standard/
        conditions.json
        channel_values.csv
        position_values.csv
        maps.root
        amplitude_maps_xy.png
        ...
```

- 平均波形は測定点別のPNG・CSVと、全選択点をまとめた `averages.root` を出力します。
- 1D波高は `amplitudes.csv`（従来の4ch）と `position_values.csv`（位置ごとの合計値・leading/subleading ch）を出力します。位置に対するグラフは4ch・Total Voltage・Leading + subleading Voltageの6系列です。
- Total Voltageは各chの `baseline - minimum` の和です。Leading + subleading Voltageは、平均波形の最小電圧順で選ぶ2chの同じ量の和です。同値では小さいch番号を優先します。
- 各解析のグラフ・凡例では波高をVoltageと表記します。既存ファイル名・CSV列名・コマンド名は維持します。
- 1D電圧と位置再構成の標準偏差・RMSは縦軸を0始まりとします。位置再構成の有効率は0〜1、符号を持つバイアスは負側も表示します。
- 1D位置再構成ではバイアス図に加え、ステージ座標を横軸、イベントごとの再構成座標を縦軸とする散布図を9方法で出力します。各方法の有効イベントと9方法共通の有効イベントを別々に表示します。
- 位置再構成のCharge積分閾値は共通JSONの `charge_threshold_mv`（既定8 mV）です。Voltage選別・S/N選別は `--min-amplitude-mv 0 --min-snr 0` で無効化できます。`--png-only` は一時領域の中間CSV・ROOTを処理後に削除し、条件と図説明を埋め込んだPNGだけを保存します。
- 1Dグラフには `config/electrodes/<Run>.csv` の電極領域を色帯で表示します。Yスキャン（`scan_20261022_112522`）は中央4電極をC4・C3・C2・C1、両端を灰色のGNDとして識別します。位置分解能の標準偏差図は0〜100 µmに固定します。
- common_9の1D分解能・バイアス・再構成位置散布図には、ch数ごとにVoltage・Voltage²・Chargeを重ねる図と、手法ごとに2・3・4chを重ねる図を追加します。いずれも電極の色帯を表示します。
- XY解析はチャンネル別・位置別CSV、11個のTH2Dを含むROOT、7枚のPNGを出力します。
- 時刻解析は `peak_timing.csv`、`summary.csv`、`failure_counts.csv` を出力します。
- `templates/` にテンプレートと格子CSV、`template_selection.csv` にラン全体の候補選別件数、`template_uses.csv` に選択候補の全更新履歴を保存します。
- `template_validation.csv` は評価点×ch×振幅帯の有効件数・残差・chi2です。`distributions/event_*/` はCFD50・ピークの分布比較と振幅／位相診断、`waveforms/event_*/` は元波形・フィットと残差図です。

`conditions.json` に入力、実際に使用した測定点・ショット番号、時間窓、平均方式、実行引数、ソースのSHA-256を保存します。正常終了時に結果ディレクトリを確定し、`COMPLETE` を置きます。同じ保存先が存在するときは停止するため、比較する条件には別のラベルを付けます。`--output-dir` では保存先全体を指定できます。

入力パスは実行位置を基準に解釈し、既定の結果保存先はビルドしたプロジェクトの `results/` を基準にします。

## コードを読む・再利用する

最初に [app/average_waveforms.cpp](app/average_waveforms.cpp)、[include/waveform_data.h](include/waveform_data.h)、[include/rootfile_reader.h](include/rootfile_reader.h)、[include/waveform_analyzer.h](include/waveform_analyzer.h) を読むと、読み込みから計算までを追えます。

| 場所 | 内容 |
|---|---|
| `include/` | データ構造、条件、公開する関数・クラス |
| `src/` | 読み込み・数値計算・描画・保存の実装 |
| `app/` | 各解析の条件指定と処理の組み合わせ |
| `bin/`, `build/` | 実行ファイル、ビルド・検証生成物 |
| `tools/` | バイナリ表示、ゲイン確認などの診断 |
| `tests/` | 既知波形、ROOT入出力、既存結果との比較 |

関数の使用例は [docs/reuse.md](docs/reuse.md)、計算の定義は [docs/numerical_definitions.md](docs/numerical_definitions.md) にまとめています。

今回の確認範囲と一致結果は [docs/validation.md](docs/validation.md) に記録しています。

診断ツールは入力ファイルを指定して使用できます。

```bash
python3 tools/vertical_gain_check.py data/scan_20261021_154341_2dYX/C1--scan--00000.trc
```

## 初回テンプレートフィットのチェック

条件の検討用に `checks/template_fit/` を用意しています。
`make check-template-fit` 後、`./build/check_initial_fit INPUT.root` で、更新前の初期テンプレートに対する
全選択候補のχ²分布と、χ²区間ごとの代表波形・フィット・残差を保存します。
χ²>3の波形も表示し、通常解析の閾値は変更しません。詳しくは `checks/template_fit/README.md` を参照してください。


11/30 hemtg
・2dで、各ピクセルでの再構成で2000セグメント中どれくらいが再構成できて残っているのか
・アンプ→電圧
・各軸のラベル
・テンプレートフィットはいらない
・ステージの移動方向を元にして、座標と対応
・再構成位置のずれはスキャッターでみたい
・9条件での比較
・total chargeないし電圧の位置依存性　遠方では電荷の欠損が生じているのでは？
・セグメント・ショットといった変な用語は使わない。セグメント→イベント。測定点→サンプル？
・電圧とcharge、それぞれの再構成で性能差が出るのは、フィットができていない関係？正しくピークのフィットをし、電圧の評価ができれば、chargeと同性能でるかも

・timingも位置再構成に使えるかも。
・（total電圧減少も位置再構成に使える？）

## 2Dへの現行解析の展開（テンプレート解析は凍結）

```bash
conda activate root_env
make -j2 bin/propagation_xy_maps bin/scan_xy_maps check-position-resolution
python tools/analyze_xy.py data/scan_20261021_154341.root --tag shared_quality15_xy_20261205
```

全イベント・共通品質条件で、Runごとの電極検出、9方法の位置再構成、全ch独立のCFD遅延を実行します。
電極は100 µm角・500 µmピッチで、候補数や配置を2×2に限定せず、未読み出しの候補も残します。
固定のRun別座標は使いません。ch対応が曖昧なら再構成だけ止め、診断・CFD・波高結果を保存します。
stage X/Y対再構成座標・遅延のイベント分布は2Dヒストグラム、1Dの重ね書き相当はX/Y射影グラフとします。
射影は最低有効数を満たす位置別統計の等重み平均です。9条件のXYマップも別途出力します。
位置軸のあるPNGとROOTイベントヒストグラムには、そのRunで判定した電極領域を表示します。
既存のテンプレート解析コード・過去の解析結果は変更せず、新しいtagに保存します。
詳細・出力・判定条件は [checks/position_resolution/README.md](checks/position_resolution/README.md#現行の2d解析テンプレート解析は凍結) を参照してください。

## グラフの説明書（全解析共通）

各解析結果に `PLOTS.md`（日本語）と `plot_descriptions.json` を同時出力します。
図の実ファイルごとに、何を示すか、軸・単位・色、Fillする変数／描画する値、
1イベントと1点の関係、集計・射影・品質条件、参照CSVと対応ROOTオブジェクトを説明します。
C++は共通の `ResultWriter::Finish()`、Pythonは `tools/plot_descriptions.py` を使い、
説明を出力してから完了を確定します。新規図の説明が未登録の場合は正常終了させません。
登録・更新のルールは [AGENTS.md](AGENTS.md) を参照してください。

既存結果の説明は [results/PLOTS.md](results/PLOTS.md) から一覧できます。
保存された当時の条件を使用しているため、旧8 mV条件などを現在の15 mVへ読み替えません。
元の結果を再計算・変更せず、説明だけを追加・更新するコマンドは次のとおりです。

```bash
python tools/plot_descriptions.py results --backfill
```

共通出力の検証：`python tests/test_plot_descriptions.py`。
