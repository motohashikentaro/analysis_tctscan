# feature解析の使い方

操作方法の説明。計算・母集団・図一覧は[仕様](specs/README.md)、確認範囲は[検証](validation.md)を参照する。

## 公開入口

`conda activate root_env`でROOT・PyROOT・NumPy・Matplotlibの環境を有効にし、`make -j2`でビルドする。

| 処理 | 入口 |
|---|---|
| 特徴抽出 | `bin/extract_features`。[抽出・保存形式](feature_root.md) |
| 平均波形 | `bin/average_waveforms`。生波形ROOTを入力 |
| 1D／XY波高・Charge | `bin/scan_amplitude`／`bin/scan_xy_maps` |
| 1D／XY CFD | `bin/propagation_scan`／`bin/propagation_xy_maps` |
| 位置再構成 | `bin/position_reconstruction`。入力の形状で1D／XYを判断 |
| 分布・距離 | `bin/threshold_histograms` |
| 領域別分布 | `bin/electrode_voltage_overlay` |
| 一括実行・監視 | `tools/analyze_all_runs.py`／`tools/watch_all_runs.py` |

通常解析はfeature schema 2を入力とする。旧`--legacy-raw`・`--legacy-csv`・`--plot standard`、
`xy_analysis`・旧checksの入口は廃止した。各appの全指定は`--help`で確認できる。

## 単独実行

```bash
# 平均波形だけは生波形ROOT。サンプル指定必須、イベント省略時は全件。
bin/average_waveforms RAW.root --samples 0,84,168 --tag TAG

# 入力featureの抽出conditionはROOT内に記録される。
bin/scan_amplitude FEATURE.root --tag TAG
bin/scan_xy_maps FEATURE.root --tag TAG
bin/propagation_scan FEATURE.root --selection amplitude8 --tag TAG
bin/propagation_xy_maps FEATURE.root --selection amplitude8 --tag TAG
bin/position_reconstruction FEATURE.root --selection amplitude8 \
  --reconstruction voltage voltage_squared charge --tag TAG

# 電極設定はconfigを使用し、必要なら明示指定する。
bin/threshold_histograms FEATURE.root --tag TAG \
  --electrodes CONFIG.csv --channel 1
bin/electrode_voltage_overlay FEATURE.root --tag TAG \
  --electrodes CONFIG.csv --channel 1
```

サンプルIDは`--samples`、サンプル内のイベントIDは`--events`で指定する。
`0,10:20`の範囲は両端を含む。平均波形の全サンプルは`--samples all`を明示する。
通常feature解析はサンプル・イベント省略時に全件。部分抽出featureは検証用の`--allow-partial-input`が必要。

保存先は`results/<Run>/<app>/<tag>/`。`--output-dir PATH`でも指定できる。
既存出力は上書きしない。feature appの`--resume`は同じ入力・実効条件・コードの完了結果をスキップし、
未完了結果だけ再実行する。不一致なら別tagを使う。

## 通常の描画オプション

| 指定 | 用途 |
|---|---|
| `--annotations` | 図下部の詳細注記を表示（既定は非表示）。条件・件数のファイル記録は維持 |
| `--individual-plots` | まとめ図に加えて系列・パネルごとの単独PNGを生成 |
| `--x-range LOW:HIGH`／`--y-range LOW:HIGH` | 表示範囲。負値も指定可能 |
| `--color-range LOW:HIGH` | マップ・イベント密度の色範囲 |
| `--bins N`／`--dpi N` | イベント密度の分割数（2〜500）、PNG解像度（50〜300） |
| `--voltage-bin-width W`／`--charge-bin-width W` | 全範囲ヒストグラムのビン幅 |
| `--voltage-zoom LOW:HIGH`／`--charge-zoom LOW:HIGH` | 拡大ヒストグラムの範囲 |
| `--voltage-zoom-bin-width W`／`--charge-zoom-bin-width W` | 拡大ヒストグラムのビン幅 |

平均波形は`--x-range`・`--y-range`・`--individual-plots`と`--alignment trigger|sample-index`を使用する。
描画を名前付きconditionへ分離しない。実効範囲・ビン幅は記録に残る。図を描き直すときは解析を再実行する。

## 条件と電極設定

[condition仕様](specs/conditions.md)に従い、各appの既定値か別の名前付き処理を選ぶ。
選別は`all_events`／`amplitude8`、再構成は既定3種類。登録は`config/feature_analysis_conditions.json`、
別ファイルは`--conditions-file PATH`で指定する。関数追加は[構成・API案内](reuse.md)を参照する。
抽出条件を後段の指定で変更したことにはしない。

電極は`config/electrodes/<Run>.json`を優先し、なければ同名CSV。
明示の`--geometry`または`--electrodes`でも指定できる。
CSVは`axis,center_um,width_um,role,channel,label`。JSONの読出し座標は次の形式を使える。
これは書式例であり、実Runの登録値ではない。

```json
{
  "run": "example_run",
  "electrodes": [
    {"channel": 1, "x_um": 0, "y_um": 0},
    {"channel": 2, "x_um": 500, "y_um": 0},
    {"channel": 3, "x_um": 0, "y_um": 500},
    {"channel": 4, "x_um": 500, "y_um": 500}
  ]
}
```

Run・ch・単位・既知軸を検査する。表示する幅・役割は登録情報から取得する。
未設定では必要な解析・図を理由付きで省略し、明示した不正設定はエラー。
過去Resultを入力にせず、未知座標を0や自動推定値で補わない。

## 一括実行と監視

```bash
python tools/analyze_all_runs.py --input-dir data/features --tag TAG --jobs 2
python tools/watch_all_runs.py results/all_runs/TAG
```

形状に応じた波高・CFD・位置再構成の3appが既定。`--runs Run ...`で対象を選ぶ。
`--analyses scan_amplitude propagation_scan threshold_histograms`等でappを明示できる。
`--feature-condition`の既定は`linear_cfd50_v1`。入力ROOTの実メタデータで判断する。
通常の共通オプションと、`--selection-for APP=CONDITION`でapp別の選別を指定できる。
全appへ同じ選別を課す場合だけ`--selection`を明示する。

同じRun・app・tagで入力・実効条件・コードが一致する完了結果はスキップし、未完了appを再実行する。
別tagは全対象を新規実行する。同一tagに不一致の出力があれば起動前に停止する。
一部失敗でも他appは継続し、最後に失敗・省略を報告する。[一括実行仕様](specs/batch_analysis.md)を参照する。

## 保存・補助処理

[出力仕様](specs/output.md)に従い、人向けはPNG・PLOT・CONDITIONS、内部記録は`.internal/`へ置く。
再構成座標・イベントCSV・解析ROOT・再描画キャッシュは保存しない。
座標確認は[補助手順](run_geometry_check.md)で新Result作成後に一度行う。
テンプレートは[凍結資料](template_timing_frozen.md)を保持し、feature解析への移行では実行していない。
