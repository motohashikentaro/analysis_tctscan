# feature入力の解析

生波形ROOT→feature ROOT→解析の順に実行する。通常解析はfeature schema 2を入力とし、
生波形・過去のResult・中間のイベントCSVを読まない。図としての平均波形だけは独立した生波形処理を使う。
テンプレートの抽出conditionは予約中で、この経路はテンプレート作成・fitを行わない。
将来のconditionでも同じschemaなら同じReaderで読める。

## 実行

```bash
conda activate root_env
make -j2
bin/extract_features data/scan_20261021_164141.root \
  data/features/scan_20261021_164141.linear_cfd50_v1.root \
  --condition linear_cfd50_v1
python tools/analyze_xy.py \
  data/features/scan_20261021_164141.linear_cfd50_v1.root \
  --tag feature_standard --selection signal8 --reconstruction centroid9
```

既存の入力・出力は上書きしない。`--samples 0,10:20`はサンプルID、
`--events 0:99`は各サンプル内のイベントIDで、範囲は両端を含む。
Run名はfeature内の入力元情報から得る。

| 解析単位 | コマンド（FEATUREはfeature ROOT） | 内容 |
|---|---|---|
| xy_analysis | `python tools/analyze_xy.py FEATURE --tag TAG` | 波高・時間・位置の統合。1D確認にも使用可能 |
| scan_amplitude | `bin/scan_amplitude FEATURE --tag TAG` | イベント波高平均と分布 |
| scan_xy_maps | `bin/scan_xy_maps FEATURE --tag TAG` | イベント波高平均の位置マップ |
| propagation_scan | `bin/propagation_scan FEATURE --tag TAG` | 各chとleading chのCFD統計・分布 |
| propagation_xy_maps | `bin/propagation_xy_maps FEATURE --tag TAG` | CFDのXY統計・分布 |
| position_resolution_check | `python checks/position_resolution/check_position.py FEATURE --tag TAG` | 設定座標による位置再構成・性能統計 |
| geometry_check | `python tools/check_scan_geometry.py FEATURE --tag TAG` | サンプル位置確認。電極自動判定はしない |
| threshold_histograms | `python tools/analyze_features.py FEATURE --analysis threshold_histograms --tag TAG` | 波高・Charge・ToT分布 |

すべて `python tools/analyze_features.py FEATURE --analysis NAME` でも呼び出せる。
C++の4つの解析コマンドはfeatureを検出すると新経路へ接続する。既存C++生波形経路は
旧数値の比較用として残るので、通常解析には必ずfeatureを渡す。
Pythonの旧生波形経路には `--legacy-raw`、旧CSV診断には `--legacy-csv` を明示する。
旧実装の削除・文書の全面整理は⑤で行う。

## condition

定義元は `config/feature_analysis_conditions.json`。別のレジストリは `--conditions-file PATH` で指定する。
値を変えたい場合は名前付きconditionを追加して選ぶ。組み合わせ名を保存先の階層にはしない。

| 分類 | CLI | 同梱condition |
|---|---|---|
| 採用条件 | --selection | signal8: 波高≥8 mV、S/N≥5、非clipped・窓端ピークでない。amplitude8: S/Nカットなし。all_events: 信号・clipped・窓端カットなし |
| 再構成 | --reconstruction | centroid9: 2・3・4ch×波高・波高二乗・Charge。centroid2: 2chの3手法 |
| 統計 | --statistics | standard: 最低有効数20 |
| 描画 | --plot | standard: 100 bins、130 dpi |

波高・ヒストグラム単独解析のselection省略時はall_events。時間・位置・統合解析はsignal8。
すべて実行時に明示選択でき、名前と実効値を保存する。
旧 `config/analysis_quality.json` の15 mVは旧経路の比較用既定値で、新解析の採用閾値ではない。
抽出窓・CFD比率・Charge定義はfeatureの属性であり、後段のconditionで変更したことにはできない。
all_eventsでも計算不能な値は利用しない。fitのχ²上限はselectionのmax_fit_chi2_ndf（既定null）で指定する。
fitが適用なしの線形featureにfitの採用条件を要求すれば、その条件を満たすイベントはない。

## 計算と母集団

- サンプル・chごとに、計算成立かつ有限な全イベント波高を算術平均する。
  clipped・窓端・波高・S/Nの解析カットはこの平均に適用しない。計算不能値の有効数は別途数える。
- leading chは上記平均が最大のchとしてサンプルごとに固定する。同値は小さいch番号。
  全chの平均が未定義ならleadingも未定義。品質カット後に別chへ置き換えない。
- 各chのCFDにはch独立の採用条件を適用。S/Nは有限なnoiseに対してheight≥min_snr×noise。
  正の波高・noise=0は既存定義同様に通り、保存されたS/NのNaNを0と扱わない。
- 位置再構成はイベントごとに波高順の上位chを選ぶ。波高・S/Nカットはイベントのleading chに適用し、
  弱いchには追加しない。選択chの計算状態・clipped・窓端等と、重みの成立は確認する。
  波高二乗でも負の波高を正の重みに読み替えない。Charge閾値以下の0は重み0として保持する。
- 方法別の有効母集団と、選んだ全手法に共通な母集団を分ける。common_validは
  centroid9なら9手法共通、centroid2なら3手法共通を意味する。
- stddevはN−1の標本標準偏差、stderrはstddev/√N、RMSは二乗平均平方根。
  residualは再構成−stage、biasはresidualの平均。min_validはサンプルごとに適用する。
- 固定stage座標への射影は、サンプル別統計値の等重み平均。イベント数で重み付けせず、
  位置間の遅延・biasを全イベントの幅へ混ぜない。寄与サンプル0なら欠測。
- XY位置と1DのX/Y/Z走査を扱う。Zだけが変化するときは波高・時間の横軸をZにする。
  XY焦点のZ追従はXY表示のまま扱う。位置再構成の未知軸は0で補わず欠測とする。

## 電極設定

既定は `config/electrodes/<Run>.json`、なければ同名のCSV。既存1Dの帯CSV（axis・center_um・channel等）を使える。
両方ある場合はJSONを使用し、実際の参照元を条件に記録する。
`--geometry CONFIG.json` またはCSVでも指定できる。JSONの書式例：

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

上記は書式の例で、実Runへ登録していない。JSONのRun名一致を検査する。
未設定なら位置再構成を省略しgeometry_not_configuredと記録する。時間・波高解析は続行する。
明示設定の欠落・不正はエラー。過去結果を探す・自動推定する・未知座標を0にする代替はしない。
結果ディレクトリを入力・条件・座標設定の保存場所にすることは禁止する。
電極自動決定専用コードと、再構成X対再構成Yへの図変更は④で扱う。

## 診断と全Run実行

```bash
python tools/plot_threshold_histograms.py FEATURE.root OUTPUT_DIR \
  --electrodes config/electrodes/scan_20261022_112522.csv --channel 1
python tools/plot_electrode_voltage_overlay.py FEATURE.root OUTPUT_DIR \
  --electrodes config/electrodes/scan_20261022_112522.csv --channel 1

python tools/analyze_all_runs.py --input-dir data/features \
  --feature-condition linear_cfd50_v1 --tag feature_standard --jobs 1
python tools/watch_all_runs.py results/all_runs/feature_standard
```

診断はfeatureと設定のX/Y電極座標を使う。距離は設定軸の差、区間は電極中心を境界とする[low, high)。
電極上のイベントも含める。ヒストグラムは重み1、区間別密度は区間の全有限件数とbin幅で規格化する。
全Run実行はfeature生成を暗黙に行わない。除外Runを設定から読み、同一Runの重複入力を拒否する。
一部だけのfeatureは既定で拒否し、確認用には--allow-partial-inputを明示する。
XYなら統合解析、1Dなら波高・時間・位置をそれぞれの解析単位に保存する。
この移行では1Dの1 Runを全イベントで検証した。全Runの変換・再解析は実行していない。

## 保存とメモリ

```text
results/<Run>/<解析単位>/<tag>/
  *.png
  PLOT.md
  CONDITIONS.md
  .internal/
    conditions.json
    validation.json
    plot_descriptions.json
    COMPLETE
```

CONDITIONS.mdはcondition名・実効値・電極設定を表示する。
内部には入力・コードの識別情報、件数・除外理由・数値計算の指紋・描画件数等の検証記録を保存する。
イベント別座標、CSV、解析ROOT、再描画用の集計データは保存しない。図の変更時は新tagで解析を再実行する。
処理完了と位置再構成まで評価できた状態は別であり、設定不足などを記録する。

ReaderはID・型・単位・配列長・完了状態・保存数を検査する。payloadは1サンプルずつ読み、
ID索引だけ全イベント分を保持。統計・表示範囲を決めるパスと、ヒストグラムをFillするパスの2回で処理する。
座標・ヒストグラムの数値はメモリ内だけで使い、全Runのpayloadを保持しない。
イベント分布の範囲外欠落があればエラー。図・説明・検証の成功後に出力を公開し、失敗を正常終了と扱わない。

## 検証

```bash
make test-features
make test-feature-analysis
make test
```

新試験は旧重心kernelとの比較、8 mV境界、弱いch、共通母集団、交互に現れるID、
schema不正、未知conditionの同一構造、元波形なしでの実行、出力・上書き防止、各コマンドの接続を確認する。
実データの独立照合は次の2つ。どちらも小さな検証JSONだけを出し、イベント表を生成しない。

```bash
build/verify_feature_migration RAW.root FEATURE.root REPORT.json
python tests/compare_feature_reconstruction.py FEATURE.root REPORT.json
```

前者は生波形から旧CFD・Chargeを独立計算してfeatureと比較する。
後者は旧位置再構成kernelと方法別・共通の採用母集団、座標を比較する。
平均波形の波高とイベント波高の平均の差は、意図した定義変更として別に試験する。
