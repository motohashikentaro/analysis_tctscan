# 生波形ROOTからfeature ROOTへの抽出

実装済みの抽出処理の使い方・保存形式の定義元。
後段解析の仕様は[仕様一覧](specs/README.md)、操作方法は[解析の使い方](feature_analysis.md)を参照する。
2026-12-09の文書整理では抽出コード・設定値・schemaを変更していない。テンプレートconditionは予約のまま。

サンプルは測定点、イベントは1回の波形取得を意味する。1サンプルに2000イベントがある場合、
feature TTreeにはそのサンプルについて2000エントリーを保存する。

## 実行

```bash
conda activate root_env
make -j2 bin/extract_features
./bin/extract_features data/scan_20261021_154341.root \
    data/features/scan_20261021_154341.linear_cfd50_v1.root \
    --condition linear_cfd50_v1
```

入力を順番に読み、全サンプル・全イベント・全chを抽出する。波高・S/N・clipped・窓端ピークによる
選別や、Run除外設定の適用はしない。既存出力は上書きしない。途中ファイルに書き、正常終了後に出力名を公開する。
生波形配列、固定窓Charge、平均波形、位置再構成結果、解析への採用判定は保存しない。
図としての平均波形は元の波形から独立に生成する。今後の波高マップやleading chの選択は、
イベントごとの波高を求めてから平均する。後段の図・conditionの対応状況は[feature解析経路](feature_analysis.md)を参照する。

## conditionと共通形式

`include/feature_conditions.h` と `src/feature_conditions.cpp` で、採用判定を含まない名前付きの抽出conditionを管理する。
省略時は `linear_cfd50_v1`。`--condition` と `--max-events` は任意の順序で指定できる。

| condition | 状態 |
|---|---|
| `linear_cfd50_v1` | 実装済み。元の取得点のピークと、線形補間による交点を使用 |
| `template_fit_v1` | 将来用の予約。現時点で指定すると出力を作らず明示エラー。線形法へ代替しない |

すべてのconditionは同じTTree名・枝名・型・4要素配列を使う。conditionの違いで枝を追加・省略しない。
テンプレートconditionの実装時には、波高・最小電圧・ピーク時刻・交点・Charge・ToT等をfit曲線から求め、
共通の枝へ保存する。比較用の元波形の特徴量を重複して追加しない。識別情報・座標・取得情報・clippedは元データの事実を保持する。
ノイズはbaseline区間の標本標準偏差として共通に扱う。fit固有の診断枝もすべてのconditionに存在し、
非fit手法ではNaN・点数0・適用なし状態を保存する。

schema 1から2への変更は、整数の `peak_index` の廃止と共通fit診断枝・conditionメタデータの追加。
旧形式をschema 2として読み替えない。schema 2用Readerではバージョン・枝・型を検証する必要がある。

テンプレート本体の作成・適用範囲、fit範囲と初期値、fit曲線での積分範囲・数値評価方法は、
テンプレート有効化の前に定義・検証する。旧 `FitTemplate` の性能評価用カットはそのまま抽出に持ち込まない。
テンプレートの形状固定ならCFD50のToTは同じテンプレートで一定になる点も、手法の定義として明記する。

確認用に入力の先頭Nイベントのみ抽出できる。この場合も条件と対象範囲をROOT内に記録する。

```bash
./bin/extract_features data/scan_20261021_154341.root \
    build/feature_smoke.root --max-events 100
make test-features
```

## 数値定義

以下は実装済みの `linear_cfd50_v1` の定義。既存の `ExtractWaveformFeature` を使う。
baseline区間は48–51 ns、信号区間は51.5–56.5 ns。
区間の既定値は `config/analysis_quality.json` からビルド時に取り込み、実効値を出力に保存する。
baselineは区間内の元電圧の平均、ノイズは同じ取得点の標本標準偏差（N−1）。
baseline補正後の電圧は `voltage(t) = baseline - 元波形電圧(t)` で、負極性パルスが正になる。
波高は信号区間内の元電圧の最小値をbaselineから引いた値。同値の最小値は最初の取得点を使う。
S/Nは波高／ノイズで、ノイズ0の場合はNaN。波高が負の場合も保持する。

Chargeと固定閾値ToTには8 mVを使う。設定の `charge_threshold_mv` が8以外の場合は、
8 mVという枝名と計算条件の不一致を避けるためビルド時にエラーにする。

- Charge: ピークを挟む最も近い左右の8 mV交点を線形補間する。
  探索範囲は独立照合用に保持した旧実装 `tests/support/legacy_pulse_charge.h` と同じで、
  左側の境界取得点はbaseline区間終了以降、右側の境界取得点は信号区間終了以前を要求する。
  内部の閾値超過電圧の和×dtに、両端の半取得点補正と線形補間による端の三角形面積を加える。
  さらに `8 mV × 左右交点間幅` の長方形を加え、合計をChargeとする。
  内部の再サンプリングやフィットはしない。積分区間内の時間間隔がdtと相対1e-6以内で一致することを要求する。
- 波高が8 mV以下: Charge合計・閾値超過面積・長方形面積は0、交点とToTはNaN。
  波高が8 mVを超えるが交点が見つからない場合は、ChargeをNaNとする。
- CFD50: baseline補正後の波高の50%を用い、ピーク前の最後の上昇交点を線形補間する。
  探索の左取得点はbaseline区間終了以降（既存CFDの丸め誤差許容を含む）。交点条件は `a < level <= b`。
  信号区間開始より前の交点も認める。時刻は元のトリガー基準で、chオフセット等を追加で引かない。
- ToT(8 mV): Chargeの右交点−左交点。
- ToT(CFD50): CFD50の左交点と、ピーク後の最初の下降交点の差。
  右側の境界取得点は信号区間終了以前を要求する。
  CFD50の左交点だけ得られた場合、CFD時刻は保持し、ToTをNaNとする。

積分単位はmV·nsで、回路の校正による物理的な電荷換算は行わない。
clipped・窓端ピークでも計算可能な値は保存する。交点なし等の状態は計算状態であり、物理解析への採否ではない。

## 保存形式（schema_version=2）

`features` TTreeは1エントリー＝1イベント。ch別枝はすべて固定長4要素（C1,C2,C3,C4順）。
浮動小数点値はDouble_t、状態コード・取得点数・event_idはInt_t、フラグはBool_t。
sample_idとsource_entryはLong64_t。枝ごとの型は以下の表に従う。

| 枝 | 内容 |
|---|---|
| `sample_id`, `event_id`, `source_entry` | サンプルID（Long64_t）、サンプル内イベントID、入力TTreeのエントリー番号（Long64_t） |
| `x_um`, `y_um`, `z_um` | 測定位置。イベント共通のスカラー |
| `baseline_mv[4]`, `noise_mv[4]`, `snr[4]` | baseline、ノイズ、S/N |
| `peak_height_mv[4]`, `peak_voltage_mv[4]` | baseline補正後の波高、元波形の最小電圧 |
| `peak_time_ns[4]` | ピーク時刻。すべてのconditionでDouble_tのns値 |
| `n_baseline_points[4]`, `n_signal_points[4]` | 各計算区間内の取得点数 |
| `clipped[4]`, `peak_at_window_edge[4]` | 入力clippedフラグ、信号区間端のピークという事実 |
| `cfd50_time_ns[4]`, `cfd50_voltage_mv[4]` | CFD50時刻、baseline補正後の50%電圧（波高/2） |
| `cfd50_n_crossings[4]`, `cfd50_right_ns[4]` | CFD上昇交点数、ToT用の下降交点時刻 |
| `charge_8mv_mv_ns[4]` | 8 mV交点間のCharge合計 |
| `charge_above_threshold_mv_ns[4]`, `charge_rectangle_mv_ns[4]` | 閾値超過面積、長方形面積 |
| `charge_left_ns[4]`, `charge_right_ns[4]` | Chargeの左右交点時刻 |
| `tot_8mv_ns[4]`, `tot_cfd50_ns[4]` | 8 mV、波高50%でのToT |
| `t0_ns[4]`, `dt_ns[4]`, `n_points[4]`, `trigger_elapsed_s[4]` | 元波形の時間軸・取得情報 |
| `feature_status[4]`, `cfd50_status[4]`, `charge_status[4]` | 基本特徴量、CFD50、Chargeの計算状態 |
| `tot_8mv_status[4]`, `tot_cfd50_status[4]` | 各ToTの計算状態 |
| `fit_chi2_ndf[4]`, `fit_residual_rms_mv[4]` | fitのχ²/ndfと残差RMS。線形conditionではNaN |
| `fit_n_points[4]`, `fit_ndf[4]`, `fit_status[4]` | fitの点数・自由度・計算状態。線形conditionでは0・0・適用なし |

入力の既存識別枝は変更しない。新形式のsample_idは入力 `waveforms.event_number`、
event_idは入力 `waveforms.segment_number` に対応し、元の番号を保持する。
入力順を保ち、サンプルIDが連番でない場合やイベントが交互に記録されている場合も扱える。

`samples` TTreeには全入力サンプルの `sample_id`, `x_um`, `y_um`, `z_um`,
`n_events_input`, `n_events_written` を保存する。確認用の一部抽出では、未処理サンプルの保存数は0となる。

### 計算状態

| コード | 意味 |
|---|---|
| 0 | 計算成立 |
| 1 | 波形または区間が不正で計算不能 |
| 2 | 波高が閾値以下 |
| 3 | 左交点なし |
| 4 | 右交点なし |
| 5 | Charge区間の時間間隔が不均一 |
| 6 | 正の波高がなくCFD50を定義できない |
| 7 | 計算結果が不正 |
| 8 | 適用なし。非fit手法におけるfit診断など |

計算不能な数値はNaN。基本特徴量が計算不能な場合、派生量も計算不能となる。
入力TTreeの枝欠落・型違い、識別番号の重複／欠落、座標不一致など構造上の不正はファイル全体のエラーとする。
数値不正や窓の記録範囲不足はイベントを残し計算状態を保存する。
入力に `trigger_elapsed_s` がない場合はNaNとし、その欠落をメタデータに記録する。

### ROOT内メタデータ

- `feature_condition`: TNamedのtitleにcondition名を保存する。
- `feature_schema_version`: TParameter<int>の値2。すべてのconditionで共通の形式を識別する。
- `extraction_config`: TObjString内のJSON。schema・condition名・conditionバージョン・手法、区間・閾値・単位・符号・ch順序・各計算方法・状態コード・ID対応を保存する。
- `provenance`: TObjString内のJSON。入力パス・ROOT UUID・サイズ・更新時刻、ビルド時のGitコミットと変更有無、
  実装のSHA-256、ROOTバージョン、抽出日時、入力／保存イベント数、確認用上限を保存する。
  大容量入力の全バイトチェックサムは計算せず、UUID・サイズ・更新時刻で入力を識別する。
- `complete`: TParameter<int>の値1。全入力の抽出かどうかは別途 `provenance.all_input_events` を確認する。

これは特徴量データの変換であり、図や解析結果ディレクトリは生成しない。

```python
import json
import ROOT
f = ROOT.TFile.Open("data/features/scan_20261021_154341.features.root")
conditions = json.loads(str(f.Get("extraction_config").GetString()))
f.Get("features").Print()
```
