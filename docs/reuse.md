# 構成・API案内

開発者向けの案内。計算式・母集団・図一覧は[仕様](specs/README.md)、操作は[使い方](feature_analysis.md)を参照する。

## 実装の分担

| 責務 | 主な実装 |
|---|---|
| 生波形読込み・平均 | `rootfile_reader`、`waveform_analyzer`。平均の数値処理を維持 |
| 特徴抽出 | `event_features`、`feature_conditions`、`feature_root_writer`。schema 2を維持 |
| feature読込み | `tools/feature_reader.py`。型・単位・来歴・ID検査、サンプル単位の読込み |
| 手法 | `tools/analysis_methods.py`。選別・再構成の関数レジストリ |
| 条件の組立て | `tools/feature_analysis_conditions.py`、`config/feature_analysis_conditions.json` |
| 集計 | `tools/feature_analysis.py`。平均・順位・CFD・母集団・残差統計 |
| 図 | `tools/feature_plots.py`が振分け・一時集計。`feature_voltage_plots`・`feature_timing_plots`・`feature_position_plots`・`feature_distribution_plots`へ分担 |
| 描画共通 | `tools/feature_plot_support.py`。色・軸・面表示・説明・単独図 |
| 公開入口・保存 | 7つのfeature解析app→`feature_analysis_bridge`→`tools/analyze_features.py` |
| 平均波形の入口 | `app/average_waveforms.cpp`、`tools/write_average_report.py`。元波形配列を保存しない |
| 一括実行・監視 | `tools/analyze_all_runs.py`が各binを呼ぶ。`watch_all_runs.py`は管理状態を読む |
| 独立照合 | `tests/support/legacy_pulse_charge.h`・`reference_reconstruction.py`。旧計算を本体から分離して保持 |

通常解析の旧raw／CSV経路、`xy_analysis`、重複抽出、Charge閾値比較は削除した。
一度限りの`tools/check_scan_geometry.py`は旧集計・図・CSVを維持した別の補助処理。

## conditionの追加

選別関数はイベント×4chの採否理由（`ok`が採用）を返す。
`signal=False`では再構成の弱いchに波高・S/Nの性能カットを課さず、計算状態等を確認する。
新しい関数を`analysis_methods.py`に定義し、`@register(SELECTIONS, "関数ID")`で登録する。
設定JSONの`selection`に名前・`function`・`version`・`parameters`を追加すると、`--selection 名前`で選べる。

再構成関数は`function(data, pixels, selected, **parameters)`の形で、
`reco`（イベント×2、未知軸NaN）と`reason`（イベントごと）を返す。
重みを使う手法は`positive_weights`に正の重みのch数も返す。
`selected`は波高順位の上位n chの0始まりインデックス。
`@register(RECONSTRUCTIONS, "関数ID")`とJSONの`reconstruction`に登録する。
`--reconstruction 名前 ...`で選ぶ。登録だけでは`default_reconstruction`の既定3種類を変更しない。

選別と再構成の組立て時に関数の存在・引数・値を検査し、未知の手法を他手法へ代替しない。
共通集計が2・3・4chとcondition内commonを作り、描画は同じ結果構造を使用する。
描画の軸・ビン・dpi等は通常オプションであり、conditionレジストリの手法と区別する。

## 入出力の境界

feature Readerは入力・識別情報を検査し、イベント配列はサンプル単位で読む。
一括実行の事前確認はメタデータだけを読み、各appでIDを含む全検査を行う。
計算中の座標・ヒストグラムはメモリ内だけで使い、ファイルへ保存しない。
PNG・説明・実効条件・件数・指紋を揃え、作業用ディレクトリからrenameして完了を確定する。
再開で読むのは同一tagの入力・条件・実装識別と完了記録。過去Resultから解析値を入力しない。

平均の使用数は`validation.json`の`mean_usage`にサンプル・ch・量別の件数として残す。
分布の計算不能・不採用は`distribution_usage`、領域の件数と境界は`regions`へ保存する。
人向けの集計とサンプル別件数は`CONDITIONS.md`・`PLOT.md`にも表示する。
件数のみの記録であり、イベント値や再描画配列は保存しない。

まとめ図と単独図で共有する補助表示は、`PlotWriter`の`reference_line`・`identity_line`・
`percentile_band`・`span`・`text`を使う。各メソッドは描画と再描画時の処理を共通に登録する。
系列の単独図でも補助線・帯・注記・軸の縮尺を保持し、図の説明に補助表示の種類を記録する。

## 保持した既存API

生波形は`tctscan::RootfileReader`、平均波形は`AverageWaveforms`で扱う。
`ShotData`・`ReadShot`などの内部識別子は、凍結手法や入力形式との互換性のため残っている。
`scan_analyzer`・`result_writer`・旧説明生成の一部も凍結経路の依存として保持している。
これらを通常feature解析の入口として使用しない。

`trc_to_root`と変換関連APIは変更していない。
テンプレートAPI・旧条件は[凍結資料](template_timing_frozen.md)に保持し、feature解析への移行では変更・再実行していない。
