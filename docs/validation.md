# 検証の範囲と手順

[仕様一覧](specs/README.md)を受入基準とする。説明書の整理後、feature入力への解析移行に合わせて実装・設定・検証を対応させた。
図の数値と、系列・パネル・軸・見た目は別々に確認する。

## feature解析への移行の検証（2026-12-09）

| 確認 | 内容 |
|---|---|
| C++数値テスト | 平均・Reader・XY座標・CFD・Q8 mV・feature状態など6本。凍結中の`test_timing`は対象外 |
| feature ROOT | 型・配列・単位・ID・状態・来歴、弱い／clipped／不正イベント保持、部分抽出、上書き禁止 |
| feature解析受入 | 25件。選別境界、S/Nなし、弱いch、負重み、Q=0、独立重心、condition内common、手法追加、図一覧・系列・軸・誤差、距離統計、再開と失敗継続等 |
| 射影・分布 | イベント数が異なるサンプルの等重み射影、最低有効数未満の有効率、拡大外を分母に残す密度規格化 |
| 説明出力 | 7件。既存の凍結用説明生成と、新平均波形のPNG・説明・完了記録 |
| 実Run独立比較 | `scan_20261021_164141`、161サンプル・322000イベント。8 mV・S/Nなし、A/A²/Q×2・3・4ch。採否・condition内commonが一致、座標差の最大0 µm |
| 実Runの図 | 同Runの波高・Charge、CFD、再構成3condition、分布・距離・領域別分布。平均波形はサンプル0・80・160の各2000イベント |
| XYの図 | 既知の4ch座標・非clipped信号の人工入力。再構成XYのイベント件数、面表示・欠測・各CFD図を確認 |
| 例外の座標確認 | `data/features`にある上記1 Runで実行。X=161点、Y固定、Z追従。旧集計・CSVを保持 |
| 保持対象 | `trc_to_root`・変換ソースと、テンプレート解析・初期fit診断のソース／設定が作業前と不変。feature解析への移行ではこれらの解析を再実行していない |

結果要約・入力識別・件数は[feature解析移行の内部検証記録](.internal/phase4_validation_20261209.json)。
実データの通常図は`results/scan_20261021_164141/<app>/refactor_20261209_final/`、
平均波形は`average_waveforms/refactor_20261209/`。
人工入力・ビルドログは`build/`にあり、Git追跡しない。
PNGのハッシュは改変や再開の確認用であり、物理計算・図仕様の一致を代替しない。

## 実測XYの追加実行（2026-12-09）

旧電極判定がC1〜C4すべて採用・解析検証済みだった`scan_20261023_120009`を実行した。
旧採用座標を変更せず[電極設定](../config/electrodes/scan_20261023_120009.json)へ出典付きで登録し、
新解析はこの設定とfeatureを入力に使用した。旧Resultの解析値は読んでいない。
電極位置の新しい判定・厳密な位置較正を実施したという記録ではない。

- 21×21＝441サンプル、各2000イベント、計882000イベントを`linear_cfd50_v1`で全件抽出。
- `scan_xy_maps`が3枚、`propagation_xy_maps`が6枚、`position_reconstruction`が128枚、計137枚。
- CFD・再構成の選別は`amplitude8`、S/Nなし。再構成はVoltage・Voltage²・Charge×2・3・4ch。
- 9方法の採否・condition内commonが独立計算と一致し、座標差の最大は0 µm。
- PNG一覧・ハッシュ・現在の実装識別・使用件数を検査。通常解析のイベント表・数値ROOT・再描画キャッシュなし。
- 波高・ch配置、CFDマップ、再構成XY分布、標準偏差マップ、比較射影を目視確認。

保存先は`results/scan_20261023_120009/<app>/xy_refactor_20261209/`、
管理一覧は`results/all_runs/xy_refactor_20261209/PLOT.md`。
再構成の途中終了後は完了済み2 appを保持し、再構成を再実行して正常完了した。
最小の件数・識別・照合結果は[追加検証記録](.internal/xy_run_validation_20261209.json)に保存した。

<a id="usage-and-individual-fixes"></a>

## 使用数記録と単独図の補完（2026-12-09）

[最終照合](.internal/refactor_completion_review_20261209.md)で残った使用数記録・注記と単独図の補助表示を修正した。
サンプル・ch・量ごとの使用イベント数、領域別の要求・使用・計算不能・不採用件数を内部記録と人向け表に残す。
図には対象数・イベントID範囲・抽出条件・母集団等を注記し、平均の使用数と図の点数を区別する。
単独図も基準線・座標一致線・百分位帯・電極領域・注記と軸の縮尺を保持する。

追加6件を含む受入試験31件、C++数値試験6本、feature ROOT試験、説明生成7件が通過した。
計算不能と選別での不採用を分け、要求件数との一致を確認している。
実測1Dの5 appと実測XYの3 appを再実行し、修正前後の数値指紋・再構成と時刻の採否・描画件数・既定の図一覧が一致した。
既定の図は計191枚。1Dの4サンプル・8000イベントを使う単独図の確認用に、再構成52枚と分布50枚も生成し、
補助線・百分位帯・注記を目視確認した。イベント値の表・数値ROOT・再描画用配列は生成していない。

修正版の保存先は次のとおり。以前の結果は変更していない。

- 1D：`results/scan_20261021_164141/<app>/refactor_fixes_1d_20261209/`
- XY：`results/scan_20261023_120009/<app>/refactor_fixes_xy_20261209/`
- 単独図の検証用：`build/refactor_fixes_20261209/individual_position/`と`individual_distributions/`

結果と識別情報は[補完検証記録](.internal/refactor_fixes_20261209.json)。
上記の未達2項目は解消した。全Run再解析・電極位置判定専用コード・テンプレート解析の再開は別の後続作業として残る。

## 再実行する検証

ROOT環境で次を使用する。

```bash
conda activate root_env
make -j2 test
make -j2 test-features test-feature-analysis
python tests/test_plot_descriptions.py
python tests/compare_feature_reconstruction.py FEATURE.root NEW_REPORT.json
```

独立重心照合は登録済み電極設定が必要。報告ファイルは既存ファイルを上書きしない。
`test-propagation`・`test-xy`・`test-plot-descriptions`・`regression`は通常feature受入試験への別名。
`make test-template`や`check-template-fit`、凍結診断のテストはfeature解析への移行の検証では実行しない。

## 確認の限界・後続作業

全Runのfeature生成・再解析は未実施。実測XYは上記1 Runについて旧採用座標での実行・数値照合・図の確認を行った範囲。
電極位置の新規判定や厳密な位置較正、他Runの電極対応まで検証済みとは扱わない。
未登録電極の自動判定は後続の専用実装で扱う。設定不足は省略理由として残し、評価成功と区別する。
旧平均波形のピークからイベント波高平均へ変わる量は、旧図との完全一致を要求する対象ではない。
旧15 mV・S/N条件・全9方法共通母集団を、新仕様の採否へ戻して比較しない。

## 過去の記録

feature移行試作の[当時のJSON](.internal/feature_analysis_validation_20261209.json)は保持する。
当時の8 mV・S/N≥5・全9方法共通等と、現行仕様の母集団は異なる。
当時の`complete`を新しい全図仕様・全Runの検証完了へ読み替えない。

旧15 mV・旧平均波形などの日付別記録は[旧検証履歴](.internal/validation_legacy_20261209.md)、
[旧ソース照合一覧](.internal/backup_source_sha256.json)は移設後もバイト不変で保持する。
