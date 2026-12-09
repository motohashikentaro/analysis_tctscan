# 文書の案内

2026-12-09に役割と参照先を整理した。`specs/`は合意した解析仕様。feature解析への移行でコード・設定・検証を対応させた。
現在の実装状況は[問題・今後の展望](issues_and_outlook.md#implementation)を参照する。

| 文書 | 役割 |
|---|---|
| [プロジェクトREADME](../README.md) | 概要、状態、最小限の実行例、文書への入口 |
| [AGENTS](../AGENTS.md) | AIの作業・変更・検証規則 |
| [feature ROOT](feature_root.md) | 実装済みの特徴抽出の使い方、計算・枝・メタデータの定義 |
| [解析の使い方](feature_analysis.md) | 公開入口・実行方法 |
| [仕様一覧](specs/README.md) | 各解析の計算・母集団・出力図と共通規則 |
| [構成・API案内](reuse.md) | 開発者向けの現行モジュールと移行方針 |
| [Run台帳](run_catalog.md) | 測定目的、センサー、走査形状、明示された原点共有 |
| [問題・今後の展望](issues_and_outlook.md) | 未解決問題・仮説・実装待ち・後続作業 |
| [検証](validation.md) | 実施した照合・未実施範囲・過去記録への案内 |
| [測定座標確認](run_geometry_check.md) | 一度だけ行うRun確認。feature対応以外は旧仕様維持 |
| [凍結テンプレート資料](template_timing_frozen.md) | 旧手法・API・実行方法の保持資料。feature解析への移行では実行しない |
| [初期fit診断README](../checks/template_fit/README.md) | 凍結中の診断専用資料。feature解析への移行では変更しない |
| [.internal](.internal/README.md) | 数値検証・棚卸し・照合などの機械用／過去記録 |

解析仕様と同じ内容を複数の文書で定義しない。操作手順は仕様へリンクする。
Resultの`PLOT.md`と`CONDITIONS.md`は、その実行の図・条件の記録であり、一般仕様の定義元にはしない。

旧`numerical_definitions.md`の共通定義は[common.md](specs/common.md)へ、固有の定義は各解析へ集約した。
テンプレート固有部分は凍結資料へ保持した。旧再開メモの復旧方針は終了しており、現在の状態は問題・今後の展望に記録する。
外部のxstream説明書は`external/j_manu_xstream_remote_manu.pdf`に配置し、Git追跡しない。
