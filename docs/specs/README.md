# 解析の説明書・共通仕様

2026-12-09時点の解析仕様。各文書は説明書も兼ね、必須の図・母集団・計算を定義する。
feature入力への解析移行で実装した仕様。実際に確認した範囲と未実施の全Run再解析は[検証](../validation.md)に分けて記録する。
現在の挙動でこの仕様を上書きせず、[検証](../validation.md)で数値と図を別々に照合する。

## 解析別

| 説明書 | 役割 | 既定の図の構成 |
|---|---|---|
| [平均波形](average_waveforms.md) | 生波形の可視化 | 指定サンプルごとに4chの2×2 |
| [1D波高・Charge](scan_amplitude.md) | サンプル代表値対ステージ位置 | Voltage・Charge各1枚、各8系列 |
| [XY波高・Charge](scan_xy_maps.md) | サンプル代表値の面表示 | Voltage・Charge各5パネル、順位ch番号2パネルの計3枚 |
| [1D CFD](propagation_scan.md) | 平均CFD時刻と標準誤差 | ステージ／代表波高の各2パネル、計2枚 |
| [XY CFD](propagation_xy_maps.md) | 平均時刻・有効率・射影・イベント分布 | 計6枚のまとめ図 |
| [位置再構成](position_reconstruction.md) | 再構成・残差評価 | 再構成conditionごとに2・3・4chを比較 |
| [分布・距離](threshold_histograms.md) | Voltage・Chargeのイベント分布 | 基本4枚、距離図は対象chについて2枚 |
| [電極間領域別分布](electrode_voltage_overlay.md) | 領域別Voltageの比較 | 指定1chの全範囲・拡大範囲、計2枚 |
| [一括実行](batch_analysis.md) | 各appの実行管理 | 計算・図は各appと同一。管理用の図は作らない |

表の「枚数」は単独図を追加しない場合。座標・電極設定・指定範囲により生成不能な図は理由を記録する。
位置再構成の図数は既知軸・母集団・選択conditionに応じて各説明書の一覧を展開して求める。

## 共通

| 文書 | 定義する事項 |
|---|---|
| [common.md](common.md) | 用語・単位・平均・順位・統計・欠測・座標 |
| [conditions.md](conditions.md) | 特徴抽出、選別、再構成の責務と追加方法 |
| [plotting.md](plotting.md) | まとめ図、色、軸範囲、誤差、電極、面表示 |
| [output.md](output.md) | 保存先、説明・条件・内部記録、完了・再開の境界 |

## 別扱い

- `extract_features`は[feature ROOT説明書](../feature_root.md)に集約し、重複するspecsを作らない。
- `trc_to_root`は変更対象外。既存の使い方を[README](../../README.md#trc)に残す。
- [測定座標確認](../run_geometry_check.md)はfeature対応だけ。旧図・CSV等を維持し、新Result作成後に一度実行する。
- [テンプレート時刻解析](../template_timing_frozen.md)と[初期fit診断](../../checks/template_fit/README.md)は凍結。feature解析への移行ではコードを変更・再実行しない。
- 統合解析`xy_analysis`、Charge積分閾値比較は廃止し、旧入口・実装を削除した。

## 仕様の維持

各説明書の図一覧が標準出力の定義元。単独実行と一括実行で図・母集団を変えない。
図の欠落、無断の系列・パネル変更、説明のない新規図を正常完了として扱わない。
図の変更を依頼された場合は、仕様・実装・PLOT出力・検証を同時に揃える。
