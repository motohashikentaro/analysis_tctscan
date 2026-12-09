# XY波高・Charge — scan_xy_maps

XY波高・Chargeの説明・仕様。[1D波高](scan_amplitude.md)と同じ代表値・順位・欠測規則を使う。

## 入力と表示

featureを入力とし、サンプルごとの平均波高・平均ChargeをステージX/Yへ配置する。
色は代表値であり、イベント数ではない。波高・S/N等で平均を選別しない。
順位は平均波高順で、Chargeにも同じchを使用する。

隣接測定座標の中点を区画境界とする面表示。X/Yの縮尺を揃える。
未測定・計算不能は灰色等で表示し、0埋め・補間をしない。固定サイズの点表示にしない。
Z追従や非矩形配置を理由に、保存サンプルを削除しない。

## 必須図（既定3枚）

| ファイル | パネル | 色の量 |
|---|---|---|
| `amplitude_maps_xy.png` | 2×3：Leading、Subleading、上位2ch合計、Top3合計、Total、凡例・注記 | mV |
| `charge_maps_xy.png` | 同じ配置・同じ波高順位 | mV·ns |
| `channel_maps_xy.png` | 1×2：Leading ch、Subleading ch | C1〜C4の離散色 |

全パネルの横軸はステージX µm、縦軸はステージY µm。
Leading/Subleadingはch単独の値として色範囲を共有する。
上位2ch・Top3・Totalは合計値として色範囲を共有する。VoltageとChargeの単位は混ぜない。
既定は0を含む自動範囲。軸・カラースケールは通常の描画オプションで変更可能。
Run・対象数・使用イベント・抽出条件・Z範囲を表示する。

## 単独図

指定時だけ、まとめ図の各マップを個別PNGにも出す。
既存の`leading_amplitude_xy.png`、`subleading_amplitude_xy.png`、
`leading_subleading_amplitude_xy.png`、`total_amplitude_xy.png`等の意味を維持し、Top3・Charge側も対応する。
C1〜C4それぞれの独立XYマップは出力対象外のため、単独図オプションでも新設しない。
ch番号図をCharge側へ重複出力しない。

## 旧仕様との差・検証

旧標準は波高4種類＋ch番号2種類の個別6枚と、最初の4種類の2×2一覧1枚。
同値・clipped・窓端等はROOT内の診断マップであり、元々全てが標準PNGだったわけではない。
新仕様はTop3とChargeを追加し、まとめ図だけを既定とする。
旧CSV・ROOTは出さず、数値とマスクは処理中のみ使う。

非正方格子、未測定区画、負のステージ座標、同値順位、欠測ch、色範囲共有、
3枚の一覧と単独図指定、C1〜C4独立図が増えないことを確認する。
