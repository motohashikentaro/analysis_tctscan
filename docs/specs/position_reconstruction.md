# 位置再構成

正式app `bin/position_reconstruction`の説明・仕様。旧checksから昇格し、選別・再構成conditionと母集団を分離した。

## 入力・condition・計算

featureと登録済み電極設定を使う。過去Resultの座標、旧自動推定、座標0による補完は使用しない。
既知のX/Y軸だけを計算し、未知軸の図は理由付きで省略する。
電極設定自体がなければ再構成を省略し、評価できた結果と混同しない。

「選別condition×再構成condition」を独立に選ぶ。入力featureの抽出conditionも記録する。
既定の選別は`amplitude8`、最低有効数はサンプル・方法・母集団ごと20件。

| 再構成condition | 重みw | 比較するch数 |
|---|---|---|
| `voltage` | イベント波高A | 2・3・4 |
| `voltage_squared` | イベント波高A² | 2・3・4 |
| `charge` | イベントCharge Q | 2・3・4 |

既定で上記3つを実行する。conditionは計算処理の差替え口とし、新手法追加で既定対象を増やさない。
各イベントで波高の大きい順に上位n chを選ぶ。Qでも波高順位を使用し、同値は小さいch番号。
座標は`sum(w_i * electrode_coordinate_i) / sum(w_i)`。座標オフセットの調整・非線形補正を追加しない。

## 採否

- 波高≥8 mVはイベントLeadingに要求する。S/N条件なし。弱い選択chに同じ波高閾値を追加しない。
- 選択ch全てについて計算成立、非clipped、窓端でないことを確認する。
- 順位を決める対象chの波高が非有限なら順位不成立。必要なch数が設定になければ、その方法は不成立。
- 選択chの負の波高は除外。A²で二乗して採用しない。
- Qでは選択chのCharge計算成立を要求する。閾値以下Q=0は重み0として保持する。
- 重みが非有限・負、または重み和が0以下なら不成立。未知座標は欠測。
- nは選択ch数。Q=0等により正の重みを持つch数がn未満になる場合は件数として区別する。

## 母集団

| ID | 定義 |
|---|---|
| `method_valid` | その再構成condition・ch数で再構成できたイベント |
| `common` | **そのcondition内**の2・3・4ch全てで再構成できたイベント |

両方を評価する。voltage・voltage²・chargeは各々独立したcommonを持つ。
9通り全体の共通イベントではない。condition間比較の系列も各condition自身の母集団であり、
母集団名・件数を図とPLOTに明記する。手法追加だけで既存conditionのcommonを変えない。

## 評価量

残差＝再構成−ステージ。biasは平均、stddevはN−1、RMSは二乗平均平方根。
stddevを√Nで割らず、異なるサンプルをプールしない。
有効率は指定イベント数を分母とし、最低件数未満でも表示する。
有効数は判定・注記・内部検証に残すが、専用図は出さない。

## 必須図の展開規則

`<c>`は選択した再構成condition、`<p>`は上記2母集団、`<a>`は評価可能なx/y軸、
`<m>`は指標。各conditionの標準パネルは2・3・4chの1×3とする。
全conditionを9パネルへ混在させる旧配置から整理する。単独方法PNGは指定時だけ追加する。

| ファイルパターン | 内容 |
|---|---|
| `<c>_<p>_<a>_<m>.png` | m＝bias・stddev・rms。1Dは走査位置に対する統計、XYは位置別統計マップ。各3パネル |
| `<c>_<p>_valid_fraction.png` | 有効率。1D曲線／XYマップ、各3パネル |
| `<c>_<p>_<a>_reconstruction.png` | **1Dのみ、走査軸のみ**。横Stage、縦イベント再構成座標、各3パネル |
| `<c>_<p>_reconstruction_xy.png` | **XYのみ**。横再構成X、縦再構成Y、色はイベント件数、各3パネル |

1D散布図は1点＝1イベント、座標一致の破線、間引き・ジッターなし。
XY分布は1イベントの再構成XYに重み1で集計する。Stage対再構成の旧2図をこのXY図へ変更する。
各比較図で座標・色範囲を共有し、既知軸や対象がなく省略した場合は理由を記録する。
同じ図の3方法は同じ表示範囲。1Dのstddevは0〜100 µm、RMS下限0、率0〜1、biasは符号と0線。
登録された電極帯／領域を描き、描画オプションで範囲を変更できる。

## 比較図・XY射影

旧比較の2方向を保持する。ch数固定のcondition比較と、condition固定のch数比較を区別する。

| 対象・ファイルパターン | 構成・対象量 |
|---|---|
| 1D `<c>_common_<a>_<m>_overlay.png` | 2・3・4chを同じ軸へ重ねる。m＝stddev・bias・reconstruction。走査軸に対して表示 |
| 1D `compare_conditions_<a>_<m>.png` | 2・3・4chの3パネル。各パネルで選択conditionを重ねる。mは同上、commonを使用 |
| XY `<c>_<p>_<a>_<m>_projection.png` | 固定X／Yのサンプル統計を等重み平均し、2・3・4chを重ねる |
| XY `compare_conditions_<p>_<a>_<m>_projection.png` | ch数ごと3パネル、選択conditionを重ねる |

XY射影mはstddev・bias・rms・valid_fraction・reconstructed。
軸aについて、その軸の位置別統計を射影する。reconstructedはstage座標＋bias。
寄与サンプルがない点は欠測。全イベントをプールした分解能ではない。
condition間比較は2種類以上を選んだ場合に生成し、1種類だけなら重複図を作らない。
実効condition、母集団、件数、寄与サンプル数、軸範囲を記録する。

## 旧仕様との差・検証

旧方式は9通り一括と全9方法共通母集団、波高15 mV・S/N≥5等、CSV・ROOT保存だった。
新方式は独立condition・condition内common、8 mV・S/Nなし、PNG中心へ変更する。
旧geometry診断の波高等は他appや後日の電極判定へ分担し、このappで重複出力しない。

kernelの独立数値照合に加え、n別採否・負重み・Q=0・選択ch品質・condition追加時のcommon独立性を検証する。
両母集団、上記図一覧の展開、比較方向、XYへの変更、座標出力が残らないことを照合する。
