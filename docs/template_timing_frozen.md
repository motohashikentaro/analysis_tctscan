# 凍結中のテンプレート時刻解析

2026-12-09：feature入力への解析移行では変更・再実行しない。以下は旧文書から保持した手法・API・実行記録であり、新しいfeature解析の仕様ではない。15 mV・S/Nなどの値も当時の定義を保持する。

初期fit専用の診断は [既存README](../checks/template_fit/README.md) を参照する。現在の状態と再開時の課題は [問題・今後の展望](issues_and_outlook.md#template) を参照する。

## 旧手法の定義


旧ガウシアン解析を削除し、元の負極性波形に `b-A*T(t-tau)` をフィットします。
テンプレートTはピーク1・立ち上がり50%交点0。ToA=`tau`、ピーク時刻=`tau+Tのピーク位置`。
最小サンプル時刻も独立に保存し、その最小値が同値の場合はフィット比較から除きます。
線形CFD50は既存の `AnalyzeCfd` を再利用し、サンプル波高の50%・ピーク前の最後の交点を隣接2点で線形補間します。
時間軸はショットごとのTRIGTIME由来の元の時間軸です。位置の到達遅延を引きません。

作成対象はラン全体の偶数segment、評価は指定した測定点・segment範囲の奇数segmentです。
作成候補は非飽和、信号窓端でないピーク、S/N≥20、pol2波高200–350 mV、CFD交点・必要記録範囲がある波形。
pol2は最小サンプルと前後1点の3点で、正曲率・唯一の最小サンプル・頂点が中心の±0.5サンプル以内を要求します。
S/Nはサンプル波高／ベースライン標本標準偏差（N−1）。最低100本、各位置最大100本、全体最大2000本/ch。
位置別一様reservoir抽出とシャッフルラウンドロビン（固定seed、既定1729）で位置偏りを抑えます。
leadingかどうかを要求せず、強い信号と品質で選びます。端ストリップ用のビーム条件は適用しません。

線形CFD50で初期整列、pol2波高で規格化。整列時刻に±50 ps一様ディザを加え、A²重みで1 psビンに積みます。
ビンの重み付き電圧和と重み和に、それぞれsigma=20 ps・±4sigmaのガウスカーネルを掛け、比を取って5 ps格子へ出力します。
空ビンを0の波形として補いません。支持範囲は初期座標で−2.5〜+3.0 ns。
候補はディザと平滑化の余裕も含む記録範囲を要求します。完成ごとにピークを1、線形補間のCFD50を0へ再規格化します。
ピークはこの区分線形テンプレートの最大格子点です。5 ps格子に伴うピーク位置の離散性は残ります。

初期作成後、テンプレートフィットで得たtau・A・bで整列・規格化し直す更新を2回行います。
各回chi2/ndf>3・フィット不正の候補を除外し、一度除いた候補は復帰させません。
最後に完成テンプレートで検査し、最低件数を確認します（この最終検査では再構築しません）。
`template_uses.csv` のstage=0は初期、1/2は更新に用いる選別、3は最終検査です。
完成形状に寄与したショットの集合はstage=2のacceptedです。独立評価に使えるのは未使用の奇数ショットです。

フィット窓は初期線形CFD50の−1.5〜+2.0 ns。実サンプルのうち窓に入るものを使うため、
10 GS/sでも交点とサンプルの位相により点数は35または36です。記録外に出る場合はフィットしません。
初期時刻の±300 psを5 ps刻みで走査し、各時刻でA,bの等重み最小二乗解を閉形式で計算します。
A>0を要求、時刻探索端は失敗。最小SSE近傍3点の放物線補間後、A,bを再計算しSSEが改善した場合に採用します。
テンプレート格子間は線形補間し外挿しません。ndf=Nfit−3、chi2/ndf=SSE/(noise_V²*ndf)。
評価既定条件は波高≥15 mV・S/N≥5・非飽和等に加えchi2/ndf≤3、ノイズゼロは未定義として除外します。
相関ノイズ・テンプレート推定誤差はchi2へ含めていません。無信号chの時刻固定振幅推定は、このCFD50比較APIには含めません。

統計は両方成功した同一ショットの平均・標本標準偏差。位置×chごとに集計し、位置間の遅延差を分布幅へ混ぜません。
分布図の時間原点は線形法の平均を両手法共通で引きます。CSVはトリガー基準nsのままです。
ヒストグラムの範囲外件数を表示し、統計量は範囲外を含む全共通ショットで計算します。
テンプレートの5 ps格子や人工波形での精度を、実データの分解能改善と解釈しないでください。

参照元は `external/Hiroshima-TCT-wiki`（取得コミット9d5f009）の波形解析・解析READMEと提供メールです。
Wikiのテンプレート計算本体 `macro/template_timing` はこのクローンにはないため、ビン処理・pol2点数・
平滑化幅のsigma解釈・候補最低件数・上限はこの実装の明示仕様です。メールと完全な数値互換を保証するものではありません。


## 旧APIの利用方法


`template_timing.h` はROOTの読込・描画に依存しないAPIです。負極性の元サンプル波形を入力し、
`V(t)=b-A*T(t-tau)`、`T` のピーク=1、立ち上がりCFD50=0として扱います。

```cpp
#include "template_timing.h"

// 既存テンプレートの再利用。元の時間軸を渡し、位置ごとの遅延を引かない。
auto pulse_template = tctscan::LoadPulseTemplate("templates/C2.template");
tctscan::PropagationCondition quality; // amplitude >=15 mV, S/N >=5, fraction=0.5
const auto result = tctscan::FitTemplate(shot.waveforms[1], pulse_template, quality);
if (result.fit_ok) {
    double toa_ns = result.toa_ns;             // フィット関数のCFD50
    double peak_ns = result.peak_time_ns;       // toa + template.peak_time_ns
    double amplitude_v = result.amplitude_v;
    (void)toa_ns; (void)peak_ns; (void)amplitude_v;
}
```

`FitTemplate` はチャンネルのパルスが同じ形状を持つという仮定でのみ有効です。
`fit_ok=false` の場合も、最小サンプル、線形CFD、探索できたフィット、残差があれば保持します。
`high_chi2` の数値を成功値として集計しないでください。`linear.valid` は線形CFDの品質判定です。
ノイズがゼロの場合はchi2を定義できないため `undefined_noise` として失敗します。
誤差共分散や時刻の推定誤差は現時点で返しません。サンプル間のノイズ相関を補正していないchi2です。

新規作成は `MakeTemplateCandidate` → `SelectTemplateCandidates` → `BuildPulseTemplate` →
`SavePulseTemplate` です。`MakeTemplateCandidate` は偶数segmentか、振幅・S/N・飽和・窓・pol2を検査します。
`SelectTemplateCandidates` は測定点別の候補群をシャッフルし、ラウンドロビンで上限まで採用します。
メモリを抑えるため、呼出側は各位置の全候補を一様なreservoir samplingで最大100本に絞って渡します。
`peak_timing` がこのROOT入力からの一連の処理の実行例です。選択をラン全体で確定してから、フィット対象点を絞ります。

`PulseTemplate` は作成条件、入力識別子、チャンネル、各候補のショットID・更新段階・採否を保持します。
保存形式は `TCTSCAN_TEMPLATE_V1` のテキストです。読込は規格化・格子・ピーク・偶数ショット履歴を検査し、
外挿は許しません。アプリではさらにROOT内容のMD5・ch・特徴量窓の一致を検査します。
独自の呼出側でも入力識別子とchの照合は呼出側の責任です。

独立した分解能評価は作成に使わない奇数ショットで行います。API自体は任意のショットをフィットできるため、
作成ショットを評価へ混ぜない責任は呼出側にあります。偶数ショットに後からフィットした結果を独立評価とは扱いません。
ラン共通形状が有効かは位置・振幅別の残差・chi2・有効率で確認してください。

初回の残差を調べる場合は `BuildInitialPulseTemplate` を使えます。同じ候補・条件で通常ビルダーのstage=0だけを
実行し、更新前に返します。通常の `FitTemplate` はhigh_chi2でも求まった数値を保持するため、
初回分布は `fit_ok` で絞らず `std::isfinite(result.chi2_ndf)` で集め、数値なしの失敗を別集計してください。
診断用プログラム・出力・検証は `checks/template_fit/README.md` を参照してください。

## 旧実行方法（通常の一括解析には含めない）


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
初期条件で全chが作成成功するとは限りません。`scan_20261021_164141`のC1は残差選別後の候補不足で停止することを確認しています。
旧手法の数値定義とAPIの使い方は、この資料の上段に保持しています。

