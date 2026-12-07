**C1〜C4の平均波形をPNGへ出力する**

入力ROOTの各測定点（event_number）について、選択したショット（segment_number）の電圧を平均します。1測定点につきC1〜C4を2×2で表示したPNG、平均値CSVを出力し、実行全体の条件をsummary CSVに保存します。

プロジェクトルートからビルド・実行してください。

```bash
conda activate root_env
make -C waveform_analysis

# 測定点84の、ショット番号0〜1999を平均
./waveform_analysis/average_waveforms data/scan_20261021_154341.root \
    --events 84 --segments 0:1999

# 同じRunで測定点を複数指定
./waveform_analysis/average_waveforms data/scan_20261021_154341.root \
    --events 0,84,168 --segments 0:1999

# ショット番号0〜499の500波形を平均
./waveform_analysis/average_waveforms data/scan_20261021_164141.root \
    --events 80 --segments 0:499

# 特定のショット番号を列挙
./waveform_analysis/average_waveforms data/scan_20261021_164141.root \
    --events 80 --segments 0,10,50,100

# 先頭500ショット、という数による指定も可能
./waveform_analysis/average_waveforms data/scan_20261021_164141.root \
    --events 80 --segment-start 0 --nsegments 500
```

`--events`はCSV index／TRC末尾番号に対応する**測定点番号**、`--segments`はその点の**ショット番号**です。ショット番号は0始まりです。`0:1999`は両端を含む2000ショットです。同じ測定点・チャンネル内で平均し、異なる測定点の電圧は混ぜません。同じ選択番号群をC1〜C4に適用します。測定点は必ず`--events`で指定してください。

|引数|既定値|意味|
|---|---|---|
|入力ROOT|必須|1つのRun|
|`--events 0,84,168`|必須|測定点番号。単一番号、カンマ区切り、両端を含む範囲が使用可能|
|`--segments 0:1999`|all|ショット番号。単一番号、カンマ区切り、両端を含む範囲、allが使用可能|
|`--segment-start S`|0|数による指定の場合の開始ショット番号|
|`--nsegments N`|all|開始番号から使う連続ショット数|
|`--alignment trigger`|trigger|triggerまたはsample-index|
|`--output-dir PATH`|`results/average_waveforms/<Run名>/`|保存先|
|`--help`|―|ヘルプ|

`--segments`と`--segment-start`／`--nsegments`は同時に指定できません。番号の重複、欠損、範囲外、要求数不足はエラーです。同名のPNG・CSVがある場合は上書きせず停止します。設定を再実行する際は別の`--output-dir`を指定してください。

既定のtrigger平均は各ショットの`t0_s + i*dt_s`を使い、全使用ショットに共通する時間範囲へ線形補間して平均します。元のdtを保ち、範囲外への外挿は行いません。入力が102サンプルでも、共通範囲の平均点数は101点などになる場合があります。チャンネル間の開始時刻の違いを保ちます。

`sample-index`は同じサンプル番号の電圧を平均し、時間を`mean(t0_s)+i*dt_s`とします。振幅値はROOTのvoltage_c*を使用し、内部の補間・平均計算はdouble、加算は補償加算です。clippedのショットも平均に含め、件数を各パネルとsummaryに記載します。

出力例：

```text
results/average_waveforms/scan_20261021_154341/
    event_00084_seg0000_n2000_trigger.png
    event_00084_seg0000_n2000_trigger.csv
    summary_events_84_segments_0-1999_trigger.csv
```

PNGはROOTのTGraph・TCanvas・TPad・TLatex・TLineで描画し、1600×1200 pixels、横軸ns、縦軸mVです。白背景に、C1は青、C2は朱色、C3は緑、C4は紫の平均線を描き、上下左右の目盛とゼロ電圧の補助線を使います。軸の文字サイズ・余白と図中注記はanalysis_caenv1742のPlotSupporterと波形表示を参考にしています。キャンバス全体のタイトルは表示せず、各パッドのTLatexにチャンネル、Run、event、座標、使用ショット番号、N、Clipped shots（該当ショット数 / 使用ショット数）を記載します。平均時のalignmentは図中には表示せず、実行引数・ファイル名・summary CSVに記録します。同じPNG内ではC1〜C4の縦軸を共通にします。4ch全体の最小値・最大値と0 Vを含む範囲から、下側10%・注記用の上側60%の余裕を加えて決めます。範囲は測定点ごとに自動決定します。平均値CSVはchannel／sample_index／time_s／mean_voltage_Vなどを保存します。summaryは座標、選択番号、使用数、dt、t0の範囲、出力時間範囲、出力先を記録します。

検証：

```bash
make -C waveform_analysis test
```

定数・時間グリッドをずらした既知の線形波形、N=1と端点、sample-index平均、異常入力を確認します。実データの独立したTRC読み取りとの照合記録は`review/average_waveforms/`に保存します。

**一次元スキャンの位置と波高：scan_amplitude**

各測定点の平均波形から `Amplitude = baseline − signal minimum` を求め、位置を横軸、波高[mV]を縦軸にしてC1〜C4を重ね描きします。測定点はマーカーのみで表示し、点同士は線で結びません。凡例もマーカーのみです。負パルスが対象です。個別ショットの波高を平均する処理ではありません。

対象はROOTの`source_trace_directory`に保存されたディレクトリ名が、末尾で`_1dX`、`_1dY`、`_1dZ`と一致するRunです。ROOTファイル名を改名しても2d入力は拒否します。出所不明も拒否し、対象外の入力では出力ディレクトリを作りません。出所パスを参照して外部の元ファイルを開く処理はありません。

1dXはY固定、1dYはX固定、1dZはX/Y固定を確認します。1dX/YのZ追従は許可します。主軸の位置重複はエラーです。グラフ・CSVは位置の昇順になり、元のevent_numberとの対応も保存します。

```bash
conda activate root_env
make -C waveform_analysis

# 1dX：各測定点で全2000ショットを平均
./waveform_analysis/scan_amplitude data/scan_20261021_164141.root \
    --segments all \
    --baseline-window-ns 48:51 --signal-window-ns 51.5:56.5

# 1dY：全311測定点
./waveform_analysis/scan_amplitude data/scan_20261022_112522.root \
    --segments all \
    --baseline-window-ns 48:51 --signal-window-ns 51.5:56.5

# 500ショットで比較する場合は保存先を変更
./waveform_analysis/scan_amplitude data/scan_20261022_112522.root \
    --segment-start 500 --nsegments 500 \
    --baseline-window-ns 48:51 --signal-window-ns 51.5:56.5 \
    --output-dir results/scan_amplitude/scan_20261022_112522_n500
```

`--segments`、`--segment-start`、`--nsegments`、`--alignment`は平均波形プログラムと同じ意味です。全測定点で同じショット番号を使用します。各点のショット数が違う場合は、全点に存在する明示的な範囲を指定してください。

ベースライン・信号の時間区間は、トリガ基準のns単位で、どちらも必須です。ベースラインは信号より前の重ならない区間を指定します。指定区間が平均波形の記録範囲外なら停止します。上の48:51と51.5:56.5は今回の2Runに実際に適用した値で、別のRunの固定値ではありません。

ベースラインは指定区間内の平均波形の算術平均、ピークは信号区間内の平均波形の最小値です。ベースラインに2点以上、信号に1点以上必要です。最小値が区間端の場合や負の波高になった場合はCSVにフラグを保存し、件数を表示します。clippedも平均に含めます。波高を0へ丸めたり、フィットによって補正したりすることはありません。

出力は`results/scan_amplitude/<Run名>/`です。

- `amplitude_vs_x.png`、`amplitude_vs_y.png`または`amplitude_vs_z.png`：1200×800 pixels、ROOT TGraph/TMultiGraph/TCanvas/TLegend/TLatexによる4ch重ね描き。
- `amplitudes.csv`：座標、測定点番号、チャンネル、波高、ベースライン、ピーク電圧・時刻、使用数、clipped数、確認フラグ。
- `conditions.json`：出所、軸、平均方式、時間区間、使用ショット番号、引数と出力先。

同名の出力があれば、波形の計算前に停止します。新しい条件での比較は別の`--output-dir`へ保存してください。使い方は`scan_amplitude --help`でも表示できます。

平均計算は`average_math.h`、ROOT読取は`waveform_io.h`を両プログラムで共用し、波高の定義・一次元の判定は`scan_amplitude_math.h`に実装しています。`make -C waveform_analysis test`で数値テストを実行できます。実データ・2d拒否・独立照合の記録は`review/scan_amplitude/`に保存しています。

**各ショットの最小時刻とガウシアン中心：peak_timing**

平均せず、各event・segment・C1〜C4の元波形を個別に解析します。信号窓内の最小サンプル時刻t_minを中心に**±0.5 ns固定**で、`b - A exp(-(t-mu)^2/(2 sigma^2))`を等重み最小二乗でフィットします。差は`t_min - mu`、正は最小サンプルの方が遅いことを表します。仕様は[PEAK_TIMING_SPEC.md](PEAK_TIMING_SPEC.md)を参照してください。

プロジェクトルートから実行します。

```bash
conda activate root_env
make -C waveform_analysis peak_timing
make -C waveform_analysis test

# 全2000セグメントを数値解析、波形図は0/10/50を出力
./waveform_analysis/peak_timing data/scan_20261021_154341.root \
    --events 0,84,168 --segments 0:1999 \
    --baseline-window-ns 48:51 --signal-window-ns 51.5:56.5 \
    --plot-segments 0,10,50

# 各セグメントの波形図をすべて出力する例（100セグメント）
./waveform_analysis/peak_timing data/scan_20261021_154341.root \
    --events 0 --segments 0:99 \
    --baseline-window-ns 48:51 --signal-window-ns 51.5:56.5 \
    --output-dir results/peak_timing/scan_20261021_154341_first100
```

`--plot-segments`の既定はall、noneで波形図のみ省略できます。数値解析・分布の対象数は変わりません。時間窓はRunに応じて指定してください。元波形を補間しません。フィットに最低7点が必要で、±0.5 nsが信号窓・記録範囲内に収まらなければその波形を失敗として記録します。

波形図はaverage_waveformsと同じ1600×1200、2×2、4ch共通縦軸、チャンネル色・目盛・フォント・余白に準拠します。最小サンプル、フィット中心、使用点と範囲を表示し、全体図と拡大図を出力します。

保存先は`results/peak_timing/<Run名>/`、既存ディレクトリへの上書きは拒否します。`peak_timing.csv`は失敗も含む全選択波形、`summary.csv`はevent/chごとの件数と差の統計量、`failure_counts.csv`は失敗理由の集計、`conditions.json`は実行条件、`COMPLETE`は正常終了を表します。出力先はanalysis_tctscan内に限定しています。

主分布はフィット成功かつ飽和なし・最小値同値なし・信号窓端でない波形です。フィット成功の全波形と飽和波形も分布図へ重ねます。制約境界のフィットは主分布に入れません。μが真値とは限らず、非対称な実波形ではモデルに依存する差も含みます。初回実行の検証記録は`review/peak_timing/`に保存しています。

**XYスキャンの順位・合計波高マップ：scan_xy_maps**

出所`source_trace_directory`が`_2dXY`または`_2dYX`で終わるRunに対応します。1dやXZ/YZは拒否します。全測定点のXYが完全な直交格子を作ることを確認し、横軸X・縦軸YのTH2Dマップを作成します。Z追従は許可しますが、同じXYの重複測定や多層スキャンは拒否します。

```bash
conda activate root_env
make -C waveform_analysis scan_xy_maps
make -C waveform_analysis test

./waveform_analysis/scan_xy_maps data/scan_20261021_154341.root \
    --segments all \
    --baseline-window-ns 48:51 \
    --signal-window-ns 51.5:56.5
```

各測定点・チャンネルで先に選択ショットの平均波形を作ります。順位は平均波形の信号窓内の**最小電圧が低い順**、描画値は既存1d解析と同じ**ベースライン−最小電圧の波高[mV]**です。ベースラインが異なると波高の大きい順とは一致しないことがあります。同値ならチャンネル番号が小さい方を優先し、同値フラグを残します。

主4図はリーディング波高、サブリーディング波高、4ch合計波高、上位2ch合計波高。合計は各ch独立の波高の和です。チャンネル番号の補助2図と、主4図をまとめた`amplitude_maps_xy.png`も出力します。共通する2図ずつでカラー範囲をそろえ、位置間の補間はしません。全体で7枚のPNGです。共通条件はキャンバス上部左上にまとめ、各パッドにはグラフのタイトルだけを載せます。単独図と比較図の両方でこの形式を使います。

出力は`results/scan_xy_maps/<Run名>/`です。

- `channel_values.csv`：測定点×4chのベースライン・最小電圧・波高・順位・飽和数。
- `position_values.csv`：XY位置ごとの上位ch、主4値、補正前電圧の合計、品質フラグ。
- `maps.root`：主4個＋チャンネル番号2個＋品質フラグ5個のTH2D。
- `conditions.json`：選択ショット、時間窓、平均方式、ビン境界、カラー範囲、品質件数、ソースハッシュなど。
- `COMPLETE`：正常終了の印。

`--segments`、`--segment-start`/`--nsegments`、`--alignment`は既存解析と同じです。時間窓2つは必須、既定平均はtrigger。全点で同じショット集合を使用します。clippedは平均に含め、該当位置とch別件数を保存します。出力先が存在すれば停止し、変更した条件では別の`--output-dir`を指定してください。プロジェクトルートから実行し、出力先はanalysis_tctscan内に限定します。

仕様は[SCAN_XY_SPEC.md](SCAN_XY_SPEC.md)、実行・検証記録は`review/scan_xy_maps/report.md`を参照してください。
