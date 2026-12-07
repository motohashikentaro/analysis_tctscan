# WavePro AC-LGAD スキャン → ROOT（C++17）

## ビルド

ROOT 6（C++17対応）、C++コンパイラ、makeが必要です。ROOTを使える環境で実行してください。

```bash
root-config --version
make
```

makeを使わない場合：

```bash
g++ -O2 $(root-config --cflags) -std=c++17 trc_to_root.cpp \
    -o trc_to_root $(root-config --libs)
```

## 入力と実行

ZIPは先に展開します。CSVとトレースディレクトリは同じ親ディレクトリに置いてください。

```text
data/
    scan_20261021_154341.csv
    scan_20261021_154341_2dYX/
        C1--scan--00000.trc
        C2--scan--00000.trc
        C3--scan--00000.trc
        C4--scan--00000.trc
        ...
```

共通名まで指定すれば、`.csv`とトレースディレクトリを自動探索します。

```bash
./trc_to_root data/scan_20261021_154341
```

出力は `data/scan_20261021_154341.root` です。出力先を指定する場合：

```bash
./trc_to_root data/scan_20261021_154341 result/scan.root
```

出力先の親ディレクトリはあらかじめ作成してください。既存のROOTファイルは上書きしません。
引数には`.csv`や`_2dYX`を付けません。絶対パスでも相対パスでも使用できます。

探索条件：指定した共通名に`_`が続く同階層のディレクトリから、`C1--任意の名前--番号.trc`等のC1～C4ファイルを含むものを探します。`_2dYX`に固定していません。候補が複数ある場合は勝手に選ばず停止します。トレースはディレクトリ直下を読みます（再帰探索なし）。

## event_numberとsegment_number

**event_number = CSVのindex = トレースファイル名末尾の番号**です。

同じ番号のファイルには複数回のレーザーショットがあるため、別の枝`segment_number`（0始まり）で区別します。
1 entryは「1測定位置の1ショットの4チャンネル」です。ROOTのentry番号とは区別してください。

|ROOT entry（今回）|event_number|segment_number|内容|
|---:|---:|---:|---|
|0|0|0|index 0の最初のショット、C1～C4|
|1|0|1|index 0の2番目のショット、C1～C4|
|1999|0|1999|index 0の2000番目のショット、C1～C4|
|2000|1|0|index 1の最初のショット、C1～C4|

実装は2000回や102サンプルを固定していません。各ファイルのヘッダーから読み取ります。
入力CSVの行順に位置を処理し、各位置ではsegment_number順に書き込みます。

## TTree `waveforms`

|ブランチ|型|意味・単位|
|---|---|---|
|event_number|Long64_t|CSV index、ファイル名の番号|
|segment_number|Int_t|各位置内のショット番号（0始まり）|
|x_um, y_um, z_um|Double_t|CSVのステージ座標 [µm]|
|nsamples|Int_t[4]|C1～C4の各波形のサンプル数|
|raw_c1 ～ raw_c4|vector&lt;short&gt;|符号付きの保存整数値（変換前）|
|voltage_c1 ～ voltage_c4|vector&lt;float&gt;|電圧 [V]|
|dt_s|Double_t[4]|各chのサンプル間隔 [s]|
|t0_s|Double_t[4]|各ch・各ショットの先頭サンプル時刻、トリガ基準 [s]|
|trigger_elapsed_s|Double_t[4]|各位置の最初のトリガからの経過時間 [s]|
|clipped|Bool_t[4]|保存整数の下限または上限に達したサンプルがあるか|

配列の添字`0,1,2,3`はそれぞれC1,C2,C3,C4です。
サンプル番号`i`の時間は次の式で計算します。

```cpp
double time_s = t0_s[ch] + i * dt_s[ch];
```

時間軸はこの2つの値で再現できるため、同じ情報を持つ時間ベクトルは保存していません。
`voltage_c*`はfloatですが、`raw_c*`と`scan_info`の係数を使えばdouble精度で再計算できます。
補間、平均化、ベースライン差し引き、平滑化は行いません。

## TTree `scan_info`

1 entryがCSVの1行（1位置）です。

- `event_number`, `x_um`, `y_um`, `z_um`, `nsegments`, `nsamples[4]`
- `gain_V_per_count[4]`, `vertical_offset_V[4]`, `dt_s[4]`
- `comm_type[4]`（0: byte, 1: word）、`nominal_bits[4]`
- `file_c1`～`file_c4`、`instrument_c1`～`instrument_c4`：ファイル名、機器名
- `stage_timestamp`, `status`, `tune_pct`：CSVから保存。空欄のtune_pctはNaN。
- `scope_timestamp_bytes[16]`：WAVEDESC内の捕捉日時16 bytesをそのまま保存。実ファイルのバイト順に従う。今回の入力はlittle-endian。

電圧への変換は次の式です。

```cpp
double voltage_V = double(raw) * gain_V_per_count[ch]
                   - vertical_offset_V[ch];
```

CSVとオシロスコープの時計は一致する必要はありません。位置の対応はindex/ファイル番号で行います。
同じindexの4chでは捕捉日時が一致することと、全セグメントの相対トリガ時刻が1 ps以内で一致することを検査します。チャンネルごとの波形開始時刻（t0_s）の違いは維持します。

## ROOTで確認する

```bash
root -l data/scan_20261021_154341.root
```

ROOTのプロンプトで：

```cpp
auto tree = _file0->Get<TTree>("waveforms");
tree->Print();
tree->GetEntries();
tree->Scan("event_number:segment_number:x_um:y_um", "", "", 5);
```

波形表示用マクロも同梱しています。引数はROOTファイル、event_number、segment_number、チャンネル番号（1～4）です。

```bash
root -l 'draw_waveform.C("data/scan_20261021_154341.root",0,0,1)'
```

表示単位は横軸ns・縦軸mVです。任意の例：

```bash
root -l 'draw_waveform.C("data/scan_20261021_154341.root",25,100,3)'
```

## 検査と対応範囲

今回確認した`LECROY_2_3`の、非間引き・非処理のシーケンス波形が対象です。符号付きBYTE/WORD、little/big-endianを読めますが、実データでの検証は今回のlittle-endian WORDです。別テンプレート、2 GiB以上の拡張形式、RIS、平均化・処理済み波形、部分読み出し、2つ目のデータ配列は対応範囲外として停止します。

CSVの必要列は`index,x_um,y_um,z_um`。コメント行（`#...`や`"#..."`）は無視し、列の順番はヘッダーで判断します。statusがあれば空欄またはokであることを要求します。改行を含むCSVセルは非対応です。

欠損チャンネル、重複index/ファイル、CSVとトレースのindex不一致、ブロック長不一致、有効点範囲異常、4ch同期不一致等ではエラー終了します。途中結果は`.partial`へ書き込み、再読み込み検査後に`.root`へ変更します。通常のエラーでは途中結果を削除します。強制終了時に残った`.partial`がある場合は、内容を確認して移動または削除してから再実行してください。

clippedは整数値の端への到達を検出するフラグであり、アナログ系のあらゆる飽和を検出するものではありません。波形はフラグを付けたうえで保存し、除外しません。

## 仕様の参照

Teledyne LeCroy, MAUI Oscilloscopes Remote Control and Automation Manual, February 2026:
印刷ページ6-20、6-22～24、6-28～29。マニュアルの「344 bytes」「200 segments」という固定値を採用せず、実ファイルの宣言長とセグメント数を使います。

https://cdn.teledynelecroy.com/files/manuals/maui-remote-control-and-automation-manual.pdf

ROOT TTree API（vector branches）:
https://root.cern.ch/doc/v638/classTTree.html

## このコードの実行検証

2026-10-28、g++とROOT 6.40.00でコンパイル・実行しました（検証環境ではPyPI配布のROOTを使用）。ユーザー環境では通常のROOT 6を利用してください。

- 添付の676トレースを変換し、waveforms 338000 entries / scan_info 169 entriesを確認。
- 全169位置・4chについて各5セグメント（0,1,999,1000,1999）の全102サンプル、合計344760サンプルをPythonの独立した読み込み結果と照合。
- 生整数値は完全一致。保存電圧は元のdouble計算をfloatへ丸めた値と完全一致。時間オフセット、サンプル間隔、座標、クリッピングフラグも一致。
- クリッピングしたチャンネル波形の総数は21109で、元データの検査結果と一致。
- 表示マクロを実際のROOT出力で実行して描画を確認。
- `_2dYX`以外の接尾辞の探索、index 25の維持を確認。
- 上書き、欠損ch、切れたファイル、重複CSV index、複数候補ディレクトリ、ch間トリガ時刻不一致をエラーとして検出。

検証用ROOTファイルは約567 MiBでした。今回の配布ZIPはソースコード・Makefile・表示マクロ・説明書のみを含みます。
