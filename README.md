# analysis_tctscan

TCTの生波形ROOTからイベントごとのfeature ROOTを作り、波高・Charge・CFD時刻・位置再構成を解析します。
測定点を**サンプル**、1回の取得を**イベント**と呼びます。

## 現在の状態

2026-12-09：説明書の整理に続き、feature入力への解析コードの移行を行いました。
feature入力、選別・再構成condition、各appの必須図と保存方式を[仕様](docs/specs/README.md)に揃えています。
検証範囲と全Run再解析などの後続作業は[検証](docs/validation.md)と[問題・今後の展望](docs/issues_and_outlook.md)を参照してください。

| 処理 | 状態 |
|---|---|
| 生波形ROOT→feature ROOT | schema 2・`linear_cfd50_v1`。抽出処理は維持 |
| feature入力の解析 | 正式appで波高・Charge・CFD・位置再構成・分布を実行 |
| 位置再構成などの旧checks | 正式appへ昇格。独立照合を`tests/support/`へ保持 |
| 統合解析`xy_analysis`、Charge閾値比較 | 廃止し、旧入口・実装を削除 |
| テンプレート時刻解析・初期fit診断 | 凍結。feature解析への移行ではコード変更・再実行をしていない |
| 測定座標確認 | feature入力に対応。旧集計・図・CSVを維持 |
| `trc_to_root` | 変更対象外 |

## 文書の入口

- [文書一覧と役割](docs/README.md)：使い方・仕様・記録の参照先。
- [feature ROOTの抽出・保存形式](docs/feature_root.md)：実装済みの抽出方法と枝一覧。
- [解析の使い方](docs/feature_analysis.md)：公開入口・実行例・一括実行・再開方法。
- [解析別・共通仕様](docs/specs/README.md)：必須の出力図、計算、母集団、condition。
- [Run台帳](docs/run_catalog.md)：測定目的・センサー・座標原点などの測定情報。
- [問題・今後の展望](docs/issues_and_outlook.md)：未解決問題、仮説、後続作業。
- [検証](docs/validation.md)、[構成・API案内](docs/reuse.md)：開発時の確認方法。
- [AGENTS.md](AGENTS.md)：AIの作業規則。

## feature抽出

```bash
conda activate root_env
make -j2 bin/extract_features
bin/extract_features data/scan_20261021_164141.root \
  data/features/scan_20261021_164141.linear_cfd50_v1.root \
  --condition linear_cfd50_v1
make test-features
```

1エントリー＝1イベント、ch別特徴量はC1〜C4の4要素配列です。
抽出時には解析への採用判定を掛けず、条件と来歴をROOT内に保存します。
既存ファイルは上書きしません。`template_fit_v1`は予約のみです。

## 解析と保存の方針

通常解析はfeatureを入力とし、各app単独で必要な図を生成します。
一括実行はそれらを呼ぶだけとし、統合専用の計算・図は設けません。
図としての平均波形は、独立して生波形ROOTから生成します。

```text
results/<Run>/<解析単位>/<tag>/
  *.png
  PLOT.md
  CONDITIONS.md
  .internal/     # 条件・来歴・最小検証・完了記録
```

既定は系列・手法をまとめた図です。単独図、軸範囲などは描画オプションで指定します。
イベントCSV・再構成座標・解析ROOT・再描画用データは保存しません。
測定座標確認と凍結中の旧処理の例外は[出力仕様](docs/specs/output.md)を参照してください。

<a id="trc"></a>

## TRC変換（既存機能・変更対象外）

TRC変換の書式は `./bin/trc_to_root INPUT_BASE [OUTPUT.root]` です。
`INPUT_BASE`にはCSVの`.csv`とトレースディレクトリの`_1dX` / `_2dYX`などを除いた共通名を指定します。
既存のROOTファイルは上書きしません。

## データ・参考資料

生波形・CSV・トレースと旧Resultの保管先は[問題・今後の展望](docs/issues_and_outlook.md#storage)を参照してください。
サーバーへの操作はユーザーが行います。`data/`・`results/`・`build/`・`bin/`はGit管理対象外です。
外部資料は`external/`に置き、Git追跡しません。xstream説明書もここにあります。
Gitでは自作コード・設定・文書・必要な自作のテスト資料を管理します。
