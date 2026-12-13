# Rust と Python の全試験記録の照合

[集計スクリプト](suite.py)は CI の試験一覧と実行ログが揃っているかを点検する。リポジトリ直下の通常の検証環境で実行する。既存の記録は上書きしない。

```powershell
$d = 'interim/2026-12-13-regression'
python -m unittest discover -s $d
$revision = git rev-parse HEAD
$solver = 'target/release/soil-fem-3d.exe'
cargo build --locked --release --bin soil-fem-3d
if ($LASTEXITCODE) { throw 'build' }
$hash = (Get-FileHash $solver -Algorithm SHA256).Hash
foreach ($g in 'rust-core','rust-integration-0','rust-integration-1') {
  python tools/run_ci_rust_tests.py --group $g --output "runs/check/build-$g"
  if ($LASTEXITCODE) { throw $g }
}
foreach ($g in 'python-core-0','python-core-1','python-mean-evidence','python-spatial-evidence','python-c01-switch','python-c01-path','python-c01-cause') {
  python tools/run_ci_python_evidence_shards.py --group $g --output "runs/check/python/$g"
  if ($LASTEXITCODE) { throw $g }
}
python "$d/suite.py" runs/check/build- runs/check/python $revision $solver $hash runs/check/summary.json
```

- Rust は Cargo のメタデータから組み直した試験群、実行コマンド、対象ファイル名、ログ中の合格数と一覧の対応を照合する。現在の構成はライブラリ 1 本とバイナリ 1 本。無視・除外した試験や未実行の群は合格に含めない。
- Python は再検出した全 ID と各群の担当 ID・実行時間の記録を比較し、重複・欠落・スキップ・失敗がなく各ログも成功した場合に集計する。
- 指定コミットと追跡対象の Cargo 設定、src、examples、tests、tools の差を確認する。集計の前後でソルバーの SHA-256 を受け取った値と照合する。出力には各ログと試験一覧の SHA-256 を残す。この照合だけでは、実行中に使われた全ファイルや過去のログの真正性までは証明できない。
- この件数は Rust 3 群と Python 7 群に限る。実解析、個別の検証コマンド、interim 内の追加検査は別集計とする。


## 実行済みの記録

[846b73c5 の全群照合結果](tri-receipt.json) は、接触積分の指定に対応した直後の版。2026 年 12 月 13 日 03:55 JST に全群のログを再検出一覧と突き合わせた。Rust は 75 個の結合テスト対象を含む 3 群、Python は 7 群。工程終端・接触則の高速化・断面出力はこの版の後に組み込んだ。

|版|Rust コア|結合 0|結合 1|Rust 合計|Python コア 0|コア 1|平均応力|空間|切替|経路|原因|Python 合計|
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|846b73c5|97|214|245|556|565|560|4|4|4|5|8|1,150|
|5bd066b4|97|215|246|558|561|573|4|4|4|5|8|1,159|

[5bd066b4 の全群照合結果](final-receipt.json) は 12 月 13 日 05:56 JST に確認した。工程終端補正、接触則の高速化、断面表示を含む本体で Rust 558 件と Python 1,159 件の計 1,717 件が成功した。対象は上記 10 群。結合テストは 75 対象で、スキップ・失敗・重複・欠落はなかった。

このときのリリース版ソルバーは、[施工 43 件と工程終端 4 件の再実行](../2026-12-13-joint-kernel/README.ja.md#開発ブランチでの再確認)と同じ SHA-256 を持つ。各群の件数と両方の再実行記録との一致を `test_suite.py` で再検査できる。後続のスクリプトの個別試験や、片側推定を組み込んだ隔離実行ファイルの検査はこの合計に含めていない。

## ILUT と進捗表示の変更後

2026 年 12 月 13 日 10:17 JST に、[本体 89a49e89 の 10 群の結果](ilut-receipt.json)を照合した。Rust は 99 + 215 + 246 = 560 件、Python は 561 + 579 + 4 + 4 + 4 + 5 + 8 = 1,165 件で、計 1,725 件が成功した。前回より Rust の単体試験が 2 件、Python の通常試験が 6 件増えた。結合試験は 75 対象。各群の一覧とログの SHA-256 を保存した。

初回の Python 検出は SciPy がない環境で停止した。既に完了した Rust 3 群を保持し、SciPy を含む環境で Python 全 7 群を最初から実行した。最初に失敗した検出は合格数に含めていない。前回の施工 43 件・終端 4 件の再実行記録は別の実行ファイルに対応する。専用の実験や追加の可視化スクリプトの個別試験もこの合計には含めない。

## 初期釣合いの Aitken 緩和を追加した版

2026 年 12 月 13 日 12:28 JST に [0071e565 の 10 群の実行記録](aitken-receipt.json)を照合した。Rust 101 + 215 + 248 = 564 件、Python 561 + 579 + 4 + 4 + 4 + 5 + 8 = 1,165 件、計 **1,729 件** が成功した。結合試験は 75 対象。旧版に対し Rust の単体試験と結合試験がそれぞれ 2 件増えた。除外、失敗、重複、欠落はなかった。

[4,800 要素の斜面で旧停止点を通過した計算](../2026-12-13-slope-linear/PASSAGE.ja.md)に使った保存済み実行ファイルと、今回のリリース版の SHA-256 は一致した。斜面の全重力での精度や、後から追加する接触の工程別設定の判定はこの件数に含めない。

## 接触の工程別設定を追加した版

2026 年 12 月 13 日 14:23 JST に [7378b76a の全 10 群](boundary-receipt.json)が完了した。Rust 103 + 249 + 217 = 569 件、Python 561 + 583 + 4 + 4 + 4 + 5 + 8 = 1,169 件、計 **1,738 件** が成功。結合試験は 76 対象になった。前回より Rust が 5 件、Python が 4 件増えた。対象一覧と各群のログに除外、失敗、重複、欠落はなく、再集計のファイルもバイト単位で一致した。

[WetRefined](../2026-12-13-c01-substeps/production-wet.json)と[開離量 80% の本体実行](../2026-12-13-c01-substeps/MID_RECLOSURE.ja.md)で使ったリリース版と実行ファイルの SHA-256 が一致した。別途実施した開離量 90% や斜面の予測計算は、この 10 群の件数に含めていない。
