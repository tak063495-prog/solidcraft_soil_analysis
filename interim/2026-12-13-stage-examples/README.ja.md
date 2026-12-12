# CAD を使わない施工解析とオフラインの工程表

2026 年 12 月 13 日、Windows x64、PowerShell 7、Python 3.13 と Rust 1.99.1 の release 版で実行した。[操作手順](../../docs/STAGE_EXAMPLES.ja.md)

## 数値の照合

実行ファイルの SHA-256 は `927e5f9dc7fcf210730d0615dbdbad5c6921b7a4cf0b3d3bf565ac3f1be3c9f7`。各ケースで力を独立に組み立て、VTU を読み戻した。[工程表の照合](verify_examples.py)は中間の HTML を経由せず、元のメッシュと結果 JSON、検査記録から CSV の全列を別計算した。3 方向の変位から極値を求め、その節点番号が極値をとる有効節点かを調べた。有効圧は点ごとにトラクションと法線の内積の符号を反転して面積加重した。全 26 工程、300 値が一致した。

| 入力 | 工程 | 接触積分点 | 照合した値 | 最大独立力残差比 | 保管対象ファイル |
|---|---:|---:|---:|---:|---:|
| Column | 3 | 0 | 24 | 8.47×10⁻⁹ | 24 |
| WetCycle | 7 | 32 | 84 | 9.78×10⁻¹⁰ 未満 | 43 |
| SeepageReset | 9 | 864 | 108 | 4.62×10⁻⁹ 未満 | 50 |
| 乾燥接触面を 3 ファイルから入力 | 7 | 6 | 84 | 2.38×10⁻¹⁰ 未満 | 42 |

保管対象には実行ファイル、入力、検査記録、求解結果、工程表、図、CSV、PVD と VTU を含む。ハッシュ一覧自身と実行ログは除外した。4 例をそれぞれ日本語と空白を含む別フォルダーにコピーして `--check` を実行し、すべて照合できた。過去の絶対パスはファイル参照に用いない。

## 再実行

リポジトリ直下で実行する。各出力先は空いている名前にする。例の計算に続いて 3 入力の指定、既存出力の拒否、準備のみ、レビュー無効、CAD オプションの衝突、アサーション無効時の停止を検査する。作成済みの 3 例を再利用する場合は `-ExamplesDirectory` に 3 フォルダーの親を指定する。

```powershell
$d = 'interim/2026-12-13-stage-examples'
& "$d/verify_cli.ps1" -OutputDirectory 'runs/verify examples'
& "$d/verify_japanese.ps1" -OutputDirectory 'runs/verify japanese'
.\.venv\Scripts\python.exe -m unittest discover -s $d
& 'interim/2026-12-13-stage-sections/verify_cli.ps1' -OutputDirectory 'runs/verify existing'
```

日本語入力の検査では Python の環境変数による UTF-8 モードを無効にした上で、スクリプト側で明示的に UTF-8 を指定した。日本語の入力ファイル名、工程名、空白、`&` の HTML 表示を確認した。最小刻みを 1 にすると、初期釣合いの検証用棄却から回復できず停止する。このとき試行履歴だけを表示でき、完了ページや合格記録を作らないことを確認した。

追加の単体試験 10 件は、工程名のエスケープ、数値だけの CSV、無効点と結合拘束の除外、面積ゼロ、非有限値、点数の不整合、結果の取り違え、VTU 欠損、PVD 順序、出力後の変更を含む。

## ブラウザー

任意のテスト用環境に Playwright を用意し、Edge のオフラインモードで確認する。本番の実行と閲覧には Playwright は不要。

```powershell
$edge = 'C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe'
python "$d/browser_check.py" 'runs/verify examples/demo examples' $edge
```

3 例について幅 375 px と 1,280 px で行数、ページ外へのはみ出し、全リンクの参照先を検査した。詳細画面に計 8 回移動し、戻る操作と未処理の JavaScript エラーがないことを確認した。表は小さな画面で横にスクロールできる。

この検査は同梱の小規模な施工例に限る。SolidCraft の実行環境からの形状取得、全スキーマへの対応、大規模ケースのメモリ使用量や連続解の精度は対象外。
