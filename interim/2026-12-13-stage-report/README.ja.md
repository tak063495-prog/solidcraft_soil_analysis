# 施工レポートの照合

[使い方](../../docs/STAGE_REPORT.ja.md)　[掘削の実例](../../docs/stage-report-excavation.html)　[7 件の検査記録](audit.json)

2026 年 12 月 13 日の Windows で、既存の 5 ジョブからレポートを作成し、さらに PowerShell の直接指定で 2 件を計算した。施工は 40 工程分、表示は計 39 画面分。MCC の柱は既存ジョブからの出力と、通常の応力経路も含めるコマンドからの出力を個別に検査した。件数は異なる地盤の数を示すものではない。

|例|工程|画面|追加内容|
|---|---:|---:|---|
|MCC 柱|3|4|降伏面|
|CAD 掘削|4|6|ボディ、応力、測線 2 本|
|浸透流|9|6|接触、応力、測線 1 本|
|湿潤柱|7|7|ボディ、接触、応力、測線 2 本|
|CAD 接触面 MCC|7|6|ボディ、接触、応力、降伏面|
|MCC 柱 CLI|3|5|応力、降伏面|
|CAD 接触面 CLI|7|5|Tet4 のボディ、接触、応力|

[数値照合](verify.py)で結果 JSON とメッシュの有効要素から節点集合を作り直し、全工程の全変位量の最大値と Z 成分の最小値、および該当節点の値を再計算した。元の CSV、ボディ表の CSV、図の HTML、力の独立検査記録と対応を照合した。変位の最大絶対差は 3.553×10⁻¹⁵ mm 未満だった。付属図のうち初期の試作版だった測線は保存したハッシュの検査で拒否された。対応する最新版の確認済み測線を使って再検査した。

[ブラウザー検査](browser_check.py)は上段 5 件をオフラインの Edge で開き、幅 1,280 px と 375 px で工程の選択と表示、グラフ切替、タブと各画面の工程の連動、画面ごとの選択状態の保持を確認した。表から保存した CSV は元の内容とバイト単位で一致した。内蔵した測線、応力、MCC の画面からの CSV 保存と、外部へのネットワーク要求がないことも検査した。

[不一致試験](mismatch.py)は別ジョブの応力図、MCC 用に指定した通常の応力図、重複した測線、改変した HTML と CSV、壊れた目録の 6 条件でレポート出力を拒否した。同じ入力で再検査できることも確認した。

## 再現

リポジトリ直下で、既定の Python 環境、本体の release ビルド、SolidCraft と Gmsh を準備する。ブラウザー試験には別途 Playwright が必要。

```powershell
$d = 'interim/2026-12-13-stage-report'
$py = '.\.venv\Scripts\python.exe'
& $py -m unittest discover -s $d
& "$d/verify_cli.ps1" -OutputDirectory 'runs/report-cli'
$column = 'runs/report-cli/柱'
$joint = 'runs/report-cli/接触/analysis'
& $py "$d/verify.py" $column "$column/report.html"
& $py "$d/verify.py" $joint "$joint/report.html"
& $py "$d/mismatch.py" $column $joint 'runs/report-mismatch'
New-Item -ItemType Directory -Path 'runs/report-samples'
Copy-Item "$column/report.html" 'runs/report-samples/column.html'
Copy-Item "$joint/report.html" 'runs/report-samples/joint.html'
python "$d/browser_check.py" 'runs/report-samples' --browser 'C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe' --screens 'runs/report-images'
```

`browser_check.py` にはレポートだけが入ったフォルダーを指定する。ジョブ直下は個別の図もあるので、レポート 1 件を検査する場合は専用フォルダーへコピーする。数値照合では作成時に使用した `--profile`、`--stress-dir`、`--mcc-dir` を同じ順番で指定する。

## 追加確認

上表の集計とは別に、CLI 2 件と測線を含む柱の計 3 ファイルでも同じブラウザー検査を実行した。また、[手順書](../../docs/STAGE_REPORT.ja.md)にある `-Example SeepageReset -StageReport -StageStress` をビルド済み release 版で実行し、9 工程、5 画面の単独ファイルを確認した。9 工程の節点変位の最大絶対差は 2.23×10⁻¹⁶ mm 未満だった。

## 5 件をまとめたオフライン閲覧用 ZIP

[梱包スクリプト](examples_zip.py)は冒頭 5 件に限り、保存した SHA-256 が一致する単独ファイルから目次を作る。目次の図と数値は各工程末の全変位量の最大値に対応する。元ジョブのフォルダーや実行ファイルを含めない。

```powershell
python "$d/examples_zip.py" 'runs/verified-examples' 'runs/SolidCraft-施工例.zip'
```

入力フォルダーには `柱.html`、`掘削.html`、`浸透流.html`、`湿潤柱.html`、`接触面.html` を置く。今回作った ZIP は 3,968,146 バイト、SHA-256 は `7fc37ff16f8f9938904e189ef3a92b4201e7e9e139e3f62113790b72764872cc`。展開後の `index.html` から全 5 件をオフラインの Edge で幅 1,280 px と 375 px で開き、工程数と目次への復帰を確認した。

[改行の設定](../../docs/.gitattributes)は確認用の HTML に限り、Windows でも LF を維持する。Git の出力フィルターを `core.autocrlf=true` で試すと、設定前は `docs` の 12 件すべてで改行が変わり、設定後は 12 件すべてが元データとバイト単位で一致した。[回帰試験](test_report.py)でも改行だけが変わったときの梱包拒否、指定外のファイルの除外、目次の数値と工程数、既存 ZIP の保護を確認する。
