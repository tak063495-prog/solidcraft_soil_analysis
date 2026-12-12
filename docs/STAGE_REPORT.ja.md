# 施工結果を 1 ファイルで確認する

[掘削の施工レポートを開く](stage-report-excavation.html)　[実解析での検査](../interim/2026-12-13-stage-report/README.ja.md)

HTML を保存してブラウザーで開く。施工の工程表、断面、接触面、地盤の応力、測線、試行の履歴を 1 ファイルにまとめられる。表示する項目は解析と出力の指定に応じて変わる。閲覧には CAD、Python、Web サーバーは不要。

## 最短の操作

[環境を用意](STAGE_EXAMPLES.ja.md)し、リポジトリ直下の PowerShell 7 で実行する。以下の 2 例は同梱メッシュを使う。

```powershell
.\scripts\Invoke-Stages.ps1 -Example SeepageReset -StageReport -StageStress
.\scripts\Invoke-Stages.ps1 -Example MccColumn -StageReport -StageMcc
```

表示された `report.html` を開く。工程表では全変位量が最大の工程を最初に選択する。グラフの丸印、工程番号、表の行で工程を切り替える。項目を変えると、鉛直変位、独立に検算した力の残差比、有効要素数、接触面の開離率や滑り率も比較できる。

- 工程表で選択した工程は、次に開く断面図、接触面、応力経路、修正 Cam Clay の図、測線の図にも反映する。各図での操作はその図の中に保ち、工程表で別の工程を選ぶと再び揃う。試行履歴は工程末より細かい履歴があるため個別に選択する。
- 工程表で保存する CSV は全工程が対象。CAD ボディがある場合はボディ別 CSV も保存できる。各図にもそれぞれの表示・保存機能がある。
- 工程別のグラフは工程末の記録を結ぶ。横軸は工程番号で、各工程の長さや時間は表さない。計算の途中の残差や棄却は「試行履歴」を使う。工程末のグラフから工程内の最大荷重や連続解への誤差は分からない。
- 画面の狭い端末では、上部のタブや表を左右にスクロールできる。ブラウザーの戻る・進む操作にも対応する。

## CAD から作る

```powershell
.\scripts\Invoke-Joints.ps1 -ElementOrder 1 -StageReport -StageStress -OutputDirectory 'runs/report-joint'
```

出力先は `runs/report-joint/analysis/report.html`。修正 Cam Clay の地盤で降伏面も表示する場合は [MCC の指定](STAGE_MCC.ja.md)に従い、`-Mcc -StageMcc` を追加する。通常の地盤と接触面のスクリプトで `-StageReport` を使うと `-StageReview` も有効になる。準備専用の `-PrepareOnly` と明示的な `-StageReview:$false` は併用できない。

## 計算済みのジョブを再利用する

`-StageReview` で検査したジョブを指定する。ここでは [測線](STAGE_PROFILE.ja.md)を 1 本追加する例を示す。出力には未使用のパスを選ぶ。

```powershell
$py = '.\.venv\Scripts\python.exe'
.\scripts\Invoke-Stages.ps1 -Example MccColumn -StageMcc -OutputDirectory 'runs/report-column'
$job = 'runs/report-column'
& $py scripts/stage_profile.py $job 'runs/line-centre' --start 0.5 0.5 0 --end 0.5 0.5 1 --segments 40
if ($LASTEXITCODE) { throw 'line' }
& $py scripts/stage_report.py $job 'runs/column.html' --profile 'runs/line-centre'
if ($LASTEXITCODE) { throw 'report' }
& $py scripts/stage_report.py $job 'runs/column.html' --profile 'runs/line-centre' --check
```

`--profile` を繰り返すと指定した順に測線を収録する。ジョブ直下の `stress/` と `mcc/` は存在すれば自動で取り込む。領域を絞った別の [応力経路](STAGE_STRESS.ja.md)や [MCC](STAGE_MCC.ja.md) を使うときは `--stress-dir` または `--mcc-dir` で各フォルダーを指定する。既存の解析や原図に変更は加えない。

## 検査と取り扱い

- 作成時に施工レビューの記録とファイルを照合し、測線・応力経路・MCC の図はそれぞれの保存条件で再生成して一致を調べる。別の計算の図を混ぜたり、図や CSV の片方だけを変更した場合は作成を中止する。
- `--check` は作成時と同じジョブ、スクリプト版、オプションを指定し、HTML を再現して全バイトを照合する。検査用に元ジョブを残しておく。HTML 単体には再求解に必要な入力一式、全 VTU、ソルバーは含めない。
- 閲覧用ファイルには地盤の形状、座標、工程名、結果値が含まれる。取り扱いは元の解析に準じる。外部への送信や公開は行わない。複数の図を内蔵するので、大規模な解析では必要な領域と測線に絞る。
