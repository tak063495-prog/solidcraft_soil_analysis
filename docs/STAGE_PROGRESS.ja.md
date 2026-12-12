# 施工解析を止めずに進捗と自動保存位置を確認する

[4,800 要素の斜面の例を開く](stage-progress-slope.html)　[終了後の試行履歴を調べる](STAGE_DIAGNOSTICS.ja.md)

計算中のソルバーが書いた記録から、最後の受理点、次に試している目標、直近の自動保存点を並べて確認できる。計算が途中で終了して結果ファイルが残らなかった場合も、ジョブの入力と公開済みのログが残っていれば、その範囲を調べられる。

## 動いているジョブを確認する

[環境を用意](STAGE_EXAMPLES.ja.md)し、PowerShell 7 でリポジトリ直下から実行する。`$job` は `job.json` と `status.json` があるフォルダーに置き換える。既存の計算を再起動する必要はない。

```powershell
$py = '.\.venv\Scripts\python.exe'
$job = 'runs/my-job'
& $py tools/inspect_stage_progress.py $job
& $py tools/inspect_stage_progress.py $job runs/monitor.html --watch 30
```

`runs/monitor.html` をブラウザーで開く。30 秒ごとに新しい状態を確認し、終了・失敗・協調停止の記録が出たら更新を止める。このコマンドを実行した端末で Ctrl+C を押すと、表示の更新だけを終了できる。新しいファイルをジョブの外に指定する。過去の出力は上書きしない。

- グラフか表の行を選ぶと、その試行の残差が見られる。「最新を表示」で直近の試行に戻る。表では棄却だけを抽出できる。
- 反復ごとの表では、補正や区間分割で同じ試行内の Newton 反復がやり直された場合も分けて表示する。求解が途中で失敗すると、線形求解の記録が出ず、理由だけが残ることがある。合計秒数と反復回数は記録された線形求解だけを含む。
- 進捗は工程ごとの荷重などの増分パラメーター。工程が変わると起点が変わり、棄却した試行の後は目標が小さくなる。再開前の実績は再開元のジョブで確認する。
- 出力は確認日時点の記録。プロセス終了時に「計算中の記録」が残ることもある。記録だけで元ジョブの停止を判断して、別の計算を重ねて起動しない。

## 自動保存と静的な記録

```powershell
& $py tools/inspect_stage_progress.py $job runs/at-check.html --verify-recovery
& $py tools/inspect_stage_progress.py $job runs/at-check.json
```

`--watch` を付けなければ 1 回だけ記録する。自動保存を有効にするには、新しいジョブを用意するときに [ソルバー](../src/stage_job.rs) の `prepare-durable-stages-job` に受理間隔を指定する。次は同梱の柱を 2 回受理するたびに保存する例。

```powershell
$exe = '.\target\release\soil-fem-3d.exe'
$job = 'runs/column-with-recovery'
& $exe prepare-durable-stages-job examples/mc-column-mesh.json examples/ground-mc-column.json examples/stages-mc-column.json 2 $job
if ($LASTEXITCODE) { throw 'prepare' }
& "$job/solver/soil-fem-3d.exe" run-stages-job $job
& $py tools/inspect_stage_progress.py $job runs/column-progress.html --verify-recovery
```

表示時にジョブ ID、地盤と工程の入力ハッシュ、イベントの順序・工程・反復番号・最終記録、自動保存世代と交互スロットを照合する。計算中は `status.json` が示す行数まで読み、書き込み中の末尾は次回まで保留する。終了後は余分な行もエラーにする。自動保存点は世代と受理間隔から求める。通常の停止要求で作られた `checkpoint.json` は別に扱う。

`--verify-recovery` は最新の自動保存があればファイル全体の SHA-256 を照合する。大きなモデルでは読み出しに時間がかかる。復旧時のソルバーによる入力・状態検査、力の釣合いの独立検査や精度試験は別途必要。HTML には工程名と数値を含むため元のモデルと同様に管理する。

## 斜面の記録の読み方

[保存した画面](stage-progress-slope.html)は [前回の診断用入力](../interim/2026-12-12-griffiths-levels/xy2-h9-budget.json)を 8 増分ごとの途中保存で再試行したときの 203 イベント。初期釣合いで 14 件を受理し、43.75% に到達。46.875% を試したときに GMRES が上限 3,000 回で停止し、真の線形残差比は約 1.37×10⁻⁹ で許容値 1×10⁻¹⁰ を満たさなかった。直後の目標は 45.3125% で、自動保存は 25% まで完了した時点。これは全重力での変位の比較には使えない。
