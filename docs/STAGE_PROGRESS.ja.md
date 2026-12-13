# 施工解析を止めずに進捗と自動保存位置を確認する

[4,800 要素の斜面の例を開く](stage-progress-slope.html)　[終了後の試行履歴を調べる](STAGE_DIAGNOSTICS.ja.md)

[同じ荷重までの 2 本の初期釣合いを比較する](../interim/2026-12-13-slope-linear/paths-evidence/index.html)と、棄却に使った反復数と初期残差へ戻る位置を確認できる。[設定と集計方法](../interim/2026-12-13-slope-linear/PATHS.ja.md)も参照。

[変位予測あり・なしの 80.6640625〜90.0390625% を比較する](../interim/2026-12-13-slope-linear/r180-paths/index.html#0.453125,0.46875,0.900390625,0.806640625,1,1)。両経路の共通受理点から範囲を選び、累計を CSV で保存できる。試行区間を絞り込んで Newton 上限と GMRES 上限の違いを[再確認する手順](../interim/2026-12-13-slope-linear/R180_PATHS.ja.md)もある。

計算中のソルバーが書いた記録から、最後の受理点、次に試している目標、直近の自動保存点を並べて確認できる。計算が途中で終了して結果ファイルが残らなかった場合も、ジョブの入力と公開済みのログが残っていれば、その範囲を調べられる。

Y 方向 1 層の Tet10 斜面では、初期釣合いの自動保存から[断面の変位と塑性ひずみを比較する](../interim/2026-12-13-slope-section/README.ja.md)こともできる。[第 4・5・15 世代の表示例](../interim/2026-12-13-slope-section/index.html)では、増加が大きい要素と累積値が大きい要素を切り替えられる。

## Newton 反復中の材料分割を調べる

力の残差比のグラフで、橙色の点は材料分割を増やした直後に同じ増分を再評価した箇所を示す。「反復ごとの残差・線形求解・材料分割」を開くと、分割数の列でそのときの処理を区別できる。ジョブから生成する[完了後の試行履歴](STAGE_DIAGNOSTICS.ja.md)でも確認できる。

- **初期変位に戻す**　変位法で、その増分の開始変位に拘束条件を反映した値からやり直す。変位予測から始めた場合は、反復 0 と残差比が異なることがある。
- **現在値を保持**　混合 MCC で、候補を適用する前の現在の変位・圧力などを使い、増やした分割数で再評価する。

どちらも確定済みの材料状態から評価し直す。橙色の点だけで増分の棄却や受理を意味しない。表の分割数は全点の最大値なので、他の積分点の分割数が増えてもこの値は変わらない場合がある。表示には進捗記録の `newton` イベントに含まれる `material_repartition_reset` または `material_repartition_retain` の印を使う。以前の実行ファイルの履歴に印がない場合は推定しない。

## 同じ開始点で刻みを変えたときの比較

[Newton 上限で 3 回棄却された例](../interim/2026-12-13-slope-section/aitken-72/progress.html#298)で「最後の 16 点」を選択すると、補正 20〜35 回の残差を重ねて表示できる。一覧の「Newton 上限のみ」では試行 296〜298 が残る。最小の増分でも 35 回目の残差比は許容値の 3.38 倍で、最初の幅の 1.225 倍より大きい。3 試行で線形反復は合計 58,076 回だった。

同じ工程で受理点が変わらないうちに試行を繰り返すと、「同じ開始点からの試行」が現れる。行や曲線の選択で詳細へ移る。図は選択位置の前後で最大 6 件。後半の拡大では最も長い履歴の最後の 16 点に横軸を合わせる。表示範囲外に終わった試行も表に残る。再開直後など開始点が不明のときは比較しない。

比較には試行の目標と一致する部分計算が 1 回だけの記録を使う。複数の部分計算がある場合は「反復ごとの残差・線形求解・材料分割」を開いて各目標を確認する。試行履歴の ※ 印は、判定に残差が入っていないときの最終観測値。残差が許容値以内でも、他の条件で棄却されることがある。[GMRES 上限から再試行した例](../interim/2026-12-13-slope-section/stop-66/progress.html#532)では、力の残差と線形残差を別々に確認できる。

JSON 出力の `retryGroups` は試行番号（1 始まり）の `first` から `last` までを両端込みで示し、区間ごとの線形反復数を含む。`newtonLimitCount` は Newton 上限による棄却件数。元の試行判定に数値がなければ `trials` の `force` と `iteration` は引き続き `null` で、観測値は `sweeps` から読める。

## 初期釣合いで残差がゆっくり減り続ける場合

[同じ開始点から増分を 3 通りに変えた追加診断](../interim/2026-12-13-slope-linear/AITKEN_CUTBACKS.ja.md)では、補正上限 35 回で棄却された 1/1,024 は 38 回で受理できた一方、最小増分は 60 回でも棄却された。入力の `settings.maximum_newton_iterations` は最大 60 回まで指定できる。全工程に影響するため、新しいジョブで試す場合は補正回数に加えて、残差、受理点、変位と材料履歴も確認する。

試行ごとの履歴で、補正回数の上限に達するまで力残差が減り続け、最小増分でも計算が止まる場合に、実験用の緩和係数を試せる。施工解析の入力 JSON の `settings` に `"geostatic_aitken": true` を加え、別のジョブとして最初から計算する。既定値は `false`。切り替えると入力の識別値も変わるので、設定の異なる保存データからは再開できない。

対象は `equilibrate` の初期釣合い、全材料が Mohr-Coulomb の変位法に限る。継手、アンカー、梁との併用はできない。施工段階の探索は従来どおり。ほぼ同じ方向への補正が緩やかに縮むときだけ最大 8 倍までの候補を作る。既存の材料分割に収まらない場合や力残差が十分に減らない場合は等倍に戻す。候補の残差評価を含めて直線探索は最大 16 回。許容残差と Newton 反復上限は変更しない。

[4,800 要素の斜面で止まった最小増分の比較](../interim/2026-12-13-slope-linear/AITKEN.ja.md)では、補正 22 回で受理条件を満たした。[ゼロから実行した場合](../interim/2026-12-13-slope-linear/PASSAGE.ja.md)は、旧停止点から最初の 1/1,024 の幅で補正 18 回で進んだ。斜面全体の精度は未確認。通常設定で得た解と比較する場合は、受理点の変位、応力、塑性履歴も確認する。

## 直前の変位増分から次の試行の初期値を予測する

初期釣合いで似た荷重増分が続く場合、施工解析の入力 JSON の `settings` に `"geostatic_secant": true` を追加し、別の新規ジョブで試せる。既定値は `false`。一般形状の初期釣合い `equilibrate` を使い、全材料が Mohr–Coulomb で、変位だけを未知数とする地盤が対象。JOINT、アンカー、梁を含む入力には使えない。

最初の試行は通常通り解く。次からは直近 2 点の受理変位の差を、今回の荷重増分と直前の受理増分との比で伸縮し、今回の Newton 反復の初期値に加える。最初の受理後は出発点と最初の受理点を使う。拘束変位には新しい目標を適用し、材料履歴や荷重は予測しない。棄却された変位は使わず、刻みを縮めた再試行でも同じ受理点の組から計算する。Aitken 緩和と併用できる。

予測した変位だけで残差比を満たし、補正 0 回で受理する場合もある。その場合にも、拘束を反映した予測変位から積分点ごとのひずみ増分を求め、6 成分の絶対値の和を `material_maximum_substep` で割り、切り上げた分割数を確保する。既に必要な分割数は減らさない。予測だけで 1 点でも 50,000 分割を超える場合は、その増分では予測を使わずに拘束を反映した開始変位から解く。

途中保存では、初期釣合いが未完のときに予測元の進行率と節点変位を `geostatic.secant_previous` に保持する。自動保存の直後も同じ予測元を使う。設定を変えると入力の識別値が変わるため、既存のジョブへの後付けはできない。初期釣合いが完了すると予測用の追加データは破棄し、施工工程では予測を使わない。

[4,800 要素の 2 区間の予備試験](../interim/2026-12-13-slope-linear/SECANT.ja.md)では補正が減った。反復上限、残差の許容値、刻みの縮小条件は従来通り。受理する刻みが変わると最終的な塑性ひずみにも差が出る場合がある。全重力まで解けたら反復数と併せて変位、応力、塑性履歴を比較する。

## 斜面の断面を後から見比べる

[4,800 要素で最後に受理した 95.849609375% までの 7 時点を開く](../interim/2026-12-13-slope-section/stop-66/index.html)　[1,200 要素で全重力までの 4 時点を開く](../interim/2026-12-13-slope-section/secant-final/index.html)

別のフォルダーに記録した前半と後半も、原本を残してあれば[一つの時系列にまとめられる](../interim/2026-12-13-slope-section/README.ja.md#別々に記録した断面をつなぐ)。記録中の表示には起動時のテンプレートを使う。計算完了後に [全重力の状態を追加する](../interim/2026-12-13-slope-section/README.ja.md#計算後に全重力の断面を追加する)には、記録用の出力先と元のジョブの両方を保管しておく。

初期釣合いを並行して記録するには、定期保存を有効にしたジョブと新しい出力先を指定する。次の例は 50%、60%、70% をそれぞれ越えたとき、最初に確認できた定期保存から断面図と集計表を作成する。Y 方向 1 層で辺が直線の Tet10 斜面が対象。

```powershell
$job = 'runs/my-slope-job'
& .\.venv\Scripts\python.exe scripts/slope_milestones.py $job runs/slope-history 50 60 70 --watch 60
```

初回記録後に `runs/slope-history/index.html` を開き、後続の記録を確認するときは再読み込みする。指定した割合と実際の保存位置は `snapshots.json` で確認できる。[元の保存ファイルも保管する方法と停止手順](../interim/2026-12-13-slope-section/README.ja.md)と[旧停止区間前後の断面の例](../interim/2026-12-13-slope-section/aitken/index.html)も参照。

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
- 反復ごとの表では、補正や区間分割で同じ試行内の Newton 反復がやり直された場合も分けて表示する。線形求解の秒数は完了分だけの合計。反復回数には GMRES の上限で打ち切った求解も、理由に回数が記録されたときに加算する。所要時間の推定は行わない。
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

## 停止・再開と自動保存からの復旧

最初に指定した実行ファイルと同じ SHA-256 を持つ、信頼できるソルバーを使う。停止したいときは別の端末で要求を出す。次に増分が受理されたときに保存されるため、処理中の反復が終わるまで時間がかかる。元のジョブの終了コード 2 と `checkpointed` を確認する。

```powershell
$exe = '.\target\release\soil-fem-3d.exe'
$job = 'runs/my-job'
& $exe stop-stages-job $job
& $exe stages-job-status $job
```

通常の停止後は次のように再開する。新しい作業先には、まだ存在しないフォルダーを指定する。

```powershell
$next = 'runs/my-job-next'
& $exe prepare-stages-resume $job $next
if ($LASTEXITCODE) { throw 'prepare resume' }
& $exe run-stages-job $next
```

異常終了で通常の停止記録が残らず、自動保存だけがある場合は、元の計算がすでに終了していることを確認してから上の準備コマンドを `& $exe prepare-stages-recovery $job $next` に置き換える。再計算は最後の自動保存以降に限られる。準備コマンドは元のジョブを停止しない。保存された PID や状態だけでは稼働中かどうかを判断できない。

## 完了したジョブから施工レポートを作る

長時間の計算が成功した後は、`-CompletedJob` にそのジョブのフォルダーを渡す。再開後に成功した場合は再開先を渡す。解析をやり直さず、元と別のフォルダーで結果の検証と表示用ファイルの作成を行う。

```powershell
$finished = 'runs/my-job-next'
$review = 'runs/my-job-review'
.\scripts\Invoke-Stages.ps1 -CompletedJob $finished -OutputDirectory $review -StageReport -StageStress
& .\.venv\Scripts\python.exe scripts/stage_review.py $review --check
```

- `$review/index.html` が施工一覧、`report.html` が単独で開けるレポート、`stress/index.html` が応力経路。MCC 材料には `-StageMcc` も指定できる。結果ファイル全体の読込みと独立検証には、モデルの大きさに応じた時間とメモリが必要。
- 既定の照合先は `target/release/soil-fem-3d.exe`。当時と版が異なる場合は、来歴の分かる同一バイナリを `-SolverPath` に指定する。ジョブ内の実行ファイルを自動で起動することはない。取り込み時はビルドも行わない。
- `succeeded` のジョブだけを取り込む。ジョブ ID、全入力、元ソルバー、結果、進捗と試行履歴、再開した場合は引き継いだ試行も照合する。`job-source.json` に元と親のジョブ ID、結果の SHA-256 などを残す。VTU 出力と力の釣合いは通常の施工例と同じ手順で検証する。
- 入力を新たに指定するオプションや `-PrepareOnly` とは併用できない。計算途中や失敗の場合は進捗画面か[診断ツール](STAGE_DIAGNOSTICS.ja.md)を使う。[一時停止からの実行例と試験](../interim/2026-12-13-job-import/README.ja.md)。

## 斜面の記録の読み方

[95.849609375% で止まった 4,800 要素の記録](../interim/2026-12-13-slope-section/stop-66/progress.html#536)で「GMRES 上限のみ」を選ぶと、536 試行のうち該当する 8 件を調べられる。最後の試行では第 1 回の線形求解が 539 反復で完了し、第 2 回が 3,000 反復で打ち切られた。試行履歴の反復数は 3,539 回。真の線形残差比 1.395×10⁻¹⁰ は入力の許容値 10⁻¹⁰ を上回った。力の残差比にはこの値を使わない。

記録全体では完了した求解が 3,302,059 反復、打ち切りが 24,000 反復、計 3,326,059 反復だった。JSON の `linearIterations` は従来どおり完了分。打ち切り回数は `gmresLimitIterations`、両者の合計は `reportedIterations`、打ち切った回数が不明の件数は `gmresLimitUnknown` に入る。判定前の求解には回数を加えない。

[同じ親状態で再始動までの回数を変えた試験](../interim/2026-12-13-slope-linear/RESTART.ja.md)では、120 と 180 でこの最小増分を受理できた。複数の設定で計算するときは[独立したジョブを作成する](../interim/2026-12-12-griffiths-levels/SECANT_R180.ja.md)。

[保存した画面](stage-progress-slope.html)は [前回の診断用入力](../interim/2026-12-12-griffiths-levels/xy2-h9-budget.json)を 8 増分ごとの途中保存で再試行したときの 203 イベント。初期釣合いで 14 件を受理し、43.75% に到達。46.875% を試したときに GMRES が上限 3,000 回で停止し、真の線形残差比は約 1.37×10⁻⁹ で許容値 1×10⁻¹⁰ を満たさなかった。直後の目標は 45.3125% で、自動保存は 25% まで完了した時点。これは全重力での変位の比較には使えない。
