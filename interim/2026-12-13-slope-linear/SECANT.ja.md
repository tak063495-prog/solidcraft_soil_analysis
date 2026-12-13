# Griffiths 斜面　直前の変位増分で次の初期値を予測する

2026 年 12 月 13 日 14:10 JST に比較条件を設定した。4,800 要素の初期釣合いでは刻みを大きくすると[積分点の戻り先に差が出る](GROWTH.ja.md)。今回は荷重の増分幅と従来の前処理を保ち、非線形反復の開始変位だけを変える。

- 差分幅 10⁻⁹ の診断計算で保存した第 4 → 5 世代（47.55859375% → 48.33984375%）と第 45 → 46 世代（79.58984375% → 80.37109375%）を使う。元の各 8 増分は保存した進捗を参照する。計算中のジョブには書き込まない。
- 専用ビルドで各区間の最初の 1 増分は従来通り解く。直前に受理した変位と一つ前の受理変位との差を、今回と直前の荷重増分の比で伸縮し、現在の受理変位に加える。自由度だけに反映する。棄却した状態は予測に使わない。初回の全履歴が時間以外で一致することを確認する。
- 元の刻み 1/1,024、最小刻み 1/4,096、中央差分幅、ILU(0)、Newton 上限 35、GMRES 上限 3,000、相対力残差 10⁻⁸、真の線形残差比 10⁻¹⁰ を保つ。棄却が起きれば通常の縮小を許す。各 8 回の受理または従来の停止条件までにとどめる。
- 両端が同じ荷重に達した区間だけで、9,963 節点、129,600 積分点の全場を比較する。受理・棄却、Newton 補正、GMRES 反復数、材料点の戻り先の違いも記録する。出力は比較専用で、再開には使えない。全重力の 5% 判定に途中の値は使わない。

## 元の区間

| 区間 | Newton 補正 | GMRES 反復 | 開始と終点を含む進捗行数 |
|---|---:|---:|---:|
| [第 4 → 5 世代](span-evidence/live.jsonl) | 71 | 36,756 | 167 |
| [第 45 → 46 世代](secant-evidence/live.jsonl) | 83 | 55,316 | 191 |

後者は [80% の保存世代](../2026-12-13-slope-section/through-80/index.html)を終点にする。両区間の最初の行は開始時点を受理した記録なので反復の合計には含めない。

## 再検査

第 4、5、45、46 世代を別々に保管したフォルダーと、元ジョブのメッシュを指定する。各フォルダー内に `recovery.json` とその指す保存ファイルを用意する。作業先はリポジトリ内の `runs` 直下の新しい名前にする。`$w/stop` があれば次の区間の開始前、または増分を受理した時点で停止する。

```powershell
$d = 'interim/2026-12-13-slope-linear'
$w = 'runs/new-secants'
python "$d/secant.py" $w --prepare
if ($LASTEXITCODE) { throw 'build' }
python "$d/secant.py" $w --run early $mesh $generation4 $generation5
if ($LASTEXITCODE) { throw 'early' }
python "$d/secant_audit.py" $w early "$w/audit-early"
if ($LASTEXITCODE) { throw 'audit' }
python "$d/secant.py" $w --run late $mesh $generation45 $generation46
if ($LASTEXITCODE) { throw 'late' }
python "$d/secant_audit.py" $w late "$w/audit-late"
python -m unittest discover -s $d
```

最後の単体試験は大きな保存データがなくても実行できる。監査では実行ファイル、ソース、両世代、進捗、終点の全成分を検査する。既存の監査結果を読み直す場合は同じ出力先に `--check` を付ける。
