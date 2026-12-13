# Griffiths 斜面 1,200 要素　終盤を同じ自重係数で比較する

[既定計算と変位予測を使った計算](secant-full.json)で、最終変位の差には予測の有無と刻みの違いの両方が含まれている。影響を分けるために追加の経路を調べる。

- A は既定計算。終盤で 1/512 と 1/1,024 を受理した。
- B は変位予測を有効にした本体実行。終盤で 1/128、1/256、1/512 を受理した。
- C は B の第 4 世代（自重係数 121/128）を起点に、同じ予測を使い、125/128 から刻みの上限だけを変える。126/128 までは 1/512、以後は 1/1,024 とする。元の許容値と棄却・再試行の条件を保ち、さらに小さな刻みが必要なら元通り縮小する。A と同じ 56 点を通るか事後に検査する。

[専用コード](matched.py)は 4c2e6cb6 のコピーで自重係数の次の目標を決める 1 行にだけ上限を加え、[記録用の入口](matched.rs)を別に組み込む。本体の実行ファイルと再開検査には変更を加えない。最初の 4 増分は、線形計算の経過秒を除き [B の 138 件の記録](matched-evidence/prefix.jsonl)と照合する。C は再開用の保存ファイルを出力しない。実行中に作業先に `stop` を置くと、次の受理で停止する。

## 再現方法

`$a` は A の result.json、`$b` は B の完了ジョブのフォルダー、`$parent` は B の第 4 世代の保存フォルダー。監査用に B の job.json、recovery.json と保存本体を同じ世代で揃える。計測先はリポジトリの runs 以下の新規フォルダーにする。

```powershell
$g = 'interim/2026-12-12-griffiths-levels'
$work = 'runs/new-xy1-matched'
python "$g/matched.py" $work --prepare
if ($LASTEXITCODE) { throw 'build' }
python "$g/matched.py" $work --run $b $parent
if ($LASTEXITCODE) { throw 'run' }
python "$g/matched_audit.py" $work $a "$b/result.json" "$work/summary"
if ($LASTEXITCODE) { throw 'audit' }
python "$g/matched_audit.py" $work $a "$b/result.json" "$work/summary" --check
```

終点では 2,583 節点の変位、32,400 積分点の応力・塑性ひずみ・塑性仕事・間隙比と材料の戻り先を比較する。A・B の元の判定はそのまま残す。C では独立した全体精度検査を行わないため、5% 基準の判定は保留する。
