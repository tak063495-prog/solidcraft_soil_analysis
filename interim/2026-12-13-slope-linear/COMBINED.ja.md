# 4,800 要素の自重解析で Aitken 緩和と変位予測を併用する

[Aitken 緩和](AITKEN.ja.md)で既に受理できた 2 区間を選び、[変位予測](SECANT.ja.md)による反復数と終点の違いを測る。接線の差分幅 10⁻⁷、力の相対許容値 10⁻⁸、線形解の相対許容値 10⁻¹⁰、Newton 上限 35 回、最小刻み 1/4,096 を維持する。採否には元の計算の条件を使う。

| 区間 | 保存世代 | 自重係数の範囲 | Aitken 単独の Newton 回数 | GMRES 反復数 |
|:--|:--|--:|--:|--:|
| [旧停止位置を含む区間](combined-evidence/passage/live.jsonl) | 3 → 4 | 0.4687500 → 0.4765625 | 121 | 60,009 |
| [60% 付近](combined-evidence/middle/live.jsonl) | 19 → 20 | 0.5937500 → 0.6015625 | 97 | 56,467 |

[計測コード](combined.rs)は 4c2e6cb6 の解析器を隔離して使う。保存済みの状態に変位予測の履歴はないため、最初の増分は元の設定で解き直す。経過秒以外の最初の増分の記録を全件照合する。次の 7 増分はこの受理点と開始点から予測を始める。過去の記録に予測点を挿入しない。比較したい 8 増分を受理する途中で刻みが変われば終点の一致を検査し、異なる自重係数で状態を比べない。通常の再開コマンドに設定変更を許可する機能は加えていない。

## 再検査

次は PowerShell の例。対象ジョブのメッシュと、表の 4 世代分について `recovery.json` と対応するチェックポイントを保存したフォルダーを指定する。ソース、実行ファイル、メッシュ、両端のチェックポイントを SHA-256 で照合する。作業先は新規に作り、`stop` ファイルで次の受理時に中止できる。

```powershell
$d = 'interim/2026-12-13-slope-linear'
$w = 'runs/new-combined'
python "$d/combined.py" $w --prepare
if ($LASTEXITCODE) { throw 'build' }
python "$d/combined.py" $w --run passage $mesh $generation3 $generation4
if ($LASTEXITCODE) { throw 'passage' }
python "$d/combined_audit.py" $w passage "$w/audit-passage"
if ($LASTEXITCODE) { throw 'audit' }
python "$d/combined.py" $w --run middle $mesh $generation19 $generation20
if ($LASTEXITCODE) { throw 'middle' }
python "$d/combined_audit.py" $w middle "$w/audit-middle"
python -m unittest discover -s $d
```

監査を繰り返すときは同じ出力先に `--check` を付ける。全自重時の精度・斜面全体の収束を判定する試験は別途必要。
