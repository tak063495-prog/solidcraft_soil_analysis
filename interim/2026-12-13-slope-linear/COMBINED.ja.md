# 4,800 要素の自重解析で Aitken 緩和と変位予測を併用する

[Aitken 緩和](AITKEN.ja.md)で既に受理できた 2 区間を選び、[変位予測](SECANT.ja.md)による反復数と終点の違いを測る。接線の差分幅 10⁻⁷、力の相対許容値 10⁻⁸、線形解の相対許容値 10⁻¹⁰、Newton 上限 35 回、最小刻み 1/4,096 を維持する。採否には元の計算の条件を使う。

| 区間 | 保存世代 | 自重係数の範囲 | Aitken 単独の Newton 回数 | GMRES 反復数 |
|:--|:--|--:|--:|--:|
| [旧停止位置を含む区間](combined-evidence/passage/live.jsonl) | 3 → 4 | 0.4687500 → 0.4765625 | 121 | 60,009 |
| [60% 付近](combined-evidence/middle/live.jsonl) | 19 → 20 | 0.5937500 → 0.6015625 | 97 | 56,467 |

[計測コード](combined.rs)は 4c2e6cb6 の解析器を隔離して使う。保存済みの状態に変位予測の履歴はないため、最初の増分は元の設定で解き直す。経過秒以外の最初の増分の記録を全件照合する。次の 7 増分はこの受理点と開始点から予測を始める。過去の記録に予測点を挿入しない。比較したい 8 増分を受理する途中で刻みが変われば終点の一致を検査し、異なる自重係数で状態を比べない。通常の再開コマンドに設定変更を許可する機能は加えていない。

## 実測結果

**2 区間で Newton 補正が合計 218 → 157 回（28.0% 減）、GMRES が 116,476 → 82,023 回（29.6% 減）になった。** どちらの区間でも同じ 8 増分を棄却なしで受理した。比較には予測しない最初の増分を含めた。

| 併用時 | Newton 補正 | GMRES | 終点の変位相対差 | 有効応力相対差 | 相当塑性ひずみ相対差 |
|:--|--:|--:|--:|--:|--:|
| [旧停止位置を含む区間](combined-evidence/passage/summary.json) | 83 | 39,925 | 9.29×10⁻¹⁰ | 4.68×10⁻⁹ | 4.40×10⁻⁷ |
| [60% 付近](combined-evidence/middle/summary.json) | 74 | 42,098 | 9.02×10⁻¹⁰ | 4.91×10⁻⁹ | 1.63×10⁻⁷ |

予測した 14 増分では最初の相対力残差がすべて Aitken 単独の 1 割未満で、Newton 補正も個別に減った。終点の変位は 9,963 節点、材料の戻り先は 129,600 積分点をそれぞれ検査した。材料の戻り先は両区間とも全件が一致した。相対差は全成分の差のノルムを Aitken 単独のノルムで割った値。変位の最大成分差は 3.49×10⁻¹¹ m 未満だった。

これらは Aitken 単独で進めた履歴の途中からの局所比較で、最初から併用したときの刻みや全自重の変位誤差は未確認。短縮率は反復回数に対するもので、所要時間には適用できない。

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
