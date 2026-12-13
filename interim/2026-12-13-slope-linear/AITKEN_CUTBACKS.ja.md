# 同じ開始点で増分幅を変えて Newton 補正を続ける

[元ジョブの 3 試行](../2026-12-13-slope-section/aitken-72/progress.html#298)　[最小増分での追加診断](AITKEN_STOP.ja.md)

初期釣合い 72.8515625% から 3 回続けて棄却された。同じ開始点から元の刻みで補正を 3 回追加すると、最小増分の 4 倍に当たる 1/1,024 を受理できた。半分の刻みでは 8 回の追加が必要だった。最小増分では 25 回追加しても許容値に届かなかった。

![同じ親から 3 種類の増分で 60 回まで補正したときの残差履歴](aitken-cutback-evidence/force.svg)

| 増分 | 補正回数 | 相対力残差 | GMRES 反復数 | うち追加分 | 判定 |
|---:|---:|---:|---:|---:|---|
| [1/1,024](aitken-cutback-evidence/d1024.jsonl) | 38 | 9.35607×10⁻⁹ | 20,811 | 1,575 | 受理 |
| [1/2,048](aitken-cutback-evidence/d2048.jsonl) | 43 | 9.67282×10⁻⁹ | 24,173 | 4,296 | 受理 |
| [1/4,096](aitken-stop-evidence/n60.jsonl) | 60 | 1.20825×10⁻⁸ | 31,551 | 12,588 | 棄却 |

各試行で 35 回補正後までの 72 イベントが元の計算と一致した。真の線形相対残差は最大 9.99797×10⁻¹¹ 未満。受理した 2 件は別々の診断で、連続して進めた結果ではない。元の計算は 72.8515625% で未完了のまま。

[結果を照合する](aitken-cutback-evidence/summary.json)には下記を使う。保存した小さな記録だけで試験できる。

```powershell
$l = 'interim/2026-12-13-slope-linear'
python "$l/aitken_cutback_audit.py" "$l/aitken-cutback-evidence"
python -m unittest discover -s $l -p 'test_aitken*.py'
```

## 条件

- 元ジョブの入力、未完了結果、最終状態、ログ全体をハッシュで照合する。最後の受理後の確定状態から、試行 296 では直前 295 試行、試行 297 では直前 296 試行を保持する。それ以後の棄却のみメモリ内で取り除く。両者の開始状態は同一で、片方の計算結果をもう一方に引き継がない。
- 本体は元ジョブと同じ `0071e565` を使う。隔離したコピーで 1 試行の判定後に終了させ、棄却時に小さな刻みを自動で続けない。元の Aitken 緩和、差分幅 10⁻⁷、GMRES 再始動 60、線形反復上限 3,000、力の許容値 10⁻⁸、線形の許容値 10⁻¹⁰ は全て固定する。
- 各試行について開始から 35 回補正後までの 72 イベントを照合する。線形求解の所要時間だけ除外する。元の履歴が合わなければ比較を中止する。
- これは一つの増分の診断であり、全重力での 5% 判定や途中保存からの正規の再開には使えない。元の停止記録はそのまま残す。

## 元ジョブのある環境で実行する

リポジトリ直下から実行する。隔離版のビルドには Git 履歴とオフラインの Cargo 依存パッケージが必要。未使用の出力先を指定する。

```powershell
$l = 'interim/2026-12-13-slope-linear'
$job = 'runs/water/weekly/xy2-h7-aitken'
$work = 'runs/water/weekly/aitken-cuts'
foreach ($mode in 'prepare','d1024','d2048') {
    python "$l/aitken_cutbacks.py" $job $work $mode
    if ($LASTEXITCODE) { throw $mode }
}
python "$l/aitken_cutback_audit.py" 'runs/new-cuts-evidence' --retain $job $work
```

次の試行を開始しないようにするには、出力先に空の `stop` ファイルを作成する。実行中の試行ではソルバーが停止要求を確認する時点まで時間がかかる。
