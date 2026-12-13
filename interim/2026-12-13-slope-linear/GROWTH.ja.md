# 初期釣合いの増分幅を戻せるか

2026 年 12 月 13 日 10:12 JST に試験条件を設定。[途中の断面](../2026-12-13-slope-section/README.ja.md)で局所的な塑性ひずみの増加が見えてきた。細かい一定刻みで受理を続けている区間について、刻み幅を広げたときの反復回数と、同じ荷重位置での履歴の差を同時に調べる。

## 条件と照合方法

- 元の計算から[第 15 世代](growth-evidence/origin.json)と[第 16 世代](growth-evidence/target.json)を読み取り、間の[公開ログ 146 件](growth-evidence/live.jsonl)を固定した。進行率 0.5615234375 → 0.5693359375、1/1,024 幅で 8 回連続受理。Newton 計 61 回、GMRES 計 34,910 回。元の区間は再計算しない。
- 専用ビルドだけで変更する。チェックポイントの識別子と内容、入力、親状態、125 試行の履歴を照合し、通常の復元処理と経路検査を終えた直後に次の幅を 2、4、8 倍にする。各条件は同じ親から個別に試す。前処理は元の ILU(0)、中央差分幅 10⁻⁹、相対力残差 10⁻⁸、相対線形残差 10⁻¹⁰、Newton 上限 35 回を維持する。
- 各条件で 4、2、1 回受理するか、最初の棄却で終了する。棄却した条件の再試行は行わず、親状態を変更していないことを検査する。到達時に限り変位、荷重、応力、塑性ひずみ、塑性仕事、間隙比、全 129,600 点の戻り先を元の第 16 世代と比較する。比較用の場は再開データにしない。
- 実行時間には他の解析の影響がある。受理・棄却、補正回数、線形反復回数と同じ荷重位置での差を記録する。これは途中区間の診断で、元の 5% 判定には用いない。製品版の刻み幅制御も変更しない。

## 再検査

```powershell
$d = 'interim/2026-12-13-slope-linear'
python -m unittest discover -s $d
```

再計算には、同一ジョブの検査済みメッシュと 2 世代の保存先を使用する。大きい保存ファイルと終点の全成分はローカルに保持する。出力先は新規に作成する。`$w/stop` があると次の条件は開始しない。

```powershell
$b = 'runs/water/weekly'
$w = 'runs/slope-growth-new'
python "$d/growth.py" $w --prepare "$b/parent-4/mesh.json" "$b/parent-15" "$b/slope-16/saved-slot"
if ($LASTEXITCODE) { throw 'build' }
foreach ($key in 'x2','x4','x8') {
    python "$d/growth.py" $w --run $key
    if ($LASTEXITCODE) { throw $key }
    python "$d/growth_audit.py" $w $key "$w/checked/$key"
    if ($LASTEXITCODE) { throw "audit $key" }
}
```
