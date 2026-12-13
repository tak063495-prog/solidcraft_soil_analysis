# 4,800 要素の独立試験　GMRES 再始動 180 と変位の予測

2026 年 12 月 13 日 18:03 JST。差分幅 10⁻⁹ の[停止した計算](../2026-12-13-slope-section/stop-66/index.html)で、同じ親状態から[最小刻みの試行を検査](../2026-12-13-slope-linear/RESTART.ja.md)した。再始動までの反復数を 60 から 120 または 180 に増やすと、線形反復数と許容残差の上限を維持したまま 1 増分を受理できた。

そこで、2 条件のうち反復数が少なかった 180 を採用する。線形求解の作業配列は 120 のときより大きくなる。[2 区間で Newton 補正の回数を減らした変位予測](../2026-12-13-slope-linear/SECANT.ja.md)も有効にする。両方の設定を変えた場合の実用性を調べる。個々の設定の寄与をこの経路だけから分離できない。

- 同じメッシュ、材料、荷重、拘束、最小刻み 1/4,096、Newton 上限 35、GMRES 上限 3,000、ILU(0)、相対力残差 10⁻⁸、真の線形残差比 10⁻¹⁰。Aitken 緩和は使わない。
- ゼロから独立したジョブを実行する。元の停止した計算は保存する。入力と実行ファイルの識別情報は[入力検査の記録](secant-r180-input.json)に掲載する。途中の断面は荷重の実測値を使う。
- まず 3,927/4,096 以上を受理するか、その後の全重力と保持工程まで完了するかを確認する。両工程が成功した場合に限って独立検査と 3 断面の変位誤差判定を行う。元の系列に対する 5% の判定をこの診断で置き換えない。

## 計算方法

`$exe` に変位予測を含む信頼できる本体の実行ファイルを指定する。以下の手順はリポジトリのルートで実行する。入力検査用のスクリプトは元の 3 水準を生成し直して、対象の入力を照合する。新しいジョブでは 8 増分の受理ごとに保存する。

```powershell
$g = 'interim/2026-12-12-griffiths-levels'
$job = 'runs/xy2-new-r180'
python "$g/prepare_variant.py" secant_r180 $job $exe 'runs/new-r180-input.json'
if ($LASTEXITCODE) { throw 'input audit' }
& $exe run-stages-job $job
```

計算中は別の端末から断面を記録できる。入力を再検査する `--inputs-only` は変位の判定を保留する。

```powershell
python "$g/audit_managed.py" $job --inputs-only
python scripts/slope_milestones.py $job runs/xy2-new-sections 47 60 70 80 90 95.875 97.5 99 --keep --watch 45
```

計算を中断するときは `& $exe stop-stages-job $job` を使う。最終検査には元の実行ファイルを指定する。成功した解析が 5% を超えた場合も判定は失敗として残る。

```powershell
python "$g/audit_managed.py" $job --output runs/new-r180-audit --solver $exe
```
