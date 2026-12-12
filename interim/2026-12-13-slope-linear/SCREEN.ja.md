# 4,800 要素で ILUT の保持数と除去しきい値を変える

2026 年 12 月 13 日 08:35 JST に設定。[作業行の高速化](README.ja.md)後の比較で、GMRES の反復は 213 回に下がったが、既定の ILU(0) より時間がかかった。因子を疎にしても収束し、報告作業領域と時間が下がるかを同じ 1 増分で調べる。

- `d9a06a7c` の本体と前回の切替フックを使用し、変更は専用コピー内の前処理選択だけとする。ILU(0)、drop 0.0001 と 0.001、保持数 64 と 200 の全 4 組を 1 バイナリで順番に計測する。2 つの従来条件は先に保存した全反復履歴とも照合する。実行時間と実行ファイル識別子だけは一致を要求しない。
- 前回と同じ親状態・試行幅・中央差分幅・許容値・反復上限を使用する。各条件で成否、Newton 更新、GMRES 反復合計、真の線形残差、最終力残差、作業領域、線形求解時間を記録し、停止した条件も残す。計測は各 1 回。時間の差は探索用とし、既定値、変位の 5% 基準、他の増分での優劣に用いない。

## 再現

[前回](README.ja.md#再現)と同じ元の結果と依存関係を使う。実行時と集計時に、プログラムの切替箇所以外の 97 ファイルに変更がないことを検査する。集計では全 5 件の終了を要求する。

```powershell
$d = 'interim/2026-12-13-slope-linear'
python "$d/screen.py" runs/water/griffiths/xy2-ny1 runs/linear-screen
if ($LASTEXITCODE) { throw 'screen' }
python "$d/screen_audit.py" runs/linear-screen runs/screen-evidence
if ($LASTEXITCODE) { throw 'screen audit' }
python -m unittest discover -s $d
```
