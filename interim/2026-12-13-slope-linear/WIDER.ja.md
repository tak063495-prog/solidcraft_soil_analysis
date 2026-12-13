# Griffiths 斜面　最小幅に達する前の 2 試行を調べる

12 月 14 日 03:26 JST に条件を設定。[最小幅 1/4,096](LATE_SWITCH.ja.md)では 10 回目の線形求解が収束したものの、17 回目の線形求解で停止した。この最小幅は元の [再始動 500 の履歴](../2026-12-12-griffiths-levels/RECHECK_R500.ja.md)で 4/4,096 と 2/4,096 が順に線形反復の上限に達したために選ばれた。補償を使う設定で、その 2 試行のどちらかが先に受理されるかを確認する。

- 重力 4,068/4,096 の同じ確定状態に対し、失敗結果を複製して最後の 3 棄却をメモリ上だけで取り除く。出発時の受理数 94、棄却数 5、材料状態・変位・割線予測の履歴を維持する。
- 開発版 57473edf。線形求解ごとに再始動 500 の 3 周後から ILUT（0.0001、各側 400）と残差の補償を使用する。上限 3,000 反復、真の相対線形残差 10⁻¹⁰、相対力残差 10⁻⁸、Newton 上限 35、差分幅 10⁻⁹、材料則と荷重はそのまま。
- 幅 4/4,096 から始め、棄却した場合だけ元の幅の半減規則に従う。最初の受理または 2 回の棄却で試験を終了する。既に検査した最小幅には進まない。元のジョブと途中保存には書き込まず、再開用ファイルを発行しない。全重力と保持工程での変位基準は引き続き未達。

## 入力と初回の履歴の照合

[準備した独立ジョブ](../2026-12-12-griffiths-levels/COMPENSATED_R500.ja.md)の入力と設定を照合した。[最初の 6 件の照合結果](wider-prefix/summary.json)は途中までの検査。元の 1,719 件には 94 受理と 5 棄却があり、打ち切りの GMRES はなく、完了した求解は最大 1,001 反復。4,072/4,096 を目指した最初の 2 求解はともに 770 反復で、3 回目の求解に入るまでの力残差と材料分割も一致した。

再現には前述の元の停止ジョブ `$job`、入力を準備した `$case`、新規の試験先と記録先が必要。CLI は既存ジョブのハッシュを検査する。別途作成した実行ファイルや別の記録を元の入力として流用しない。途中で止める場合は試験先に空の `stop` を作成する。

~~~powershell
$l = 'interim/2026-12-13-slope-linear'
$work = 'runs/griffiths-wider'
python "$l/wider.py" $work $job
if ($LASTEXITCODE) { throw 'wider trial' }
python "$l/wider_audit.py" $job $work $case runs/new-prefix --prefix
python "$l/wider_audit.py" $job $work $case runs/new-prefix --prefix --check
python "$l/wider_audit.py" $job $work $case runs/new-result
python "$l/wider_audit.py" $job $work $case runs/new-result --check
python -m unittest discover -s $l -p test_wider.py
~~~

## 増分試験の結果

[2 試行の集計](wider-evidence/summary.json)　[元の進捗](wider-evidence/original.jsonl.gz)　[補償を指定した試験の進捗](wider-evidence/trial.jsonl.gz)

12 月 14 日 03:38 JST、2 試行とも棄却。判定は真の相対線形残差 10⁻¹⁰ のまま。各試行で打ち切り直前までの進捗は求解時間を除き元と一致し、棄却後の確定状態のハッシュは出発点のままだった。

|幅|線形求解が止まった回|一致した進捗件数|元の残差比|補償と ILUT を指定した残差比|
|---|---:|---:|---:|---:|
|4/4,096|3|6|1.571 × 10⁻⁹|1.668 × 10⁻¹⁰|
|2/4,096|11|22|2.445 × 10⁻⁹|2.872 × 10⁻¹⁰|

どちらも 3,000 反復を使い切った。完了した線形求解には切り替えがなく、打ち切り分には前処理の報告がない。[最小幅の試験](LATE_SWITCH.ja.md)も未達であり、同じ条件の長時間ジョブの開始は見送った。
