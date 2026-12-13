# NC-01　中点則の分割数を材料点ごとに比較する

[分割の選択試験](DOUBLING.ja.md)を Rust の `Parameters::midpoint_partition_study` で行える。全体解析からは呼び出さない。保存済みの親状態を変更せず、毎回その親と同じひずみ増分から計算する。

## 1 点を試す

リポジトリ直下の PowerShell で実行する。入力例は P9 の正規化済みの 1 件。全体のデータや以前の試験出力は不要。

~~~powershell
cargo build --locked --release --example mcc_partition_study
$exe = "target/release/examples/mcc_partition_study.exe"
Get-Content examples/mcc-midpoint-study.jsonl | & $exe | ConvertFrom-Json | Select-Object -ExpandProperty attempts
~~~

入力は 1 行に 1 件。識別文字列 `id`、点番号 `point`、中点則の材料定数 `law`、親 `state`、圧縮を正とする工学ひずみ増分 `strain`（xx, yy, zz, xy, yz, zx）、開始分割数 `count` を与える。入力例では応力と圧密降伏圧力に共通の倍率をかけている。出力をそのまま実地盤の kPa 値として用いない。

例では 1 分割の線探索で停止し、2 分割で初めて解が得られる。4 分割から変化量が出る。16 分割では接線の相対変化が 0.168% あり、32 分割で 0.04193% に下がって初めて全項目を満たす。

- 例題は開始分割数の 1、2、4、8、16、32、64 倍までを順に試す。各水準の分割数の上限は 100,000。入力不正はエラーで終了する。材料計算の失敗は `attempts[].error` に残して比較を打ち切り、さらに細かい水準で連続して 2 回解けたときに比較を再開する。
- `change` は応力 6 成分、圧密降伏圧力、接線 36 成分それぞれの差のユークリッドノルムを細かい側のノルムで割った値。3 項目とも 10⁻³ 以下になる最初の細かい側を選ぶ。相対変化は誤差の上限を保証しない。
- `selected` が `null` なら採用できる応答はない。選択時の `update` と列優先の `tangent_column_major` は固定分割で再計算した値と同じ。接線は分割数を切り替える操作を微分していないので、差分検査では選んだ分割数を固定する。

## 以前の固定分割試験との照合

[結果](native-partition.json)では次の全 6,032 入力で選択された更新状態と接線が従来の同じ分割の出力に一致した。256 倍の応答は選択に用いず、最後に比較した。いずれも 3 指標で相対差 0.1% 以内。試行した分割数の合計は失敗した水準もすべて要求分として数える。

|入力|件数|開始時の停止|要求分割数の合計|256 倍との接線の最大相対差|
|---|---:|---:|---:|---:|
|P9|848|112|50,667|0.03308%|
|P20 の 4 親、点 272 と 351|8|0|504|0.01123%|
|同じ親の残り 1,294 点|5,176|0|17,338|0.03121%|

P20 は受理済みの 4 親の予測値を使った。停止時の親を復元できた件数は 0 / 10 のまま。既存の二次差分検査の未達と NC-01 の全体停止を残している。

## 保存した生データがある場合の再検査

以前の [P9](DOUBLING.ja.md) と [P20](OTHER_POINTS.ja.md) の各水準の JSONL を含む作業ディレクトリを `$b` に指定する。新規保存先の名前を変えて実行する。`--check` は材料計算を再実行せず、固定分割入力・出力のハッシュ、行の順序と失敗、変化量、採用した状態・接線、256 倍との比較、集計を再検査する。

~~~powershell
$n = "interim/2026-12-13-mcc-linesearch"
$b = "runs/water/weekly"
python "$n/native_partition.py" $b runs/new-study runs/new-study.json --run $exe
python "$n/native_partition.py" $b runs/new-study runs/new-study.json --check
python -m unittest discover -s $n
~~~
