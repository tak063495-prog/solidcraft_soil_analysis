# NC-01　最初の材料入力を作る前に親を保存する

P20 では各系列の最後だけに完全な親を保存していた。点 272 の停止時の親は残っておらず、ハッシュから復元することもできない。[今回の記録器](parent_archive.py)は、将来同じ形式の計算で親を破棄する前に、試行番号別に次の 2 ファイルを作る。

- `trial-1407.json.gz` は全体試行の開始行、全 1,296 点の状態、荷重、割線、750 成分の変位、親に記録された次の幅を含む。実際の試行幅は開始行から取得する。指定した積分点について、予測ひずみ、物理応力の指数、正規化入力と点番号対応を保存する。自由度順、最初の 1,296 点分の材料要求全体のバイト数と SHA-256 も記録する。
- `trial-1407.prepared.json` は、実際に送信する直前の入力が保存時に再構成した要求と一致したときだけ作る。入力が一致しなければ送信前に例外を返す。この記録から、子プロセスが起動したか、点 272 まで評価が進んだか、材料計算や全体試行が成功したかは判断できない。

ファイルは同じディレクトリの一時ファイルに書き、同期、閉鎖後にハードリンクで確定する。対応するファイルシステムで使う。同じ試行番号のファイルは上書きしない。入力と出力の系列を混ぜないよう、実験ごとに保存先を分ける。

## 元の入口を使った検査

[試験コード](dry_capture.py)では保存済みの 4 親だけを使用した。P2 の `Section.evaluate` のソースをハッシュ照合して読み込み、初回の分割更新と 2 回目の入力組立までを実行する。子プロセスに渡す直前で検査用の関数により終了させる。P20 の拡張精度での剛性・力の組立はこの先にあるため、ここでは行わない。

[検査記録](evidence/capture.json)では、通算 1,407〜1,410 の各材料要求（約 780 kB）が 4 件とも一致した。全親を圧縮保存して取り出すと、元の状態と一致した。点 272・351 の入力 8 件は [既存の対照](evidence/entry.jsonl)とバイト単位で一致した。全体試行の追加 0 件、材料要求の実送信 0 件。元の通算上限 2,000 は消費済み。**停止時の親が復元できたのは 0 / 10 件**で、NC-01 は未達のままである。

```powershell
$d = 'interim/2026-12-13-nc-entry'
$w = 'runs/nc-record-check'
python interim/2026-11-22-impl-linear-solver/prepare_inputs.py "$w/inputs" --cloud-original
python "$d/dry_capture.py" "$w/inputs" "$w/dry" "$w/summary.json"
python "$d/dry_capture.py" "$w/inputs" "$w/dry" "$d/evidence/capture.json" --check
python "$d/parent_archive.py" "$w/inputs" "$w/dry" 1407 --extract "$w/first"
python -m unittest discover -s $d
```

`--extract` は新規ディレクトリに `parent.json.gz`、点ごとの `entry.jsonl` と `requests.jsonl` を出力する。照合には P20 の元の台帳を使う。元の台帳にない別の実験の記録を調べる場合は、Python の `verify(geom, root, start, verdict)` に当該実験の開始行と終了行を指定する。終了行がない場合は `verdict` を省ける。親のみ保存できた場合は `batch_prepared` が false となる。

## 後続の独立した実験に組み込む場合

既定では使用しない。P20 形式の記録器で開始行を台帳に出した直後、`correct` に渡すモデルを試行ごとに準備する。次は呼び出し側の例。既存の P20 生成器や計算回数は変更していない。

```python
from observe import observe
from parent_archive import Archive

# 計算の設定時に 1 回だけ用意する。inputs と output は pathlib.Path
archive = Archive(inputs, output, ["ordinary-named"], [272, 351])

# 開始行 start と、その行の元になった 5 項目の親 parent を使用
pending = archive.begin(start, parent)
trial_model = observe(model, pending)
```

`trial_model` は当該試行にだけ渡す。[観測処理](observe.py)は評価関数の名前空間を試行ごとに複製する。元のモデルと他の試行の送信処理は変えない。対象外の系列では元のモデルを返す。試行中に変位補正や差分評価があっても、2 回目以降の材料要求は記録対象外である。最初の候補を組み立てた事実と、各点での実際の局所反復の履歴は区別する。

## 調べる点を追加する

保存時に指定できる範囲を有効材料点番号 0〜1,295 に広げた。例えば `Archive(inputs, output, ["ordinary-named"], [272, 351, 378])` と指定すると、入口の材料入力 3 件を順に保存する。重複と範囲外はエラーになる。点の選択で 1,296 点分の材料要求は変わらない。点番号は 0 始まりで、有効な要素の順序に基づく。全メッシュでの番号は `mesh_point` を参照する。

停止した試行の親が手に入った場合は、`entry.py` の末尾に `--points 272 351 378` を付けると、台帳と親を照合して同じ順序で 3 行の入力記録を保存できる。既定は従来通り点 272。今回の [点 378 を含む追加の局所検査](../2026-12-13-mcc-linesearch/OTHER_POINTS.ja.md)は停止時とは異なる保存親に対するものである。
