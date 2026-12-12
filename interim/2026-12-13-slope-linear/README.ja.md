# 4,800 要素の斜面で同一の 1 増分を比較する

[同じ実行ファイルで 5 条件を比較した結果](SCREEN.ja.md)に、保持数を 64 に減らすと 2 条件とも線形反復上限に達した記録と、保持数 200 で除去しきい値を変えた場合の差を掲載した。

2026 年 12 月 13 日 08:22 JST に設定。[前回の再試行](../2026-12-12-griffiths-levels/trial/README.ja.md)と同じ親状態 0.4716796875、同じ試行幅 1/4096、中央差分幅 1×10⁻⁹、相対力残差 1×10⁻⁸、元の方程式での真の線形残差比 1×10⁻¹⁰、Newton 上限 35、GMRES 再始動 60、反復上限 3,000 を維持する。比較用に初期釣合いの 1 増分だけを解く。5% 変位基準の判定には用いない。

[小型の斜面で使った ILUT](../2026-12-04-griffiths-ilut-p6-02/README.ja.md) の drop 0.0001、各三角の保持上限 200 と、既定の ILU(0) で、成否、Newton 更新、GMRES 反復、線形求解時間、真の残差、状態識別子を記録する。ILUT の作業行を高速化する場合は、変更前後で計測時間と実行ファイルのハッシュを除く全イベント、状態、判定と反復履歴が一致することを要求する。条件を緩めず失敗も残す。

## 結果

19,320 自由度、格納項数 861,944 の同じ増分をすべて受理した。[検査結果](evidence/comparison.json) は各ビルドの 98 ファイルを確認し、変更が `src/linalg.rs` のみであることを照合する。表の時間は Newton 更新 9 回中の線形求解時間の合計で、コンパイルや全体剛性の組立時間を含まない。

|前処理|変更前|変更後|GMRES 合計|真の線形残差比の最大|最終相対力残差|報告された作業領域の最大|
|---|---:|---:|---:|---:|---:|---:|
|ILUT|[352.25 秒](evidence/old-ilut.jsonl)|[39.92 秒](evidence/new-ilut.jsonl)|213|8.747×10⁻¹¹ 以下|6.85347×10⁻¹⁰|140,745,080 B|
|ILU(0)|[35.23 秒](evidence/old-ilu0.jsonl)|[36.35 秒](evidence/new-ilu0.jsonl)|4,556|9.980×10⁻¹¹ 以下|6.85347×10⁻¹⁰|34,224,232 B|

- 各前処理について、バイナリ識別子と時間を除いた全反復履歴と受理後の状態ハッシュが変更前後で一致した。既定の ILU(0) は[以前の履歴](../2026-12-12-griffiths-levels/trial/h9.jsonl)とも一致した。前処理を切り替えると丸め誤差を含む最終状態は異なる。
- ILUT では列番号をキーにした木を毎行作る処理を改め、作業行の配列を再利用し、下三角で追加された列を番号順に処理する。保持する成分を絶対値と列番号で選んでから、列番号順に並べる。同値や一旦ゼロになる成分も試験した。因子生成時の一時配列の大きさは自由度に比例する。表の領域はソルバーの報告値で、一時配列を含むプロセス全体のメモリ使用量は測っていない。
- ILUT の新旧の時間比は約 8.82 倍。別の計算も動く環境で各 1 回の実測であり、速度を保証する基準にはしていない。この増分では変更後も ILU(0) の方が少ない時間と報告領域で済んだ。既定設定は変更しない。全工程での収束、変位の 5% 基準は未確認。

## 再現

リポジトリのルートで実行する。保存したログの検査だけなら、元の計算ディレクトリは不要。

```powershell
$d = 'interim/2026-12-13-slope-linear'
python -m unittest discover -s $d
cargo test --offline --release --locked --lib ilut
cargo test --offline --release --locked --test ilut
```

再計算にはこの記録のコミットと変更前の d31b8d65 を含む Git 履歴、固定した Rust、取得済みの依存関係、[前回の再試行](../2026-12-12-griffiths-levels/trial/README.ja.md)と同じ元の停止結果が必要。入力と出力は別にし、未使用の作業先を指定する。`--before` は専用コピーの 1 ファイルだけを Git の元の内容に戻す。チェックアウトは切り替えない。

```powershell
$case = 'runs/water/griffiths/xy2-ny1'
python "$d/experiment.py" $case runs/linear-old --before --with-default
python "$d/experiment.py" $case runs/linear-new --with-default
python "$d/compare.py" runs/linear-old runs/linear-new runs/linear-summary
```

ソースの SHA-256 は[旧版](evidence/old-build.json)の `ed2087ff…` と[新版](evidence/new-build.json)の `895c8b38…`。実験用フックは両方の隔離ビルドで同一とし、通常の実行ファイルには加えない。
