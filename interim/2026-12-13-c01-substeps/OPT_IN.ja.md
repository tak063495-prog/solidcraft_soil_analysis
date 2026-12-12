# 再接触の片側推定を施工ジョブで試す

[変更した Rust の 2 ファイルの差分](reclosure.patch) ・ [実ジョブの受理・棄却](opt-comparison.json) ・ [6 通りの細分計算との違い](opt-distances.json)

通常版を維持し、`runs/` 以下の専用ビルドで入力に `predict_reclosure` を追加する。試験用の例は 12 要素の湿潤柱。通常の `solve-stages` で 7 工程を解き、確定状態、棄却、工程末の力、VTU、応力経路を確認した。研究用の [C-01 計測ドライバー](CURRENT.ja.md) とは別の実行ファイルを使う。

## 使用方法

`opt_in.py` は [計測用ビルドと同じ方法](CURRENT.ja.md#再現) で 5bd066b4 のソースを復元してから変更を適用する。以前の専用ビルドと 97 ソース・設定、10 試験ソース、140 例題、切替用の入力 2 件が一致した。比較対象の通常版の実行ファイルは別途管理する。

リポジトリのルートで PowerShell 7 を使う。本体 5bd066b4 の Rust ソース、例、試験と Cargo 設定を使うため、Git の履歴、Rust の固定版、rustfmt、取得済みの依存関係、Python の解析環境が必要。`CARGO_TARGET_DIR` は未指定にする。既存の出力先は再利用しない。

```powershell
$d = 'interim/2026-12-13-c01-substeps'
$work = 'runs/closing-cli'
$python = '.\.venv\Scripts\python.exe'
& $python "$d/opt_in.py" $work
if ($LASTEXITCODE) { throw 'build or tests' }
$trial = "$work/target/release/soil-fem-3d.exe"
$inputs = @{
    MeshFile = 'examples/joint-water-column-tet10-mesh.json'
    GroundFile = 'examples/ground-joint-water-mc.json'
    StageStress = $true
}
.\scripts\Invoke-Stages.ps1 @inputs -SolverPath $trial -StageFile "$work/on.json" -OutputDirectory "$work/demo-on"
```

`demo-on/index.html` で施工履歴を開く。`demo-on/stress/index.html` は地盤の応力経路を表示する。`on.json` はこの専用ビルド向けで、通常版に渡すと未定義のフィールドとして拒否される。

- `joint_system.global_step_control.path_error.predict_reclosure` を `true` にすると有効。`event_proposal`、`localize_friction_events`、`resolve_slip_path` の 3 項目も有効にする。省略または `false` なら従来の経路を使い、保存時にもこの項目を省く。有効と無効の間でチェックポイントを混用できない。
- 開いていた点が閉じる区間で、同じ側の 2 点から片側勾配を求める。区間内の候補が得られない場合は既存の 2 次式と線形補間を順に使う。閉合時だけ端点から最小刻みを超えて離れた候補を採用する。変位・応力を補間して受理せず、新しい荷重位置で再求解する。
- この版で変更するのは切替位置の提案だけで、力・線形解・滑り・散逸の受理条件と試行上限は通常版と同じ。C-01 計測ドライバーで使用した別の上限 1,787 はこの CLI に追加していない。

## 3 件の実行と比較

上の `demo-on` に加えて次の 2 件を実行する。最初に通常版をビルドした後、同じ `off.json` を通常版と専用版に渡す。

```powershell
cargo build --release --locked --bin soil-fem-3d
if ($LASTEXITCODE) { throw 'main solver' }
.\scripts\Invoke-Stages.ps1 @inputs -SolverPath 'target/release/soil-fem-3d.exe' -StageFile "$work/off.json" -OutputDirectory "$work/demo-prod"
.\scripts\Invoke-Stages.ps1 @inputs -SolverPath $trial -StageFile "$work/off.json" -OutputDirectory "$work/demo-off"
& $python "$d/opt_audit.py" $work
```

元経路の基本分割数 16、局所下限 4、最小刻み 1 / (16 × 65,536) の例。スイッチ以外の入力を揃えた。通常版と専用版の無効時は、計時と実行ファイルの SHA-256 を除く全結果が一致した。有効時の試行は 203 回増えた。

|設定|受理 / 試行|再接触の試行|復帰の試行|全受理点の力残差比の最大|
|---|---:|---:|---:|---:|
|通常版・専用版の無効時|394 / 748|53|66|9.728×10⁻¹¹ 未満|
|専用版の有効時|468 / 951|170|156|9.875×10⁻¹¹ 未満|

両設定とも初期釣合いを含む 7 工程で独立力残差比の最大は 5.185×10⁻¹¹ 未満。全棄却で保存履歴の維持を検査した。再接触と復帰で 32 点ずつ閉合を受理した。接触状態は 7 工程末で一致するが、塑性滑りの成分差は最大 13.668 μm に達した。

## 同じ物理入力で細分したときの値との比較

同じ経路を基本分割数 256・512・1,024 で解いた [同時細分だけの 3 件](REFINEMENT.ja.md) と [片側推定ありの更新版 3 件](CURRENT.ja.md) を両方参照し、全 7 工程末で各場の成分差の最大値と二乗平均平方根を計算した。元経路の同じ荷重と境界条件を照合した。N16 は局所分割、最小刻み、試行上限の指定、滑り・散逸の許容値が細分計算と異なるので、ここから観測次数を求めない。

|参照解 N1,024|塑性滑り 最大差 (μm) 無効 → 有効|累積滑り 最大差 (μm) 無効 → 有効|変位 最大差 (μm) 無効 → 有効|
|---|---:|---:|---:|
|同時細分のみ|13.6672 → 0.2316|15.5374 → 0.3847|0.07092 → 0.07092|
|同時細分と片側推定|13.6699 → 0.2316|15.5404 → 0.3870|0.07092 → 0.07092|

6 件のどれを比較元にしても、片側推定を有効にすると塑性滑りの最大成分差は 13 μm 超から 0.24 μm 未満、累積塑性滑りは 15 μm 超から 0.40 μm 未満になった。一方、変位の最大差は不変、変位差の二乗平均平方根は約 0.057% 増加した。いずれの細分結果も厳密解ではなく、滑りの精度上限や他の地盤での改善は保証できない。

保存値の検査は `python -m unittest discover -s $d` を使う。生データから再集計する場合は [比較スクリプト](opt_distances.py) に、採録時の CLI の作業先、同時細分の作業先、更新版の作業先の順で渡す。保存済みの出力と入力のハッシュを要求する。

[専用の結合試験](joint_reclosure.rs)では設定の有効化と入力検査、閉合を伴う棄却・再試行、力と履歴の条件、チェックポイントからの再開、設定違いの拒否を検査する。これら 2 件と専用ライブラリ 99 件が成功した。初回のライブラリ試験では隔離先に斜面と線形求解の参照ファイルが欠けて 4 件が失敗したため、作成手順に参照ファイルを含め、同じソースで全 99 件を再実行した。

### 専用版の結合試験

12 月 13 日 06:19 JST に専用ビルドの JOINT 結合試験 10 対象をすべて確認した。新規 2 件を含めて 61 件が成功した。ライブラリ 99 件と合わせて 160 件。これは専用ビルドの部分試験であり、[通常版の検査件数](../2026-12-13-regression/README.ja.md)には加算していない。

|対象|成功数|
|---|---:|
|joint_reclosure|2|
|joint_birth|9|
|joint_birth_law|2|
|joint_crack_tip|7|
|joint_ext_combos|6|
|joint_global_step|3|
|joint_law|6|
|joint_path_error|7|
|joint_water|9|
|joints|10|
