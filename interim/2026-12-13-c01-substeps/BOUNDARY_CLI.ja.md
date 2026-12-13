# C-01 工程別設定をコマンドラインで試す

[実行用の入力](boundary-cli-case.json)は、湿潤柱の接触面が開離してから再び接触する 7 工程の例。初期釣合いを含めて各工程を基本 16 分割し、強制棄却は無効にしている。再接触の途中で保存した解析を再開し、連続して解いた場合と比較する。専用の計測ドライバーを使わず、試験版の `soil-fem-3d` の通常の JSON 入出力だけを使う。

ここで確認するのは設定、開閉状態、棄却、保存と再開の整合性である。[256、512、1,024 分割の収束判定](RECONTACT_FLOOR.ja.md)とは開離量も分割数も異なり、その 3 水準の結果に含めない。

## 入力で指定したこと

|指定先|この例での意味|
|---|---|
|`settings.mc_seed_void_ratio`|初期係数 0 の物体の初期状態と全変位から Mohr–Coulomb 材料の間隙比を計算する。全ての領域が常時有効で境界工程だけの例を使用する。|
|`settings.boundary_refinements.open.minimum_increment`|開離中に全体の刻みを通常の下限の 1/4 まで小さくできるようにする。|
|`settings.boundary_refinements.recontact.minimum_contact_substeps`|再接触中は接触則の局所分割下限を 4 から 8 にする。再載荷 `reload` にも同じ設定を使う。|
|`joint_system.global_step_control.path_error.one_sided_reclosure`|再接触点の片側の傾きから次の試行位置を提案する。採否は従来の力、滑り、散逸の条件で判定する。|

工程別設定のキーは入力の境界工程名に合わせる。設定のない境界工程と初期釣合いでは全体に指定した下限が使われる。

## 再現手順

PowerShell 7、Rust、Python の解析環境を使う。リポジトリ直下から実行する。最初のブロックは版を固定した[試験用の差分](boundary-options.patch)を新しい作業先に復元する。既存のソースや結果は変更しない。

```powershell
$ErrorActionPreference = 'Stop'
$PSNativeCommandUseErrorActionPreference = $true
$d = 'interim/2026-12-13-c01-substeps'
$src = 'runs/boundary-cli-source'
python "$d/boundary_prepare.py" $src
cargo build --locked --release --manifest-path "$src/Cargo.toml" --bin soil-fem-3d
$solver = "$src/target/release/soil-fem-3d.exe"
```

次のブロックで初めからの計算、途中保存、再開をそれぞれ実行する。結果は新規フォルダーに保存する。

```powershell
$w = 'runs/boundary-cli-cycle'
New-Item -ItemType Directory -Path $w | Out-Null
Copy-Item -LiteralPath "$d/boundary-cli-case.json" -Destination "$w/case.json"
$mesh = 'examples/joint-water-column-tet10-mesh.json'
$ground = 'examples/ground-joint-water-mc.json'
& $solver solve-stages $mesh $ground "$w/case.json" "$w/whole.json"
$count = python "$d/boundary_cli.py" $w
& $solver checkpoint-stages $mesh $ground "$w/case.json" $count "$w/checkpoint.json"
& $solver resume-stages $mesh $ground "$w/case.json" "$w/checkpoint.json" "$w/resumed.json"
python "$d/boundary_cli.py" $w --solver $solver --output "$w/summary.json"
```

`$count` は初期釣合いから数えた受理数で、再接触の進行率が初めて 50% 以上になる位置を選ぶ。棄却回数を加算しない。再開には途中保存時の入力一式と同じ実行ファイルを指定する。今後の工程だけを変更しても保存済みの解析の入力と一致しなくなる。

## 確認結果

**再接触 50% で保存して再開し、連続実行と同じ結果を得た。** [検査の記録](boundary-cli-restart.json)。初期釣合いから数えて 178 回目の受理、340 回目の試行の時点で保存した。保存時までの全試行と、再開後を含む全 7 フレーム、計 990 試行、最終状態を含む JSON 全体を照合した。計測時間の `elapsed_seconds` だけを比較から外した。したがって実行時間も含むファイルそのものの SHA-256 は異なる。

|工程|受理|棄却|工程末の 32 点の状態|
|---|---:|---:|---|
|初期釣合い|16|0|固着|
|せん断|47|33|滑り|
|開離|107|129|開離|
|再接触|73|87|滑り|
|反転|16|0|滑り|
|再載荷|152|174|開離|
|復帰|71|85|滑り|

通常の完了メッセージの受理数 466 は境界 6 工程の合計。初期釣合いの 16 を含めると 482 回になる。棄却は全て接触経路の誤差によるもので、508 回とも確定済みの状態が変化しなかった。別の検査として保存後の再載荷だけ分割下限を 8 から 9 に変えて再開を試みると、入力の不一致によりエラー終了し、出力ファイルは生成されなかった。
