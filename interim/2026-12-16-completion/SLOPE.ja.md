# Griffiths 斜面の全自重までの載荷

平面ひずみの二次三角形6,400要素、3点積分、強度低減係数 F = 1.35 固定で、無載荷から全自重まで到達した2経路です。全自重は面積220 m²、単位体積重量20 kN/m³、奥行き1 mで4,400 kNです。このうち4,373.33 kNが自由度に、26.67 kNが拘束点に直接作用します。[各増分・全661地点の数値](slope.json)と[照合処理](slope.py)を収録しました。

| 要素配置 | 採用増分 | 自重 | 相対力残差の最大 | 支持反力の誤差の最大 | 参照点での変位の相対 L² 差 |
|---|---:|---:|---:|---:|---:|
| 千鳥配置（staggered） | 30 | 100% | 4.59×10⁻¹⁰ 未満 | 2.41×10⁻¹⁰ kN 未満 | 10.91% |
| 頂点を維持して再分割（delaunay） | 36 | 100% | 6.98×10⁻¹⁰ 未満 | 2.22×10⁻¹⁰ kN 未満 | 33.81% |

[要素生成](../2026-12-16-convergence/plane.py)では外周の辺と節点、全体面積、内部の辺の接続、全参照位置を検査します。どちらもドロネー分割を使い、千鳥配置だけは奇数行の内部頂点を右隣との中点に移しました。材料、拘束条件、載荷方法、残差基準は共通です。

[従来の接続](../2026-12-16-refinement/SLOPE.ja.md)では自重99.0845%で停止しました。2経路間の変位も千鳥配置を分母にすると21.67%違います。今回の収束は要素配置に依存します。変位のメッシュ収束、強度を後から低減する経路での F = 1.35 到達、破壊安全率の確定は含みません。

## 再計算

リポジトリ直下の PowerShell で実行します。Python には NumPy と SciPy が必要です。`CARGO_TARGET_DIR` を変更した場合は `$lib` を読み替えます。メッシュの対角線は SciPy の版や入力順の影響を受けるため、経路の照合では保存した接続も比較します。

~~~powershell
$u = 'interim/2026-12-16-completion'
$x = 'interim/2026-12-16-refinement'
$d = 'interim/2026-12-16-convergence'
$out = 'runs/check-slope-6400'
New-Item -ItemType Directory -Path $out
$env:OPENBLAS_NUM_THREADS = '1'
cargo build --release --locked --lib
$lib = 'target/release'
rustc --edition 2024 "$d/replay.rs" -L "dependency=$lib/deps" --extern "soil_fem_3d=$lib/libsoil_fem_3d.rlib" -O -o "$out/replay.exe"
foreach ($mesh in 'staggered','delaunay') {
    python "$x/advance.py" "$out/$mesh.npz" --steps 16 --limit 36 --diagonal $mesh
}
python "$u/slope.py" $out "$out/replay.exe" "$out/slope.json"
~~~

保存済みの2個の NPZ を使う場合は再求解のループを省けます。Python と Rust の両方で全66増分を再生し、Rust では座標と変位からひずみを作り直して、全材料点で三次元の材料則を適用しました。保存された最終応力との最大差は1.51×10⁻¹¹ kPa未満でした。
