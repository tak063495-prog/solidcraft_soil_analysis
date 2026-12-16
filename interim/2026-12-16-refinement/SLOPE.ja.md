# Griffiths 斜面の静的な限界と変位履歴

[計算履歴と検算値](data/slope.json)　[下限を示す応力場](data/stress-8-1375.json.gz)　[上限を示す回転領域](rotation.py)

## 静的なつり合い

固定した[断面形状と支持条件](../../tests/data/griffiths_corner_geometry.json)に対し、粘着力と摩擦角の正接を係数 F で割ります。底面の両方向を固定し、左面は水平方向だけ拘束します。単位体積重量は20 kN/m³、断面積は220 m²です。

静的なつり合いが成立する限界を、従来の 1.374 以上 1.402 未満から **1.375 以上 1.398 未満** に絞りました。対象はこの理想断面の静的に許容される応力場です。塑性流動の経路や実際の斜面の安全率は確定しません。

### 下側の確認

[lower.py](lower.py) で Airy 応力関数の候補を求め、丸めた後の応力場を [limit_proof.py](../2026-12-16-priorities/limit_proof.py) で判定しました。探索時に Clarabel は101反復で NumericalError を返しました。最適性は前提にしていません。候補の整数係数から計算し直し、重力とのつり合い、内辺両側の表面力の相殺、自由表面、左壁のせん断力、降伏条件をすべて満たすことを確認しています。ステータスだけで候補を採用する経路はありません。

F = 1.375 で小三角形76,800個、内辺114,960本、自由境界240辺です。降伏条件の比の上限は0.999938185です。各小三角形で応力は一次、許容応力の集合は凸なので、3頂点の検査を内部にも適用できます。

### 上側の確認

[rotation.py](rotation.py) は斜面上部から法尻までの折れ線で領域を切り出し、その上側を剛体回転させます。折れ線の端点以外は地盤内部にあり、x は厳密に増加します。動く領域は底面の法尻の一点以外に固定辺を含みません。集中反力をその一点に置かない通常の連続体のつり合いを対象にしています。

回転中心を (h, b)、左から右へ向かう線分を (dx, dz) とすると、速度は (b − z, x − h) です。回転領域へ向かう法線成分と接線成分に線分長を掛けた量をそれぞれ N と T とします。

- N = (x − h) dx + (z − b) dz は線分上で増加し、T = (b − z) dx + (x − h) dz は一定です。
- 全32,768線分の始点で F N ≥ tan(20°) |T| を整数で確認し、全線分上で成り立つことを使います。
- Mohr–Coulomb 条件から内部仕事の上限は法線開きの積分に 10 / tan(20°) を掛けた値です。重力の仕事は回転領域上で 20 (h − x) を積分した値です。多角形の一次モーメントを使い、両者の比の上限は0.999819752938でした。

重力の仕事が内部仕事の上限を上回るため、F = 1.398 ではこの断面の静的なつり合いは成立しません。丸めた多角形そのものが検証対象です。対数らせんへの近似精度や探索プログラムの収束判定には依存しません。

## 平面ひずみの変位

[荷重経路の継続](advance.py)と[段階低減](reduction.py)で初期状態を区別します。3次元材料パラメーターは E = 100,000 kPa、ν = 0.3、c = 10 kPa、φ = 20°、膨張角0°です。面外ひずみを0に固定し、面外応力は履歴として保持します。

1. 初めから F = 1.35 とする経路では、400要素と1,600要素が全自重で収束しました。6,400要素では元の3点積分の第60増分から再計算し、自重の99.0570%から **99.0845%** まで進みました。最後の収束点の相対力残差は再計算で 7.6×10⁻¹³ 未満です。その後、最小刻みを 1/16,777,216 にしても進めませんでした。7点積分は96.2540%までです。
2. 強度を低減しない状態で全自重を載せてから F を増やす経路では、6,400要素でも全自重でつり合います。最後に採用できる係数は載荷・低減の刻みに依存します。1,600要素でも1.33325と1.35366に分かれました。6,400要素では自重32分割で F = 1.325 まで進み、終盤の開始点と刻みを変えた経路で1.33671196、1.338194225043まで進みました。後者の最終残差は6.64×10⁻¹³未満です。段階低減で F = 1.35 には達していません。この差があるため、未収束点から破壊時の係数を決めていません。

[補助的な荷重経路](predict.py)、[弾性応答を混合する予測](homotopy.py)、[弧長による予測](arc.py)も試しました。予測中の状態は出力履歴に入れません。元の材料則でつり合う前に停止した試行を、全荷重での参照解との一致判定に使っていません。変位が局所化し得る状態で刻み幅だけを変えても停止点が揃わず、6,400要素で解の不存在や原因の一意性までは示せません。

[slope_audit.py](slope_audit.py) は保存された累積変位の差から毎回応力を再構築します。[独立した Rust 再計算](../2026-12-16-convergence/replay.rs) は本体の材料実装を呼び、強度を変えるときは直前のパラメーターを渡す integrate_transition_partition を使います。12経路586増分を再生し、各増分の相対力残差を10⁻⁹未満、実装間の残差差を2×10⁻¹²以下、最終応力差を10⁻⁸ kPa未満、反力誤差を10⁻⁶ kN未満と確認します。

## 再現

従来の[試験手順](../2026-12-16-convergence/README.ja.md)と同じ Python 環境と Rust ライブラリーを使います。静的な上限と下限はアーカイブから再検算でき、Clarabel は新しい下限候補の探索時だけ必要です。

~~~powershell
$x="interim/2026-12-16-refinement"
$cc="interim/2026-12-16-convergence"
$z="runs/water/weekly/convergence-1216"
$env:OPENBLAS_NUM_THREADS=1
python "$x/rotation.py"
python -m unittest discover -s $x -p test_archives.py
~~~

数値履歴 ZIP の展開先を $out に指定します。Rust の再計算プログラムは、従来と同じ手順で現在の replay.rs をビルドします。固定の F と変化する F の両方を扱えます。

~~~powershell
python "$x/slope_audit.py" "$out/replay.exe" $out sl1q2s16 sl2q2s16 back60 four7 red1 red2 red2b red4 red4b jump05 rt64 rt65k73
~~~

履歴の作り直しには別の空の出力先を使います。停止した経路でも採用した増分までを npz に保存し、終了コードを非ゼロにします。途中経路が終了コード0になるように基準を緩めていません。

~~~powershell
python "$x/advance.py" "$out/back60.npz" --prefix "$z/sl4q2s16.npz" --keep 60 --steps 16 --mode both
python "$x/advance.py" "$out/tiny.npz" --prefix "$out/back60.npz" --keep 61 --steps 2048 --minimum 16777216
python "$cc/plane.py" "$out/four7.npz" 4 5 8 --match "$z/sl2q2s8.npz" --subdivide
foreach ($n in 1,2,4) {
    python "$x/reduction.py" "$out/red$n.npz" $n
}
foreach ($n in 2,4) {
    python "$x/reduction.py" "$out/red${n}b.npz" $n --steps 16 --increment .0125
}
python "$x/reduction.py" "$out/jump05.npz" 4 --steps 32 --increment .05 --maximum 1.35
python "$x/continue_strength.py" "$out/jump05.npz" 64 .001 1.6 "$out/rt64.npz"
python "$x/continue_strength.py" "$out/jump05.npz" 65 .004 1.25 "$out/rt65.npz"
python "$x/continue_strength.py" "$out/rt65.npz" 73 .004 1.8 "$out/rt65k73.npz"
New-Item -ItemType Directory -Path "$out/proofs" -Force
python "$x/lower.py" $out 8 1375
~~~

配布された履歴から比較表を出し直す場合は、展開先の slope.json を退避してから下記を実行します。400・1,600要素の固定経路には [plane-data](../2026-12-16-convergence/plane-data) にある同じファイルを使います。

~~~powershell
New-Item -ItemType Directory -Path "$out/proofs" -Force
Copy-Item -LiteralPath "$x/data/stress-8-1375.json.gz" -Destination "$out/proofs/"
python "$x/slope_report.py" $out "$out/replay.exe" stress-8-1375.json.gz "jump05=6,400　段階低減・32分割" "rt64=6,400　終盤再分割 1" "rt65k73=6,400　終盤再分割 2"
~~~
