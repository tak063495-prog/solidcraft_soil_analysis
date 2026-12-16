# C-02　全4,156増分の接触力を再計算

[比較結果](data/contact.json)・[正方向 CSV](data/plus.csv)・[負方向 CSV](data/minus.csv)・[法線力の整数検算（正）](data/plus.normal.json)・[法線力の整数検算（負）](data/minus.normal.json)

## 比較の範囲

元の d6 解を初期推定に使い、接線方向の積分を細かくして正負両方向を解き直しました。各増分の出発点は直前に採用した同じ分割の状態です。増分ごとに d6 の摩擦力へ置き換える操作はありません。法線方向の圧力には別に4次式の正部分を使います。

| 分割 | 接触面2枚の接線積分点数 | 正方向の最大相対力残差 | 負方向の最大相対力残差 |
|---|---:|---:|---:|
| d7、各子三角形で6×6点 | 1,179,648 | 1.493×10⁻¹¹未満 | 1.493×10⁻¹¹未満 |
| d8、各子三角形で5×5点 | 3,276,800 | 1.495×10⁻¹¹未満 | 1.487×10⁻¹¹未満 |

2枚をそれぞれ4分割する操作を深さ分繰り返し、Duffy 変換で積分します。d6 は294,912点です。d8 では分割数と子要素の求積次数を同時に変えました。この3点で空間収束次数は推定していません。

- [接触計算](contact.py)では600自由度を面の75成分に縮約し、粗い積分の接線行列で試行変位を計算します。[Rust 側](contact.rs)は採用前と試行中の2組の状態を持ちます。試行の再評価は以前の履歴を変更しません。接線力は法線方向の開閉と分割ごとの摩擦円への射影を反映します。
- [既存の区間判定](../2026-12-12-contact-trace/face_balance.py)に従い、固着区間 1–829 と完全開口区間 1,050–2,002、3,614–3,705 は解析積分を使います。次の増分へ渡すため、区間末の変位と弾性滑りを全積分点で復元します。
- [再検算](contact_check.py)では元の拘束変位を照合し、各増分の全節点変位から面力を復元します。縮約行列を用いず、両側の節点に逆向きに組み立てた後、自由な600成分の力のノルムを荷重ノルムと1 kNの大きい方で割ります。接線力の構成則カーネルは求解時と共通です。別実装との照合は小規模な開閉・再接触履歴を[回帰試験](test_refinement.py)で行います。

## 法線方向の積分誤差

[pressure_check.py](pressure_check.py) は上下の節点変位を別々に二進有理数として受け取ってから引き算します。各経路の全面圧縮2,929増分と完全開口1,045増分は[有理数による判定と積分](../2026-12-12-contact-trace/normal_rational.py)を使います。正負の領域を両方含む182増分は [normal_partial.rs](../2026-12-12-contact-trace/normal_partial.rs) で深さ10から必要時に11まで細分しました。

再計算した法線力と保存値のずれ、積分の残った不確かさを、正負両面を含む力のノルムで評価します。正規化の分母を安全側に整数へ切り下げ、測定した相対残差に加えて10⁻¹⁸単位で切り上げます。全16,624件が10⁻¹⁰未満、最大は d8 正方向の増分3,769で9.8045411×10⁻¹¹です。この判定は法線力の積分誤差についてのものです。バルクの演算と接線方向の積分は数値計算です。

## 変位の差

すべての増分・節点で3成分の差のノルムを求めました。正負を通じた最大差は d6–d7 で0.703072 nm未満、d6–d8 で0.655802 nm未満、d7–d8 で0.138760 nm未満です。最後の比較で最大差が出た増分は両方向とも3,485です。上下の相対変位差では最大0.266903 nm未満でした。各行の実際の最大値を CSV に、相対差と面の相対変位差を JSON に保存しました。

これらの差は各分割の解同士の比較です。接線力も含めて面上を連続的に扱う[補正履歴の検証](../2026-12-12-contact-trace/CONTINUATION.ja.md)は別の経路です。摩擦の累積滑りの誤差や、未検証の後続増分に連続面の保証を拡張していません。

## 再現

リポジトリ直下から PowerShell で実行します。Rust、NumPy と従来の d6 保存経路・接触試験の入力が必要です。ローカルの保存経路の配置は [接触履歴の手順](../2026-12-12-contact-trace/CONTINUATION.ja.md)と同じです。出力先は空のフォルダーを指定してください。

~~~powershell
$x="interim/2026-12-16-refinement"
$b="runs/water/weekly/duffy-balanced6"
$out="runs/contact-check"
New-Item -ItemType Directory -Path $out
$env:OPENBLAS_NUM_THREADS=1
rustc --edition 2024 "$x/contact.rs" -O -C target-cpu=native -o "$out/contact.exe"
foreach ($s in "plus","minus") {
    foreach ($entry in @(@("seven",7,6),@("eight",8,5))) {
        $name,$depth,$order=$entry
        $p="$out/$name$s.npz"
        python "$x/contact.py" $b "$out/contact.exe" $s $p --depth $depth --order $order
        python "$x/contact_check.py" $b "$out/contact.exe" $p $s $depth $order
    }
    python "$x/pressure_check.py" $b $out $s
}
python "$x/contact_report.py" $b $out
~~~
