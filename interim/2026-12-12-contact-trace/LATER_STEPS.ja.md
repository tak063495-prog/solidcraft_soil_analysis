# C-02　局所再平衡の継続検査

増分 837 の[角度分散による求積](ANGULAR_REFINE.ja.md)と、[履歴誤差の伝播と対向荷重の縮小](DIRECTION_BALANCE.ja.md)を継続した。積分点を使った元の d6 の計算は変更していない。

| 増分 | d6 保存時の下限 | 補正後の上限 | うち履歴の上限 | 変位誤差上限（pm） | 縮小率上限 |
|---|---:|---:|---:|---:|---:|
| [838](contact-travel/chain-838.json) | 20.72923664 | 0.77693947 | 0.07111023 | 0.456246 | 0.604510785 |
| [839](contact-travel/chain-839.json) | 26.42532044 | 0.71447112 | 0.10165230 | 0.642563 | 0.682243337 |
| [840](contact-travel/chain-840.json) | 19.73690317 | 0.98253097 | 0.15360313 | 0.945312 | 0.756283859 |

力の 3 列は相対残差またはその誤差上限を 10⁻¹⁰ で割った倍率で、正負で小さい下限と大きい上限を記載。保存時は 1 を超えて未達。補正後は、直前までの履歴と今回の面積分の不確かさを含めて上限が 1 未満であれば達成となる。各変位候補は元の保存変位に対し、600 個の自由成分だけを更新。最後の候補を積分深さ 11〜16 と 12〜17 で検査した。変位誤差の上限は補正候補とこの近傍の局所解との差で、空間離散化による誤差を含まない。

840 の負側の上限は、中心値の切り上げ 0.31258589 と面積分誤差 0.51634206、履歴誤差 0.15360302 の和。残る余裕は 0.01746903 倍である。判定は個々の載荷方向で行った。表の各列は正負で異なる側が最大になる場合がある。

方向の条件を検査した範囲は 840 まで。その後の載荷でも同じ縮小や誤差伝播が成り立つとは限らない。未検査の増分や試用版の施工例について合格とは判断しない。

~~~powershell
$c2 = 'interim/2026-12-12-contact-trace'
$b = 'runs/water/weekly'
$stop = "$b/directional-chain/stop"
python "$c2/direction_balance.py" "$b/duffy-balanced6" --step 838 --stop $stop --check
python "$c2/direction_balance.py" "$b/duffy-balanced6" --step 839 --stop $stop --check
python "$c2/direction_balance.py" "$b/duffy-balanced6" --step 840 --stop $stop --check
python -m unittest discover -s $c2 -p test_direction_steps.py
~~~
