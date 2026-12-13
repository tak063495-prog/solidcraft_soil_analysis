# /15 接触面の再設置履歴の確認

[部分再設置の HTML](../../docs/joint-review-rebirth.html) と [操作手順](../../docs/JOINT_REVIEW.ja.md)。表示データは実際に解いた5工程の結果。ブラウザーの閲覧時に外部通信を行わない。

## 修正した不具合

T3 の [partial-face-rebirth](partial-face-rebirth) では最後の工程で、同じ Seam の2面に異なる世代がある。従来の VTU 出力は接合名をキーにして最後の台帳を採用したため、再読込でも全32点を第2世代と誤表示した。出力直前に作った配列との往復検査ではこの誤りを検出できなかった。新しい処理は接合名・面番号・両側の所有要素・面積・保存した積分点番号を照合する。再設置前の接合単位の台帳と再設置後の面単位の台帳について、世代ごとに凍結した値が再分割で変わらないことも確認する。

| 工程 | 結合拘束 | 有効接触 | 所有要素の撤去で無効 | 第1面 / 第2面の世代 |
|---|---:|---:|---:|---|
| 初期釣合い | 32 | 0 | 0 | 0 / 0 |
| birth | 0 | 32 | 0 | 1 / 1 |
| death | 32 | 0 | 0 | 1 / 1 |
| remove_one_owner | 16 | 0 | 16 | 1 / 1 |
| partial_rebirth | 0 | 16 | 16 | 1 / 2 |

新しい VTU を読み直すと #0〜15 は第1世代、#16〜31 は第2世代となる。第1世代の履歴は両面で保持している。初期力の面平均引継ぎ `transfer_force_face_mean` にもコード 2 を割り当てた。旧コードの −1、0、1 は変えていない。面平均引継ぎと従来の引継ぎをそれぞれ既知の 100 kPa 圧縮・12 kPa せん断で再求解し、新設時の値とコードを確認した。

## 再現

```powershell
cargo build --locked --release --bin soil-fem-3d
$d = "interim/2026-12-12-joint-review"
$solver = "target/release/soil-fem-3d.exe"
python "$d/verify.py" -v
python tools/test_export_joint_review.py -v
python -m unittest discover -s tests -p test_joint_birth.py -v
```

実行ファイルを変更する場合は環境変数 `SOIL_FEM_SOLVER` に設定する。入力3ファイルは [元の A-02 目録](../2026-11-25-joint-birth-projection-a02/evidence-manifest.json)の `fresh/refusals/partial-face-rebirth` から複製し、試験で SHA-256 を照合する。このケースは後続の [T3](../2026-11-21-impl-t3-tip-crossing-birth/README.ja.md) で導入された経路で解いている。旧記録は変更しない。

[17件の照合結果](exports.json) は `tools/verify_joint_birth.py` で新しく解いた15件と、T3 の partial-face-rebirth、body-across-tip-stress_free の再求解を対象にした。76フレーム、積分点と工程の組合せ2,172件で、HTML の値、VTU の再読込、台帳と所有要素の対応を照合した。湿潤例は連続水圧、定常浸透、指定水位、地盤側圧力を含む。HTML は通信を無効にした Edge でこの17件と旧形式6件の操作を確認した。

```powershell
# 1件から実行可能。各フォルダーには mesh.json と run.json が必要。
python "$d/compare_exports.py" $solver runs/review-comparison.json runs/partial-rebirth
```

ここで検証したのは出力と閲覧の整合性である。独立した力学検証の代わりにはならない。新たに湿潤の面単位での部分再設置を許可していない。A-02 全体や湿潤滑りの収束に関する元の判定は変更していない。

## 接触面の仕事と散逸の検査

[7 工程の例と数値の読み方](../../docs/JOINT_REVIEW.ja.md#開離再接触で増えた塑性散逸を調べる)。接触圧とせん断力密度から各ばねの弾性エネルギーを復元する。設置時の弾性エネルギーを考慮して各点の仕事の収支を検査し、有効点の面積積分を解析結果の 4 つの集計と照合する。表示は J/m² と J に換算している。

```powershell
python -m unittest discover -s tools -p test_export_joint_review.py
python interim/2026-12-12-joint-review/verify.py
# Playwright と Edge を用いた表示・CSV の照合
python interim/2026-12-12-joint-review/verify_energy.py 'C:/Program Files (x86)/Microsoft/Edge/Application/msedge.exe'
```

湿潤柱、部分再設置の 2 例に加え、湿潤柱の三角形を表示上だけ 2 つの選択肢に分けた例で、表示と CSV の切り替えを調べた。幅 1,280 px と 375 px で全工程の各積分値、欠測、増分と工程の移動を照合した。
