# 固定した地盤の初期体積から間隙比を評価する試験

2026 年 12 月 13 日 09:52 JST に条件設定。[増分の更新方法を変えた試験](VOLUME.ja.md)で細かい水準の差が約 245 分の 1 に縮小したが、間隙比の工程別判定が残った。初期の体積と全ひずみを直接使える条件で、逐次加算が残した誤差を調べる。

- 既存の [専用ビルド](CURRENT.ja.md) を検査した上で別に複製する。初期変位ゼロ、全要素が有効なまま、材料交換も再設置もなく、初期釣合い後は境界変位だけが変わる C-01 元経路に限る。従来の 3 水準の入力・材料・接触則・刻み・試行上限を変更しない。
- 各材料点で従来の応力と塑性状態を計算した後、同じ試行変位と要素の B 行列から引張正の全体積ひずみ t を求める。初期地盤の当該物体に指定された e₀ を使い、間隙比を e₀+(1+e₀) expm1(t) とする。この関係は圧縮正の各体積ひずみ増分に対する従来の体積比の積に等しい。初期体積が変わる場合には使えない。正値と有限性を検査し、採否は従来の全体試行の処理をそのまま使う。計算後の出力ファイルは編集しない。
- 7 工程・22 場を従来の基準で判定し、全試行の採否・座標、残り 21 場が一致するかを確認する。初期釣合いは Python で独立に計算した全ひずみとも照合する。細分の差が浮動小数点の丸めに近づいた場合は観測次数の解釈を限定する。既存の未達と既定ソルバーの挙動は変更しない。

## 再現手順

`$current` は [比較元の作業先](VOLUME.ja.md)。ビルドの照合では比較元と異なるソースが `src/stages.rs` の指定位置だけであることを確認し、既存の計算結果を変更しない。新しいフォルダーを使用する。

```powershell
$d = 'interim/2026-12-13-c01-substeps'
$next = 'runs/c01-seed-volume'
python "$d/reference_volume.py" $current $next
if ($LASTEXITCODE) { throw 'build' }
foreach ($n in 1024,512,256) {
    python "$d/reference_volume.py" $current $next --level $n
    if ($LASTEXITCODE) { throw "N$n" }
}
python "$d/reference_volume.py" $current $next --audit "$next/reference-volume.json"
python -m unittest discover -s $d
```
