# 修正 Cam Clay の施工履歴の照合

[操作例](../../docs/stage-mcc.html) ・ [表示手順](../../docs/STAGE_MCC.ja.md) ・ [検査記録](audit.json)

2026 年 12 月 13 日の SolidCraft 由来の 2 層地盤。Tet10 48 要素、1,296 点、7 工程。元の解析は [応力経路の CLI 検証](../2026-12-13-stage-stress/README.ja.md) と共通。水圧・有効応力と地盤点の配置を検査したうえで、VTU の材料モデル、先行圧密圧力、塑性ひずみ 6 成分を再照合する。地盤の材料名に含まれる Mohr-Coulomb という文字列は判別に使わない。

|工程|F の絶対値が 10⁻⁸ 以下の点|p′c が初期値を超える点|最大 p′c (kPa)|
|---|---:|---:|---:|
|初期釣合い|0|0|200|
|せん断|0|0|200|
|開離|0|0|200|
|再接触|15|15|206.050|
|反転|60|60|220.451|
|再載荷|0|60|220.451|
|復帰|0|60|220.451|

全 9,072 組について対称行列の固有値から p′ と q を独立に求めた。最大絶対差は p′ が 1.14×10⁻¹³ kPa 未満、q が 2.14×10⁻¹³ kPa 未満。正規化前の降伏関数を M² p′c² で割った F の差は 7.70×10⁻¹⁶ 未満。各工程の最大 F はソルバーの記録と 10⁻¹² 以内で一致した。

別に出力した 2 領域の和が全領域の各セルと一致した。Edge のオフライン環境で全体と各領域を 1,280 px・375 px の幅で検査し、各工程の上位点、履歴、選択操作、ダウンロードした CSV 全 3 件の値を確認した。通常の応力経路の既存出力 8 件も再生成結果と一致した。これは保存した工程末と表示の対応の検査であり、材料の適用性や計算結果の設計上の安全性を保証しない。

## 再現

[入力の作り方](../../docs/STAGE_MCC.ja.md) の `$job` と Python を使う。出力先は新規に用意する。領域 1 と 2 が対象で、全点が全工程で有効なこの例用の照合スクリプト。

```powershell
$d = 'interim/2026-12-13-stage-mcc'
$out = 'runs/check-mcc'
& $python scripts/stage_stress.py $job "$out/all" --mcc
& $python scripts/stage_stress.py $job "$out/lower" --mcc --region 1
& $python scripts/stage_stress.py $job "$out/upper" --mcc --region 2
foreach ($name in 'all','lower','upper') {
    & $python scripts/stage_stress.py $job "$out/$name" --mcc --check
    if ($LASTEXITCODE) { throw $name }
}
& $python "$d/verify.py" $job $out
& $python -m unittest discover -s $d
& $python -m unittest discover -s interim/2026-12-13-stage-stress
```

ブラウザー検査には Playwright を読み込める環境を用意する。

```powershell
python "$d/browser_check.py" $out --browser 'C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe' --screens "$out/screens"
```

## PowerShell からの出力

`-StageMcc` に `-PrepareOnly`、`-StageReview:$false` または MCC がない地盤を指定した組み合わせは、施工側 3 通り・接触面側 2 通りを出力開始前に拒否した。CAD を使わない `-Example MccColumn -StageMcc` は 12 要素、12 点、3 工程を完走した。3 ファイルを直接指定した結果と全 CSV がバイト単位で一致した。MCC の初期荷重に上面の面集合 `top` が必要なため、同じ節点・要素に面集合が付いた `seepage-column-tet4-mesh.json` を使う。

[CLI の再検査](verify_cli.ps1)にはビルド済みの本体と CAD の環境を用意する。

```powershell
& "$d/verify_cli.ps1" -OutputDirectory 'runs/check-mcc-cli'
```

12 月 13 日 06:20 JST に SolidCraft から `Invoke-Joints.ps1 -Mcc -StageMcc -StageStress -JointReview` の一括出力を確認した。日本語と空白を含む出力先で接触面の表示を照合し、通常の応力経路と MCC の両方で再生成検査を通過した。MCC の全 9,072 行は、上記の既存ジョブから独立に書き出した CSV とバイト単位で一致した。小さな柱の例題と CAD の確認は別々に実行し、上記の再検査用コマンドに両方をまとめた。
