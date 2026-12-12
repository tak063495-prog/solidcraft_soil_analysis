# 変位測線の検証

[測線の使い方](../../docs/STAGE_PROFILE.ja.md) ・ [掘削底の出力](../../docs/stage-profile-excavation.html) ・ [湿潤面の上側の出力](../../docs/stage-profile-wet.html) ・ [計算条件、照合記録とハッシュ](profiles.json)

## 2026 年 12 月 13 日の照合

CAD から解いた 2 ケースと同梱の 3 ケースで計 7 本の測線を調べた。位置は変形前、単位は m。各 40 等分で両端を含む 41 点。工程数は初期状態を含む。複数の測線は同じ解を使うため、照合した延べ 41 工程のうち、解析した工程は計 30 工程である。

|識別子|対象|始点 → 終点|領域|工程数|有効な測点数の合計|
|---|---|---|---:|---:|---:|
|lower|CAD 掘削底|(0, 5, 5) → (10, 5, 5)|1|4|164|
|upper|CAD 上層天端|(0, 5, 10) → (10, 5, 10)|全体|4|123|
|bottom|CAD 湿潤面下側|(0, 0.35, 0.5) → (1, 0.35, 0.5)|1|7|287|
|top|CAD 湿潤面上側|(0, 0.35, 0.5) → (1, 0.35, 0.5)|2|7|287|
|wet|WetCycle|(0, 0.5, 0.5) → (1, 0.5, 0.5)|2|7|287|
|seep|SeepageReset|(−0.1, 0.46, 1) → (1.1, 0.55, 1)|全体|9|297|
|diagonal|Column|(0, 0, 0) → (1, 1, 1)|全体|3|123|

1,681 行のうち、有効 1,568、掘削で無効 41、対象外 72。合計 14,112 成分の最大絶対差は 1.066×10⁻¹⁴ mm 未満だった。出力用コードは節点変位に形状関数を掛けている。[照合用コード](verify.py)は VTU で工程ごとの要素と所属領域を調べ、4 節点または 10 節点の値を通る 1 次または 2 次多項式を直接解いた。表示変位と工程増分は VTU から、全変位は結果 JSON の確定節点値から取得した。同じ解析結果の抽出法を比較しており、連続解の精度や実測との一致の検査は含まない。

- 湿潤の開離工程で (0.5, 0.35, 0.5) の表示 Z 変位は上側 11.610115 mm、下側 0.390870 mm だった。領域を選ばないと一意に決まらない。同じ座標の再接触では両方とも −0.015211 mm だった。
- 掘削後の底面で表示 Z は 18.47131 から 19.10186 mm。無効になった天端の 41 点は空欄だった。
- PowerShell からの生成と Python からの再生成で 21 ファイルのバイト列が一致した。分離面の曖昧な指定、既存出力先、CSV・HTML・測線設定・元の結果・元の断面図の変更を検出し、復元後の照合に成功した。
- Edge をオフラインで実行し、画面幅 375 と 1,280 px で選択と極値の操作を確認した。全 41 工程について 3 種の変位基準と 5 表示量を組み合わせ、615 条件で有効点の数、中央点の値または状態、比較差を調べた。ブラウザーから保存した CSV は 7 本とも表の数値と一致した。

## 再現

[CAD 実行手順](../2026-12-13-cad-workflow/README.ja.md)の `runs/direct` と `runs/cad wet` を用意する。次に 3 例を計算し、空の出力先を指定する。既存レビューを再利用するときはそのパスに合わせる。

```powershell
$py = '.\.venv\Scripts\python.exe'
$d = 'interim/2026-12-13-stage-profiles'
& $py -m unittest discover -s $d
foreach ($case in 'Column','WetCycle','SeepageReset') {
  .\scripts\Invoke-Stages.ps1 -Example $case -OutputDirectory "runs/examples/$case"
}
& $py "$d/verify_all.py" 'runs/direct' 'runs/cad wet' 'runs/examples' 'runs/profiles'
& $py "$d/verify_failures.py" 'runs/cad wet' 'runs/profiles'
```

追加のブラウザー検査には Playwright の Python モジュールとインストール済みの Edge を使う。指定する Python から Playwright をインポート可能にして実行する。

```powershell
$edge = 'C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe'
& $py "$d/browser_check.py" runs/profiles --browser $edge --screens runs/profiles/screens
```

保存したハッシュは今回使ったソルバーと元のジョブに対応する。再計算では環境や入力の記録も含めて変わり得る。新しい出力の数値照合はそのジョブの結果を使う。
