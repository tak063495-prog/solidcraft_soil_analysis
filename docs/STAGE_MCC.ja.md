# 修正 Cam Clay の降伏面と応力履歴

[操作できる例を開く](stage-mcc.html)　[応力経路と全応力の出力](STAGE_STRESS.ja.md)

保存した HTML をブラウザーで開く。最初に全工程で先行圧密圧力 p′c が最も大きくなった点と工程を選択する。左の図で橙の点を選ぶと工程を移動できる。同じ位置に重なる工程は表の工程名から選ぶ。

例は SolidCraft から作成した接触面付き 2 層地盤のうち、領域 1 の 648 積分点を表示する。積分点 60 では p′c が初期釣合いで 200 kPa、再接触後に約 205.21 kPa、反転後に約 220.45 kPa となった。再載荷と復帰では同じ p′c を保ったまま応力が降伏面の内側に移る。

## 自分の解析を表示する

既に `-StageReview` を出力したジョブを指定する。例のように CAD から接触面を含むモデルを準備する場合は [環境を用意](../README.md)し、次を実行する。出力先には未使用のディレクトリを選ぶ。

```powershell
.\scripts\Invoke-Joints.ps1 -Mcc -StageStress -JointReview -OutputDirectory 'runs/mcc-joint'
if ($LASTEXITCODE) { throw 'analysis' }
$job = 'runs/mcc-joint/analysis'
$python = '.\.venv\Scripts\python.exe'
& $python scripts/stage_stress.py $job 'runs/mcc-review' --mcc
if ($LASTEXITCODE) { throw 'export' }
& $python scripts/stage_stress.py $job 'runs/mcc-review' --mcc --check
```

`runs/mcc-review/index.html` を開く。領域を絞るには出力時に `--region 1` を追加する。検査時の `--check` は保存済みの領域を読み込む。既存のレビューと VTU を検査し、入力・出力のハッシュと再生成した内容を突き合わせる。施工計算のやり直しは不要。

## 図と表の読み方

- p′ は圧縮を正とする平均有効応力、q は偏差応力、M は材料の限界状態線の勾配。緑の曲線は選択した工程の q = M√(p′(p′c − p′))。p′c が変化した場合は前工程の面も破線で示す。点線は q = M p′。工程の途中で通った応力は含まない。
- 正規化降伏関数 F は [Rust の MCC 実装](../src/mcc.rs) と同じく (q / (M p′c))² + (p′ / p′c)(p′ / p′c − 1)。F が 10⁻⁸ を超える状態を拒否する。画面では |F| ≤ 10⁻⁸ を「降伏面付近」と表示する。載荷と除荷の区別や安全率の評価には使えない。
- 塑性体積ひずみは保存された塑性ひずみの法線 3 成分の和で圧縮正。画面は %、CSV は無次元のまま保存する。工程、積分点、要素、要素内の番号は 0 始まり。座標は m、応力と水圧は kPa。
- 変位型の施工解析で積分点 VTU がある場合に対応。地盤材料の名前に依存せず `mcc` の定義を使う。対象は選択領域内のいずれかの工程で修正 Cam Clay が有効な地盤の点。CSV の `active` はその工程で当該点が有効かつ MCC の場合のみ 1。無効または他のモデルの工程は値を空欄にする。構造体を除く。
- 工程末の履歴に加え、先行圧密圧力、|F|、塑性体積ひずみで並べ替えた上位 7 点を選べる。CSV は表示対象全点と全工程の値を含む。`stress.csv` とダウンロードした `mcc.csv` は列と数値が等しく、小数表記が異なる場合がある。

[実ジョブの検査結果と再現手順](../interim/2026-12-13-stage-mcc/README.ja.md)
