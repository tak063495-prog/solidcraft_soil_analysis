# Griffiths 斜面を途中から再計算する

[断面と履歴を開く](accepted-gravity/index.html)　｜　[最初の予測変位を求めた試験](WHOLE_STEP.ja.md)　｜　[過去の検査](README.ja.md)

## 保存した範囲

4,800 要素の斜面で、元の計算は初期釣合いの進行率 4,068/4,096 から先に進まなかった。別の実行ファイルで直前の材料状態から再計算し、4,069 から 4,081 までの 13 増分を連続して採用・保存した。最後の力残差比は 6.78321×10⁻⁹、最大工学ひずみは 0.00958707。各増分の幅は 1/4,096、力残差比の上限は 1×10⁻⁸、ひずみの上限は 0.05 のまま。

これは初期釣合いの途中経過。全重力まで残り 15 増分ある。荷重保持時の検査や基準変位との差が 5% 以内かの判定はまだ行っていない。

1. [断面の HTML](accepted-gravity/index.html) をローカルのブラウザーで開く。通信やソルバーは不要。
2. 上のボタンで 4,068 と再開後の時点を切り替える。色の範囲を共通にすると局所的な変化を比較しやすい。
3. 断面の要素を選ぶと、同じ要素の履歴が分かる。CSV 保存で表示対象の全時点を出力できる。末尾の 3 列は応力から再計算した力残差比、変位から再計算した最大工学ひずみ、元ファイルの SHA-256。

## 元の停止と再開の区別

- 元の r500 の未完結果は採用 94 件、棄却 8 件で保存済み。最後の棄却で確定状態が変化していないこと、入力、親状態、元の実行ファイルの識別子を [Rust の入口](bridge.rs.inc) で照合した。その棄却も元の結果と別系列の先頭ログに残した。
- 再計算はその最後の試行の直前、採用 94 件、棄却 7 件から分岐した。停止したファイルを上書きせず、標準版の再開機能にも変更を加えていない。新たな保存結果は専用ビルドに結び付く。
- 4,069 には前回の予測値を使用。以後は直前の割線方向を起点に、各荷重で直交成分を補正し、残った方向の力が小さくなる予測を探索した。4,075 以降は探索初期の倍率を残差から推定する。倍率は予測変位にだけ掛ける。
- 通常の材料更新と採否判定には予測変位だけを渡した。各回の保存後に別プロセスで再読込し、4,069、4,070、4,079 については同じ親と予測から状態を再計算してハッシュの一致を確認した。
- [断面作成時の独立検査](bridge_balance.py) は乾燥斜面の十節点四面体に限定。129,600 積分点の保存応力から内力を組み立て、解放荷重を含む保存済み節点荷重との差を自由 19,320 成分で評価する。変位勾配から工学せん断ひずみを含む最大絶対値も計算する。許容差は保存した力残差比との絶対差 1×10⁻¹¹、最大ひずみとの絶対差 1×10⁻¹²。構成則そのものや基準解の正しさはこの検査の対象外。

## 再検査

リポジトリのルートで次を実行する。保存した入力予測、ログ、親子関係と HTML の照合には生の計算結果は不要。ブラウザー操作の検査には Playwright と Edge を使う。

~~~powershell
$l = 'interim/2026-12-13-slope-linear'
python -m unittest discover -s $l -p 'test_bridge.py'
python "$l/verify_bridge_view.py" "C:/Program Files (x86)/Microsoft/Edge/Application/msedge.exe"
~~~

元のジョブと専用ビルド、各保存結果が残っている作業場所では次の手順で照合できる。保存結果は 1 回あたり約 210 MB あるため、Git には圧縮した予測変位・ログと要約を収録した。これらだけでは次の計算を再開できない。

~~~powershell
$b = 'runs/water/weekly'
$lab = "$b/accepted-solver"
$root = "$b/accepted-gravity"
$map = "$b/step-directions"
python "$l/bridge_audit.py" $lab $root 4081 --check
$steps = 4069..4081
python "$l/bridge_view.py" $lab $root $map @steps --check
~~~

## 別の計算を立ち上げる場合

同じ r500 ジョブと[予測の検査用入力](NATIVE_PREDICTOR.ja.md)が必要。下の例では新しい出力先を使う。新しくビルドした実行ファイルのハッシュが違う場合は保存結果を混用しない。実行中に中止する場合は $lab 直下に stop という空ファイルを作る。確定済みの保存結果はそのまま残る。

~~~powershell
$job = "$b/xy2-h9-secant-recheck-r500"
$lab = 'runs/solver-new'
$root = 'runs/gravity-new'
python "$l/bridge_build.py" $job $lab
New-Item -ItemType Directory $root
python "$l/bridge_axes.py" "$b/force-native" "$b/force-pilot" "$b/force-curve" "$root/axes"
python "$l/bridge_step.py" $lab "$root/4069" 4069
python "$l/bridge_search.py" $lab $root 4070
python "$l/bridge_step.py" $lab "$root/verify-4070" 4070 --repeat "$root/4070" --previous "$root/4069"
python "$l/bridge_search.py" $lab $root 4071 --offsets .008 .02 .05 .1 .2
~~~

4,072～4,074 も同じ設定で 1 増分ずつ進め、4,075 からは --offsets の代わりに --adaptive を指定した。保存を確認してから次を起動する。別の計算の要約は bridge_audit.py の --archive で新しい場所に出力する。掲載した断面はこのページの保存系列専用。
