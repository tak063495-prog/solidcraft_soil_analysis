# Griffiths 斜面　通常の積と補償した積の両方で線形残差を減らす

[4,072/4,096 への試行で 3 回目に止まった線形求解](ROUNDING.ja.md)では、行列ベクトル積の丸めで残差比が許容値をまたいでいた。通常の判定を維持したまま、同じ右辺と接線行列に対してより残差の小さい解を探した。

## 線形方程式単独での確認

[1,501 反復時の候補](column-early.json)　[3,000 反復時の候補](column-third.json)

通常の行列ベクトル積で得た残差と、積と和の丸めを補償した残差について、二乗ノルムの和を減らす。列番号順とその逆順を交互に 4 回走査する。各列では補償した残差から計算した座標降下の候補、その前後の隣接する倍精度数、変更前の値とその前後を調べる。変更した列が作用する行だけを再計算する。各走査後には行列全体で両方の比を計算し、解ベクトルを別のプログラムで読み直して、整数演算による残差比とも照合する。

|元の候補|通常の残差比、走査前|通常の残差比、4 走査後|補償した残差比、4 走査後|
|---|---:|---:|---:|
|1,501 反復|1.6794 × 10⁻¹⁰|9.3175 × 10⁻¹¹|6.6680 × 10⁻¹¹|
|3,000 反復|1.6681 × 10⁻¹⁰|9.3157 × 10⁻¹¹|6.4552 × 10⁻¹¹|

両方で元の許容値 10⁻¹⁰ を満たす解が得られた。これは 1 つの線形方程式に限った試験であり、過去の棄却記録には変更を加えていない。

## 非線形増分の確認条件

12 月 14 日 03:45 JST に隔離ビルドで開始した。幅 4、2、1（いずれも 4,096 分率）をこの順で試し、最初の受理または 3 棄却で止める。各線形求解で 1,501 反復の候補が従来の判定を通過できない場合に限り、4 走査の補正を 1 回試す。追加の走査は GMRES の反復とは別の計算費用である。通常の残差比と補償した比がともに元の候補から減り、両方が 10⁻¹⁰ 以下の場合だけ補正を使う。満たさなければ補正を捨てて GMRES を継続する。

元の GMRES 上限 3,000、Newton 上限 35、相対力残差 10⁻⁸ を維持。メッシュ、材料、元の確定状態は [幅の比較](WIDER.ja.md) と同一。本体ソルバーの既定動作と保存ジョブは変更しない。

## 再現

`$path` は [候補解の取得先](ROUNDING.ja.md)、`$job` は元の再始動 500 の失敗ジョブ。出力先には未使用のパスを指定する。途中で止める場合は作業先の直下に空の `stop` を作成する。

~~~powershell
$l = 'interim/2026-12-13-slope-linear'
python "$l/column_relax.py" $path runs/coordinates-early runs/early.json --step 1501
python "$l/column_relax.py" $path runs/coordinates-early runs/early.json --step 1501 --check
python "$l/column_relax.py" $path runs/coordinates-last runs/last.json
python "$l/column_relax.py" $path runs/coordinates-last runs/last.json --check
$probe = 'runs/coordinates-trial'
python "$l/column_probe.py" $probe $job
~~~

## 増分試験で最初に補正した求解

[補正前後の照合](column-first/summary.json)で、最初の 6 件の進捗が元の計算と時間以外で一致した。幅 4 の第 3 求解は 1,501 反復と 4 走査で収束し、通常の残差比は 9.3174844 × 10⁻¹¹ となった。行列と右辺、補正前後の解の全成分、走査ごとの変更数は線形方程式単独の検査と一致した。Newton 反復 3 での相対力残差は 1.632 × 10⁻³。増分全体の受理はこの記録からは判断できない。

~~~powershell
python "$l/column_audit.py" $job $probe $case runs/coordinates-first --first
python "$l/column_audit.py" $job $probe $case runs/coordinates-first --first --check
~~~

`$case` は [準備済みの補償条件](../2026-12-12-griffiths-levels/COMPENSATED_R500.ja.md)。全試行の終了後に照合するときは、別の出力先を指定し、両方のコマンドから `--first` を外す。

## 開発版での線形求解の照合

[本体の CSR モジュールでの検査結果](native-polish.json)　[設定と判定](../../docs/GMRES_ILUT.ja.md)

本体では `coordinate_polish` を明示したときに、補償を有効にして初めて評価した候補に限って試す。この行列では 1,501 反復目だった。1,500 反復までの検査 663 件は元の打ち切り試験と一致した。補正後の 19,320 成分、通常の残差比、4 走査の変更数は増分試験と一致。整数による残差比の上限は 6.6680032 × 10⁻¹¹。行列は未知数の接続から作った CSR 形式のままで、転置側の係数値を別途読み取る。値の対称性は仮定しない。

[検査プログラム](check_polish.py) は本体の線形計算モジュールを複製して使う。上記の幅 4 の第 3 方程式の抽出先を `$third` とする。

~~~powershell
python "$l/check_polish.py" runs/polish-library $third runs/polish-library.json
python "$l/check_polish.py" runs/polish-library $third runs/polish-library.json --check
~~~
