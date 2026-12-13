# C-02　接線力を 3 通りの積分点で解き直して滑りの方向を比較する

[局所的な力差の検査](DUFFY_FRONT.ja.md)で、積分点を増やしたときに固着と滑りが混じる領域だけを再評価しても、履歴の影響を見落とすことが分かった。接線力を深さ 6 で評価する 294,912 点の解を加える。既存の深さ 4、5 と同様に、初期のせん断力と滑りをゼロに戻し、全増分を順に解く。法線力は深さ 9 のまま、材料の分割幅と反復の打ち切り条件は変えない。

## 解と積分点を分ける

1. 最初に各解を求めた積分点で検証する。新しい解は独立な 3 次元の更新で元の 600 自由度の相対力残差、滑りの面積分、材料分割数と保存点の状態を照合する。法線だけ深さ 10 にした結果と、誤差分を加えた結果も区別する。
2. 3 通りの変位履歴を **同じ点** で再生する。共通の点は深さ 5 と 6 の 2 通り。各点での累積滑りベクトルを解の深さに応じて s₄、s₅、s₆ とし、a = s₄ − s₅ と b = s₅ − s₆ を計算する。各時刻での a の二乗ノルムの積分値が [従来の 2 水準の再生](TANGENT_PATH.ja.md)と完全に一致することを確認する。
3. 各点の重みを使って a と b の内積、各二乗ノルム、s₄ − s₆ の二乗ノルムを別々に積算する。展開した二乗ノルムとの整合性、内積の上限、面積分した滑りとの整合性を確認する。相対差の分母には同じ点での s₆ のノルムを使う。分母がゼロなら相対差を空欄にする。
4. 全 4,156 増分、観測 448 標本、7 工程別に、時刻ごとの積分を等しい重みで足す。方向余弦は内積の和を 2 つのノルムの積で割った値。負であれば、水準差が小さくなっても同じ方向に近づくとは言えない。点ごとに内積が負のときの重みの和も残す。ごく小さい差の符号は丸めの影響を受ける。最大値の記録では増分を 1 始まり、積分点を 0 始まりとする。

方向余弦とノルム比の底 2 の対数は観測値。有限個の点での照合結果から連続面全体の誤差を保証しない。全履歴の上界は引き続き未確定で、元の 0.1% 条件を維持する。

## 手順

[共通点の検査](TANGENT_PATH.ja.md)と同じ入力を使う。新しい出力を既存の保存先と混ぜない。途中で終了する場合は、実行中の出力先（下の例では `$sol`、`$audit`、`$out`）の直下に空の `stop` ファイルを置く。求解では 128 増分ごとに状態を保存し、停止時には端数も保存する。未完の解を 3 水準の比較に使わない。

~~~powershell
$c = 'interim/2026-12-12-contact-trace'
$sol = 'runs/new-duffy-6'
$audit = 'runs/new-audit-6'
$out = 'runs/new-triplet'
foreach ($side in 'plus','minus') {
    python "$c/pressure_balance.py" $first $second $sol $side --depth 9 --shear-depth 6
    if ($LASTEXITCODE -or (Test-Path "$sol/stop")) { throw 'balance' }
    python "$c/pressure_audit.py" $first $second $sol $audit $side --shear-depth 6
    if ($LASTEXITCODE) { throw 'replay' }
    python "$c/duffy_triplet.py" runs/new-pair $sol $out $side
    if ($LASTEXITCODE) { throw 'triplet' }
    python "$c/duffy_triplet.py" runs/new-pair $sol $out $side --check
    if ($LASTEXITCODE) { throw 'check' }
}
python "$c/pressure_report.py" runs/report-6 --depth 9 --shear-depth 6 --sources $sol $audit
python "$c/pressure_report.py" runs/report-6 --depth 9 --shear-depth 6 --sources $sol $audit --check
~~~

[各点での更新](duffy_triplet.rs.inc)　[データ照合と集計](duffy_triplet.py)　[開離・再接触と方向の単体試験](test_duffy_triplet.py)
