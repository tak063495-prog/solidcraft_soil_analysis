# SolidCraft → Rust 3D地盤FEM

## [検証ベータ 2.9 の使い方と判定範囲](docs/BETA_2_9.ja.md)

ローカルの `runs/SolidCraft-Beta-2-9.zip` を展開し、`index.html` から「斜面・C-02 の判定を見る」を開きます。実設計・施工判断には使用できません。

- **C-02 全工程**　73,728 積分点で正負各 4,156 増分の釣り合いを確認しました。増分 1,048 では、積分点を 18,432 → 73,728 → 294,912 と増やすと、隣り合う分割条件での最大変位差が 23.51 nm から 2.00 nm 未満に縮まりました。
- **C-02 連続面**　接触力の成分順と履歴の計算を見直し、増分 878 まで検算しました。増分 878 の相対力残差の上限は両方向とも 9.117 × 10⁻¹¹ 未満です。粗い P8 での増分 864 負方向の分布差は引き続き基準を超えます。
- **Griffiths 斜面**　元の 6,400 要素で F = 1.35 の経路 A の全区間を二分し、自重 98.623438% まで確認しました。到達した 55 番目の共通荷重で、元の経路との相対変位差は 7.76% です。

## [検証ベータ 2.8 の使い方と判定範囲](docs/BETA_2_8.ja.md)

ローカルの `runs/SolidCraft-Beta-2-8.zip` を展開し、`index.html` から「斜面・C-02 の判定を見る」を開きます。実設計・施工判断には使用できません。

- **C-02 全工程**　開口・再接触を含む正負各 4,156 増分で離散方程式の釣り合いを確認しました。法線力の積分を細分して、保存解との最大変位差を約 44.21 nm から 0.003675 nm 未満に縮めました。
- **C-02 連続面**　増分 864 ～ 877 の履歴誤差を再確認しました。増分 877 の補正候補は正負とも力残差の基準を満たしました。滑り分布と後続の履歴を接続した検算は増分 876 までです。
- **Griffiths 斜面**　元の 6,400 要素で F = 1.35 の経路 A の全区間を二分し、自重 98.583897% まで確認しました。元の経路と比較できた 54 時点の変位差を表示します。

## [検証ベータ 2.7 の使い方と判定範囲](docs/BETA_2_7.ja.md)

ローカルの `runs/SolidCraft-Beta-2-7.zip` を展開し、`index.html` から「斜面・C-02 の判定を見る」を開きます。実設計・施工判断には使用できません。

- **Griffiths 斜面**　元の 6,400 要素で F = 1.35 の荷重点を一つずつ追加し、新たに 23 経路で全自重に到達しました。A の 84 増分と B の 75 増分で終点の変位の相対差は 0.62643% です。全区間を二分した試行は 98.56775% までです。
- **C-02**　正負の連続面のつり合いを増分 876 まで確認しました。877 は履歴分だけです。負方向の増分 864 の差を要因別に表示し、滑りの可能性がある区画に計算を絞る試験も追加しました。

## [検証ベータ 2.6 の使い方と判定範囲](docs/BETA_2_6.ja.md)

ローカルの `runs/SolidCraft-Beta-2-6.zip` を展開し、`index.html` から「斜面・C-02 の判定を見る」を開きます。実設計・施工判断には使用できません。

- **Griffiths 斜面**　元の 6,400 要素で F = 1.35 を初めから固定し、2 経路がそれぞれ 68 増分で全自重に到達しました。661 地点の変位の相対差は 0.35780% です。刻みを二分したときの全自重での精度と安全率は未確定です。
- **C-02**　正負の連続面のつり合いを増分 875 まで確認しました。876 は履歴分だけを検算しました。増分 864 で滑りの差が大きい 251 区画を固定し、852 ～ 868 の変化を比較できます。

## [検証ベータ 2.5 の使い方と判定範囲](docs/BETA_2_5.ja.md)

ローカルの `runs/SolidCraft-Beta-2-5.zip` を展開し、`index.html` から「斜面・C-02 の判定を見る」を開きます。実設計・施工判断には使用できません。

- **Griffiths 斜面**　元の 6,400 要素で F = 1.345 固定の 82 増分が全自重に到達しました。F = 1.34 の経路 B は 80 増分と細分後の 185 増分で完走し、変位の相対差は 2.47712% です。F = 1.35 の最高到達率は 99.94818% です。
- **C-02**　正負の連続面のつり合いを増分 874 まで確認しました。875 は履歴分のみです。増分 864 の負方向で P8 の分布差が集中する箇所を、標準の d5 と同じ尺度で確認できます。

## [検証ベータ 2.4 の使い方と判定範囲](docs/BETA_2_4.ja.md)

ローカルの `runs/SolidCraft-Beta-2-4.zip` を展開し、`index.html` から「斜面・C-02 の判定を見る」を開きます。実設計・施工判断には使用できません。

- **Griffiths 斜面**　元の 6,400 要素で F = 1.34 を初めから固定した 84 増分と 80 増分の経路が全自重に到達しました。84 増分の細分経路は 99.50066%、F = 1.35 固定の最高到達率は 99.94818% です。追加の 12 経路をグラフと CSV で確認できます。
- **C-02**　連続面の釣り合いを正負とも増分 873 まで確認しました。874 は履歴分だけを検算しました。増分 864 の負方向 P8 には滑り分布の基準超過が残ります。

## [検証ベータ 2.3 の使い方と判定範囲](docs/BETA_2_3.ja.md)

`runs/SolidCraft-Beta-2-3.zip` を展開し、`index.html` で「斜面・C-02 の判定を見る」を開きます。施工例の入力と標準ソルバー 1.0.1 は 2.2 と共通です。実設計・施工判断には使用できません。

- **Griffiths 斜面**　元の 6,400 要素で F = 1.30 を初めから固定し、51 増分と全区間を二分した 102 増分の両方で全自重に到達しました。661 地点の変位の相対差は 1.19659% です。F = 1.35 固定での全自重の変位解析は未完了です。
- **C-02**　連続面の力の釣り合いを正負とも増分 872 まで確認しました。873 は履歴からの持ち越し分のみです。画面で 858〜872 の残差の内訳を確認し、CSV に保存できます。

## [検証ベータ 2.2 の使い方と判定範囲](docs/BETA_2_2.ja.md)

ローカルの `runs/SolidCraft-Beta-2-2.zip` を展開し、`index.html` を開きます。標準ソルバー 1.0.1 の 5 施工例・29 工程を維持し、塑性域での載荷・除荷・再載荷を理論式と照合する配布前試験を加えました。実設計・施工判断には使用できません。

- **Griffiths 斜面**　同じ全自重の状態から強度低減の全区間を細分し、元の 6,400 要素で F = 1.30 まで 4 水準の経路を照合できます。初めから F = 1.30、1.35 に固定した全自重の変位解析は引き続き未完了です。
- **C-02**　連続面の力の釣り合いは正負とも増分 871 まで確認しました。増分 858〜871 の整数補正計 16,800 成分を、リポジトリ内の小さな変位記録から再検査できます。

## [検証ベータ 2.1 の手順と追加検査](docs/BETA_2_1.ja.md)

標準の 5 施工例・29 工程はそのままに、配布前に 2 層地盤の沈下量・応力・反力を理論値と照合します。ローカルの `runs/SolidCraft-Beta-2-1.zip` を展開し、`index.html` から使います。実設計・施工判断には使用できません。

- **Griffiths 斜面**　元の 6,400 要素で、全自重を載せてから強度を下げる経路は F = 1.30、1.33、1.3375 で終盤の刻みを変えた 2 経路ずつを検算しました。初めから F = 1.30 と 1.35 に固定した全自重の変位解析は未完了です。
- **C-02**　正負両方向で連続面の力の釣り合いを増分 870 まで検算しました。871 は持ち越し分のみです。増分 830〜4,156 では、積分点を変えた 3 方式の変位と面を細分した別計算の変位を比較できます。

## [検証ベータ 2 を試す](docs/BETA_2.ja.md)

`SolidCraft-Beta-2.zip` を展開し、`index.html` の **斜面・C-02 の判定を見る** を選びます。1.0.1 の 5 施工例・29 工程と Windows の再計算機能を引き継いでいます。検証結果の閲覧と CSV 出力はオフラインで使えます。実設計や施工判断には使用できません。

- **Griffiths 斜面**　元の 6,400 要素で F = 1.00 と 1.20 は各 2 経路で全自重に到達しました。F = 1.30 と 1.35 の変位解析は未完了です。載荷刻みが異なる経路の停止点から破壊荷重は決めません。
- **C-02**　標準の d5 と参照 d6 の比較で、滑りのある正負各 3,327 増分は相対差 0.1% 以内。うち微小滑りの 66 項目は絶対差 1 nm 以内です。従来の P8 の超過と全工程の連続面検算は別に記録しています。

## 検証の経過

**[C-02 増分 869 までの連続面検算と Griffiths 斜面の原接続](interim/2026-12-17-continuation/README.ja.md)**　正負とも増分 868〜869 で履歴を含む相対力残差が 1 × 10⁻¹⁰ 未満でした。同区間の滑り比較は全項目で基準内です。864 の p8 負方向の分布差は基準を超えたままです。斜面は元の 6,400 要素、F = 1.35、3 点積分で自重 99.9454279% までの全 68 増分を検算しました。全荷重では未収束です。ローカルの `runs/SolidCraft-Continuation-1217/index.html` に比較表と載荷履歴があります。

**[C-02 増分 867 までの連続面検算と Griffiths 斜面の原接続](interim/2026-12-17-advance/README.ja.md)**　正負とも増分 865〜867 で履歴を含む相対力残差が 1 × 10⁻¹⁰ 未満でした。同区間の滑り比較は全項目で基準内です。864 の p8 負方向の分布差は基準を超えたままです。斜面は元の 6,400 要素、F = 1.35、3 点積分で自重 99.9386323% までの全 68 増分を検算しました。全荷重では未収束です。ローカルの `runs/SolidCraft-Advance-1217/index.html` に比較表と載荷履歴があります。

**[C-02 増分 864 までの連続面検算と Griffiths 斜面の原接続](interim/2026-12-16-extension/README.ja.md)**　C-02 は正負とも増分 864 まで、履歴を含む相対力残差の上限が 1 × 10⁻¹⁰ 未満でした。別検査の p8 負方向では 864 の滑り分布の差が 0.1% を超えました。斜面は元の 6,400 要素、F = 1.35、3 点積分で自重 99.9231127% までの全 68 増分を検算しました。全自重では未収束です。ローカルの `runs/SolidCraft-Extension-1216/index.html` で載荷履歴を確認できます。

**[前回の C-02 増分 861 までの連続面検算と Griffiths 斜面の元の要素接続](interim/2026-12-16-continued/README.ja.md)**　C-02 は正負とも増分 861 まで、履歴を含む相対力残差の上限が 1 × 10⁻¹⁰ 未満でした。862 は履歴分まで確認しました。Griffiths 斜面は元の 6,400 要素、F = 1.35、3 点積分のまま、自重 99.91618% までの全 70 増分を Python と Rust で検算しました。全自重では未収束です。ローカルでは `runs/SolidCraft-Continued-1216.zip` を展開して `index.html` を開きます。

**[前回の C-02 の連続面検算と Griffiths 斜面の変位比較](interim/2026-12-16-accuracy/README.ja.md)**　C-02 は増分 859 まで正負とも誤差上限を確認し、860〜4156 は数値検算で基準内です。斜面は F = 1.35 を固定して全自重まで載荷し、参照変位の相対 L² 差が内部節点を移した 6,400 要素で 7.12%、別形式の 800 要素で 3.66% まで縮まりました。元の要素接続は 99.0845% で停止しています。ローカルでは `runs/SolidCraft-Accuracy-1216.zip` を展開して `index.html` を開きます。

**[前回のC-02全区間の数値検算とGriffiths斜面の全荷重収束](interim/2026-12-16-completion/README.ja.md)**　C-02は増分858〜4156の正負両方向、計6,598件で相対力残差が基準内です。法線積分の誤差上限と接線2則の差を加えても最大4.603×10⁻¹¹未満でした。この時点での接線力の厳密な区間保証は857まででした。斜面は6,400要素の2種類の再分割で、F = 1.35を固定して全自重に到達しました。参照変位との差は10.91%と33.81%です。ローカルの `runs/SolidCraft-Completion-1216.zip` を展開し、`index.html` を開きます。

**[前回の検証用ベータ版と再計算の手順](interim/2026-12-16-refinement/README.ja.md)**　ローカルの `runs/SolidCraft-Refinement-1216.zip` を展開し、`index.html` を開きます。NC-01 は11条件で全44工程完了。上層撤去後、2,592要素と6,144要素との変位の相対 L² 差は0.0941%です。C-02 は正負両方向の全4,156増分を2種類の細分で再計算し、連続面での補正は857まで検算しました。Griffiths は静的なつり合いの限界を1.375以上1.398未満に絞りました。従来の要素接続で6,400要素、F = 1.35 を固定した変位計算は全自重まで未到達です。

**[NC-01の局所沈下・C-02の滑り・Griffithsの変位比較](interim/2026-12-16-convergence/README.ja.md)**　NC-01の一定外圧試験は追加12計算で全工程が完了しました。全撤去後、1,536要素と2,592要素の変位の相対L²差は0.4058%です。[192要素の入力メッシュ](examples/nc-cell-t192-mesh.json)を追加しました。C-02は補正経路の増分856まで、Griffithsは平面ひずみの5条件で全自重まで確認しました。ローカルの `runs/SolidCraft-Convergence-1216.zip` を展開し、`index.html` で確認できます。

**[NC-01 の局所変位と Griffiths 斜面の検算](interim/2026-12-16-priorities/README.ja.md)**　NC-01 の一定外圧試験は追加11計算で全工程が完了しました。全撤去後の変位分布の相対差は96→768要素で1.7909%、768→2,592要素で0.5041%です。ローカルの `runs/SolidCraft-Precision-1216.zip` を展開し、`index.html` で工程別に比較できます。[96要素のメッシュ](examples/nc-cell-t96-inward-mesh.json)・[地盤](examples/ground-nc-cell.json)・[工程](examples/stages-nc-cell-inward.json)を追加しました。Griffiths の理想断面で静的な釣り合いの成立を F = 1.374、不成立を F = 1.402 で確認しました。破壊時の安全率は未確定です。

**[C-02 の補正経路を増分855まで検査](interim/2026-12-12-contact-trace/CONTINUATION.ja.md#増分855の補正と残差)**　補正後の相対力残差の上限は正負とも 9.531×10⁻¹¹ 未満でした。元の保存変位は基準超過です。856は正負の誤差の引き継ぎまで確認しました。

**[NC-01 の一定外圧試験](interim/2026-12-16-nc-cell/README.ja.md)**　底面を全面固定し、側面の変位を自由にして、上層撤去で露出する面にも100 kPaの外圧を維持しました。18条件で全工程が収束しました。推奨の96要素と768要素で全撤去後の変位分布の差は1.959%です。ローカルの `runs/SolidCraft-NC01-Cell.zip` を展開し、`index.html` で沈下分布を確認できます。`Run.cmd` の「7」が推奨条件です。旧条件と撤去面を開放した比較例は未収束です。

**[C-01 の開離量75%で全判定に合格した入力](interim/2026-12-16-nc-branch/C01.ja.md)**　3水準で全体22項目、工程別154項目に合格し、反力と累積塑性散逸の水準差が8組すべて縮小しました。[N256 の入力](examples/stages-c01-recontact-n256.json) と、ローカルの `runs/SolidCraft-C01-1216.zip` に再計算用の3水準を用意しました。

**[NC-01 の工程診断と10条件の検証](interim/2026-12-16-nc-branch/README.ja.md)**　元の96要素・底面9点固定では27・64・125点積分のいずれも全撤去未達です。64点の場合は変位予測を使って従来の停止位置から1増分進みました。底面全体・下層側面を支持した別条件では6件で全撤去を確認しました。ローカルの `runs/SolidCraft-NC01-1216.zip` を展開し、`Run.cmd` の「1」で小さい全工程例、「P」で元の入力を点検できます。

**[NC-01 の停止原因と全撤去の対照試験](interim/2026-12-15-nc-mechanism/README.ja.md)**　元の底面9点固定では撤去率約56.48445%で釣り合い経路が折り返し、全撤去は未達です。底面25点と下層側面を支えた比較ケースでは2通りの刻みで全工程が収束しました。検証用 ZIP は `runs/SolidCraft-NC01-1215.zip` です。

**[NC-01・C-01・C-02・Griffiths の前回の精度検証](interim/2026-12-15-paths/README.ja.md)**　再接触の9計算、滑りの増分853、斜面の661地点の奥行き全体を検査しました。前回の検証用 ZIP は `runs/SolidCraft-Accuracy-1215.zip` です。

**[地盤解析 1.0.1 の精度改善と検証範囲](docs/ACCURACY_1_0_1.ja.md)**　施工例 02 の粘土の計算を改善しました。載荷圧 20 条件で、細かい刻みで計算した地表平均沈下量との最大差は 1.142% から 0.00413% に縮小しました。NC-01 は保存した 2 試行の材料点まで確認しました。全工程の収束は未確認です。設計や施工判断には使えません。

**[地盤解析 1.0 の使い方](docs/RELEASE_1_0.ja.md)**　Windows で `SolidCraft.exe` を開き、施工例の載荷圧を指定するか、手元の `mesh.json`・`ground.json`・`stages.json` を使って解析できます。結果はグラフ、工程表、CSV で確認できます。5 例・29 工程の閲覧には `index.html` を使います。設計や施工判断には使えません。

**[地盤解析 ベータ版 1 の使い方](docs/BETA_1.ja.md)**　展開した `index.html` から、5 例・全 29 工程をオフラインで試せます。Windows では `SolidCraft.exe` の **標準 5 例をまとめて照合** で再計算し、`summary.html` で結果を一覧できます。01・02 は各 20 種類の載荷圧も選べます。動作確認用で、実設計や施工判断には使えません。

**[地盤解析の試用版 1.26 を使う](docs/TRIAL_1_26.ja.md)**　展開先の `index.html` から、5 つの施工例と初期状態を含む全 29 工程をオフラインで試せます。**5 例の比較ガイドを始める** で、除荷後の沈下、再接触、計算の刻み、静水圧に戻した後の変化を比べられます。**最初から** と **次へ** で順に進めます。各工程をブックマークしたり、全 29 行の工程表を一括保存したりできます。

**[受理までの試行と反復を比べる](docs/TRIAL_1_25.ja.md#受理までの試行と反復を比べる)**　同じ位置から始まる試行を 554 組にまとめました。施工例 04 の再載荷で、4 回の刻み直しを経て受理するまでの区間幅、誤差、積分点の変化、反復回数を追えます。

**[04 の摩擦状態の変化位置を調べる](docs/TRIAL_1_24.ja.md#摩擦状態の変化位置を調べる)**　刻み直した試行のうち変化位置を記録した 507 件を、接触面の 32 点と工程の進捗から絞り込めます。選んだ試行の再試行先と、工程終了時の積分点を確認できます。

**[試行と刻み直しを調べる](docs/TRIAL_1_23.ja.md#試行と刻み直しを調べる)**　全 5 例の 1,070 回の試行から、受理した区間と棄却後の再試行先を確認できます。施工例 03 と 04 の工程別比較や CSV 保存もできます。

**[変形による体積変化を比べる](docs/TRIAL_1_22.ja.md#変形による体積変化を比べる)**　全体、上下層、各要素で、変形後の形状から求めた増減と微小ひずみ近似の差を確認できます。工程ごとの履歴を CSV に保存できます。

**[要素のひずみを比べる](docs/TRIAL_1_21.ja.md#要素のひずみを比べる)**　5 例の各工程で 12 個の四面体の伸び縮みやせん断を確認できます。要素を選んで位置と履歴を調べ、変形図で節点の動きを確認できます。

**[結果を 1 枚にまとめる](docs/TRIAL_1_20.ja.md#工程別の結果表)**　基準から最も動いた節点の変形図へ移動できます。工程ごとの変位、接触圧、相対力残差の推移は印刷・PDF 保存と CSV 出力に対応しています。[Griffiths 斜面の奥行き方向のばらつき](docs/TRIAL_1_20.ja.md#奥行き方向のばらつき)も地図で確認できます。

[01・02 で載荷圧を変えて沈下を比べる](docs/TRIAL.ja.md#載荷圧を変えて沈下を比べる)ほか、03 と 04 の同じ工程を比較できます。Windows x64 では `SolidCraft.exe` で基本 5 例と圧力別 40 条件を再計算して照合できます。[試用版をビルドする手順](docs/TRIAL_1_25.ja.md#作成と検査)

[接触面の積分点を比べる](docs/TRIAL_1_19.ja.md#接触面の積分点を比べる)　03〜05 の接触圧、水圧、開離、累積塑性滑りを比べられます。状態の変化を面積率で調べ、該当する位置の履歴をたどれます。

[接触面の相対変位を読む](docs/TRIAL_1_18.ja.md#接触面の相対変位を読む)　03〜05 の接触面で上下の節点 9 組の動きと履歴を確認できます。03 と 04 では同じ工程と節点を選び、それぞれの変位と差を CSV に保存できます。

[深さごとの沈下を比べる](docs/TRIAL_1_17.ja.md#深さごとの沈下を比べる)　01 と 02 の計 40 条件から 2 条件を選び、地表、層境界、底面の沈下と各層の短縮を調べられます。平均と四隅の値、除荷での戻り量を CSV に保存できます。

[同じ節点の動きを追う](docs/TRIAL_1_16.ja.md#同じ節点の動きを追う)　2 工程の変形図を重ね、節点を選んで全工程の変位を確認できます。接触面では上下を切り替えて動きを比較できます。全節点の変位差と、選んだ節点の履歴を CSV で保存できます。

[入力条件とメッシュを確認する](docs/TRIAL_1_15.ja.md#入力条件とメッシュを確認する)　上面の指定変位や載荷圧を工程ごとに確認できます。変形前のメッシュを回転して節点を選び、地盤の材料や接続する要素を調べ、座標を集合別に CSV で保存できます。

[同じ施工例の 2 工程を比べる](docs/TRIAL_1_13.ja.md#同じ施工例の-2-工程を比べる)　基準と比較先を選ぶと、変位や接触圧がどれだけ変わったかを確認できます。比較表を CSV で保存し、ブックマークから同じ 2 工程を開けます。

[点 351 の接線を確かめる](docs/TRIAL_1_12.ja.md#点-351-の接線を確かめる)　保存した接線を応力の差分から照査し、試行、分割数、ひずみの方向別に 36 成分を比較できます。

[停止した試行の材料点を比べる](docs/TRIAL_1_11.ja.md#停止した試行の材料点を比べる)　NC-01 の 2 試行で、点 351 だけを細分するとほかの 59 点で接線の差が 0.1% を超えました。全点で分割数を選ぶと各 1,296 点で 0.1% 以内になりました。比較先は元の分割数の 256 倍です。全体解析の停止は未解決です。

[接触の検証を見る](docs/TRIAL_1_14.ja.md#接触の検証を見る)　18 画面で開離・再接触の刻み方や滑りの広がりを比べられます。[C-02 の全工程の比較](interim/2026-12-12-contact-trace/contact-travel/history-rules.html)では接線力の積分点を増やした d4 と d5 の保存変位で、d6 に対する滑り場の差が正負とも全 3,327 件で 0.1% 以内でした。従来の P8 は[初期せん断](interim/2026-12-12-contact-trace/contact-travel/onset.html)の正側 7 件、負側 10 件で基準超過です。[接触面の力と変位](interim/2026-12-12-contact-trace/contact-travel/face-balance.html)では、固着と全面開離の 1,874 件で d4〜d6 の相対力残差がすべて 10⁻¹⁰ 未満でした。試用版 1.25 の[滑り始めの力と変位補正](docs/TRIAL_1_24.ja.md#滑り始めの力と変位補正)では d6 の増分 830〜849 の保存変位で正負 40 件が基準を超え、別途補正した変位では全 40 件が基準を下回りました。[後続の検査](interim/2026-12-12-contact-trace/CONTINUATION.ja.md)も記録しています。全履歴の再平衡と空間離散化の誤差は未確認です。

[接触の追加検査](docs/TRIAL.ja.md#接触の追加検査を見る)　試用版 1.7 の接触メニューから [逆載荷と再載荷](interim/2026-12-12-contact-trace/contact-travel/reversal.html) と [再載荷の拡大図](interim/2026-12-12-contact-trace/contact-travel/reload.html) を開けます。保存変位での比較では、逆載荷の正負各 1,024 増分で滑り場の相対差が 0.1% 以内と確認できました。

試用版 1.6 では [再接触後の 32 点比較](interim/2026-12-13-c01-substeps/recontact-points.html)、[滑り始めの判定](interim/2026-12-12-contact-trace/contact-travel/shear.html)、[開離後の判定](interim/2026-12-12-contact-trace/contact-travel/reclosure.html) を追加しました。[操作例と検査の限界](docs/PROGRESS_2026-12-13.ja.md#12-月-14-日の追加検査)

[Griffiths 斜面の奥行き差をたどる](docs/TRIAL.ja.md#斜面の奥行き差をたどる)　4,800 要素の検証結果も一覧から開けます。全重力での相対 L² 誤差は最大 2.003% でした。奥行き方向の最大差は 1.754% で、1% 基準は未達です。斜面は閲覧・CSV 保存用です。

[全幅 2 層の結果を開く](interim/2026-12-12-griffiths-levels/full-results.html)　試用版 1.8 では 9,600 要素を独立に解いた結果も確認できます。全重力と保持後に相対 L² 誤差の最大 2.4170%、最大変位誤差 5.9622%、奥行き最大差 0.9426% で、変位の 3 目標を満たしました。空間収束と安全率は未確認です。[検査条件と全幅 1 層との差](interim/2026-12-13-slope-linear/FINE_FULL.ja.md)

[半幅を反転した 2 層の診断](interim/2026-12-12-griffiths-levels/fine-section.html)と[全幅 1 層との比較](interim/2026-12-12-griffiths-levels/fine-compare.html)も引き続き開けます。半幅を反転した場合の奥行き最大差は 0.9428% でした。[1,600 区画の検査方法](interim/2026-12-12-griffiths-levels/FINE_ENVELOPE.ja.md)

開発中の検証例もオフラインで開けます。[斜面の 14 断面](interim/2026-12-13-slope-section/live-stop/index.html)と[同じ荷重での 2 経路の差](interim/2026-12-13-slope-section/same-4068.html)は、初期釣合いの 99.3164% で停止した時点までの結果です。[接触面の力の釣り合い](interim/2026-12-12-contact-trace/pressure-balance.html)では、工程を選んで法線力の積分条件を比べられます。

接触面の追加検査では、[部分開離を含む 6 経路の比較](interim/2026-12-13-c01-substeps/opening-matrix.html)で反力と散逸の変化を、[全 4,156 増分のグラフ](interim/2026-12-12-contact-trace/contact-travel/history.html)と[全面開離時の地図](interim/2026-12-12-contact-trace/contact-travel/index.html)で滑りの差の上限を確認できます。[保存変位を固定した連続面での検査](interim/2026-12-12-contact-trace/SLIP_HISTORY.ja.md)では、全履歴をまとめた滑り場の相対差の上限は正負とも 0.052% 未満です。変位そのものの精度は未確認です。

[斜面の 1 増分で ILUT の高速化を検証](interim/2026-12-13-slope-linear/README.ja.md)しました。変更前後の全反復履歴、既定の ILU(0) との時間・作業領域の比較を掲載しています。

開発版では [GMRES の再始動時に ILU(0) から ILUT に切り替える設定](docs/GMRES_ILUT.ja.md)を追加しました。[斜面の断面で同じ要素を 5 荷重にわたって比較する方法](interim/2026-12-12-griffiths-levels/RECHECK_R500.ja.md#5-荷重の断面で同じ要素を追う)も確認できます。

[施工解析の進捗を確認する](docs/STAGE_PROGRESS.ja.md)と、計算中でも直近の受理点、試行中の目標、自動保存の位置を見比べられます。[4,800 要素の斜面での表示例](docs/stage-progress-slope.html)では棄却直後の刻みの変更と反復履歴を確認できます。

[2026 年 12 月 13 日の開発結果と残課題](docs/PROGRESS_2026-12-13.ja.md)に、施工例の動かし方、数値検証の結果、未達の精度基準と再試験の手順をまとめました。

### 施工結果を 1 つの HTML で開く

実行済みの施工ジョブは、`.\scripts\Invoke-Stages.ps1 -CompletedJob runs/my-job -StageReport` で再計算を省いて検証・レポート化できます。[途中保存、再開、完了後の取り込み](docs/STAGE_PROGRESS.ja.md#完了したジョブから施工レポートを作る)

[掘削の施工レポート](docs/stage-report-excavation.html)では、工程を選んで断面図、応力経路、2 本の測線、試行履歴を確認できます。PowerShell 7 で `.\scripts\Invoke-Stages.ps1 -Example SeepageReset -StageReport -StageStress` を実行すると、同梱の浸透流の例で `report.html` を作成します。[既存のジョブから作る手順と検査方法](docs/STAGE_REPORT.ja.md)

### CAD を起動せずに施工解析を試す

環境の準備後、PowerShell 7 で `.\scripts\Invoke-Stages.ps1 -Example WetCycle` を実行し、表示された `index.html` を開いてください。湿潤接触面の 7 工程を計算し、力の釣合いと VTU を照合してから、工程表・断面図・接触面・試行履歴をまとめて確認できます。[環境の準備、ほかの例、自分のメッシュでの実行手順](docs/STAGE_EXAMPLES.ja.md)

### 施工解析の結果をブラウザーで確認

[修正 Cam Clay の降伏面と応力経路](docs/stage-mcc.html)では、接触面の再接触とせん断の反転に伴う先行圧密圧力の変化を、積分点ごとに追えます。[自分の解析からの出力方法](docs/STAGE_MCC.ja.md)

[浸透流と静水圧の切り替え](docs/stage-stress-water.html)と[上層掘削](docs/stage-stress-excavation.html)の例では、地盤の積分点を選び、有効応力と全応力の経路を比較できます。自分の解析には [`-StageStress`](docs/STAGE_STRESS.ja.md) を指定してください。

[掘削底の沈下と隆起](docs/stage-profile-excavation.html)や[湿潤接触面の上側の変位](docs/stage-profile-wet.html)を工程別に比較できます。グラフの点を選ぶとその位置の履歴が分かります。[自分の測線を指定して全工程の CSV と図を作る手順](docs/STAGE_PROFILE.ja.md)

[斜面の断面図](docs/stage-section-slope.html)では、任意の断面で変位や有効応力を確認できます。[掘削と接触面の部分再設置](docs/stage-section-rebirth.html)では、同じ位置の工程ごとの値をCSVに保存できます。手元の解析でも `scripts/Invoke-Stages.ps1` に `-StageSection` を加えると、検査後に図を作成できます。[使い方と制限](docs/STAGE_SECTION.ja.md)

[斜面解析の停止例](docs/stage-cutback.html)では、初期釣合い中に起きた8回の棄却と残差を試行ごとに確認できます。[湿潤接触面の施工ジョブ](docs/stage-job.html)では、試行を選んで Newton 反復ごとの残差を追えます。[自分の結果・途中保存・ジョブから診断を作る手順](docs/STAGE_DIAGNOSTICS.ja.md)も用意しました。

[解析済みの湿潤接触面サンプル](docs/joint-review-cycle.html)を保存して開くと、7工程の接触圧・水圧・開閉・滑りの分布と各点の履歴をオフラインで確認できます。[部分再設置のサンプル](docs/joint-review-rebirth.html)では、同じ接触面のうち半分だけを再設置したときの世代と履歴を確認できます。[自分の施工解析から出力する手順](docs/JOINT_REVIEW.ja.md)も用意しました。

[接触面の求積比較](interim/2026-12-13-tri6-contact/wet.html)では、同じ湿潤柱の11通りの解析結果を工程別に比較できます。最終工程で滑りの差が広がる理由を[全28増分の再生と再接触位置の検査](interim/2026-12-13-tri6-contact/README.ja.md)で調べました。

[接触面の積分点の配置を変更する手順](docs/JOINT_QUADRATURE.ja.md)では、CADを使わずに[浸透流と繰返しせん断の例](interim/2026-12-13-tri6-contact/combined.html)を再現できます。静水圧に戻したときに全点が固着しても、[積分点の間で滑りが生じる例](interim/2026-12-13-tri6-contact/RESET.ja.md)があります。

### 2026-12-12〜13　地盤と接触面の検証

[工程終端の補正](interim/2026-12-13-stage-endpoints/README.ja.md)で、荷重の反転後も指定された端点をそのまま使うようにしました。[接触則の計算](interim/2026-12-13-joint-kernel/README.ja.md)では試行ごとの履歴の複製を減らし、最終点が開いていれば接線をゼロとして返します。旧版と28,800回の材料点更新で全状態と2種類の接線を照合しました。

[湿潤接触の22場の収束比較](interim/2026-12-13-c01-substeps/review.html)では、変位と塑性滑りなどを工程別に確認できます。[局所分割を32に揃えた結果](interim/2026-12-13-c01-substeps/README.ja.md)は両経路とも11場の合格にとどまったため、既定の分割条件は維持しました。

[全体と局所を同時に細分した追加試験](interim/2026-12-13-c01-substeps/REFINEMENT.ja.md)では両経路とも20場が合格し、塑性滑りと累積塑性滑りは未達でした。最細水準の解は上記と共通であり、比較の結果は細分の仕方に依存します。

[再接触する試行の幅をさらに制限した10件](interim/2026-12-13-c01-substeps/CLOSURE.ja.md)でも、合格した場は増えませんでした。滑りの水準差は小さくなりましたが、差の向きが反転するため本体への適用は見送りました。

[再接触時刻の片側推定と同時細分を組み合わせた隔離試験](interim/2026-12-13-c01-substeps/ROOT.ja.md)では、2経路とも7工程の全域で22場が合格しました。工程別には初期釣合いの間隙比と元経路の復帰時の塑性散逸が未達です。通常のソルバーの設定は維持しています。

[更新後のソースでの再計算](interim/2026-12-13-c01-substeps/CURRENT.ja.md)と[開離量を20%減らした追加経路](interim/2026-12-13-c01-substeps/TRANSFER.ja.md)でも、片側推定を含む隔離版は3経路とも全域の22場に合格しました。追加経路の開離・再接触・反転を個別に見ると、塑性滑りと累積塑性滑りは未達です。

[推定方法と距離条件を個別に比較した結果](interim/2026-12-13-c01-substeps/FACTORS.ja.md)、開離量を20%減らした経路では、閉合位置の片側推定だけを導入すると全域で20場、端点からの距離条件だけを変更すると22場が合格しました。距離条件だけの変更でも、開離工程の滑りと初期釣合いの間隙比は未達です。

[施工ジョブで再接触の片側推定を試す手順](interim/2026-12-13-c01-substeps/OPT_IN.ja.md)も用意しました。例題で基本分割数を16にしたとき、細分した6件との塑性滑りの最大成分差は13 μm超から0.24 μm未満になり、試行数は748回から951回に増えました。専用の実験版でのみ有効にできます。

[Griffiths斜面の新しい面内第1水準](interim/2026-12-12-griffiths-levels/README.ja.md)は1,200要素で全重力に到達し、3断面の相対L2誤差の最大値は約15.58%でした。5%の基準は未達です。第2水準の4,800要素は元の設定で初期釣合い中に停止しました。

[Mohr–Coulomb 材料の接線計算](interim/2026-12-12-mc-tangent/README.ja.md)で、同じ確定状態から始まる13本の積分に共通の処理をまとめました。64,800回の材料点試験で更新結果と接線の全成分が一致し、処理時間の中央値は従来の約54%でした。施工解析6条件でも計測時間と実行ファイルの識別子を除いて結果が一致しました。速度の数値は材料点試験に限ります。

[静水圧の部分水没積分](interim/2026-12-12-hydrostatic-layers/README.ja.md)で、薄い水層の仕事が負になる問題と水平移動による誤差を修正しました。

[湿潤接触面の次数比較](interim/2026-12-12-contact-order/README.ja.md)では、12要素・変位P4・N512の7工程を4水準で再計算しました。接触面の積分をQ10からQ16にすると、正負の参照に対する滑り場の差は最大0.101101%から0.031718%に下がり、符号付き面積分も含めて0.1%以内に入りました。[連続面の誤差上界](interim/2026-12-12-contact-trace/README.ja.md)の全4,156増分での保証は未達です。

[正負の参照面を各10,640点に細分した再解析](interim/2026-12-12-contact-refinement/README.ja.md)でも、Q16の差は滑り場で最大0.033291%未満、面積分で0.016918%未満でした。Q10は参照の細かさで合否が変わるため、以前の不合格を維持しました。

[中間の次数の再解析](interim/2026-12-13-contact-orders/README.ja.md)では、接触面242点のQ11も各42,560点まで再細分した計6参照に対し、両指標で0.1%以内に入りました。Q12では面積分の差が再び0.1%を超えました。Q11を試すには下のコマンドで出力先を変え、`--order 11` を付けます。

[接触面の三角形の頂点順序を変えた再解析](interim/2026-12-13-contact-orientation/README.ja.md)では、Q12の合否が頂点順序で変わりました。`--rule symmetric` で、3通りの配置を同時に使う対称な接触積分を試せます。能動点は3倍になります。

同じ比較のQ16を実行するには、リポジトリ直下でPythonの検証用依存関係を準備し、新しい出力先を指定します。Windows以外では実行ファイル名から `.exe` を外してください。

```powershell
cargo build --release --locked --bin soil-fem-3d
python tools/run_wet_joint_quadrature.py target/release/soil-fem-3d.exe runs/contact-q16 --all-references
```

ほかの検証結果と未達項目は[摩擦滑りの予測と再接触](interim/2026-12-12-slip-forecast/README.ja.md)、[Griffiths斜面の再求解と5%比較](interim/2026-12-12-griffiths-levels/README.ja.md)、[MCC材料点の線探索](interim/2026-12-12-mcc-point-trace/README.ja.md)にまとめています。

2026-11-08追補：再検索でGriffithsの元661節点変位をinterim内の5コピーに発見し、固定版の元アーカイブと全点完全一致を確認しました。実データから既存4ケースを再集計し、中央面15.582／15.886／15.593／15.672％の不合格と連続側の判定不能を維持しました。以前の「データが無い」という記述は本追補で訂正します。参照条件F=1.3500000000000003の別系列準備・比較器・試験を追加しましたが、新しい1200／4800／19200 Tet10の実求解と5％達成は未完了です。一般3D空間収束とP6は未完了のままです。[データ出典・測定・ユーザーPC手順](docs/GRIFFITHS_2D_COMPARISON.ja.md)。

**2026-10-30追補：SRM探索・仮想仕事による離散釣合い排除・受理増分の保存/復旧を本体ソース657版（MCC停止回帰2件を追加）へ取り込みました。同一の数値ソースはRust347件・Python219件に合格しました。本体の実ビルド・MCC全5工程の履歴一致・SRM保存/復旧・全32400積分点の出力一致・Python219件と、新しいMCC停止の通常Rust回帰2件が合格しました。数値実装が一致する隔離版の全347 Rust試験を対応付け、合計349件の本体全試験の再実行は別途確認します。斜面の独立上端はF=1.45、元の2D変位誤差5％基準・一般収束・全35項目のP6完成は未達です。** [SRM手順](docs/SRM_SEARCH_JOBS.ja.md)

**2026-10-30追補：SRM途中再開候補653はRust338/Python219が合格。停止境界の施工制御修正候補656を、実MCCの変位型/混合型・計4保存点で検証し、停止時の全バイトと再開後の全履歴ビットが一致しました。656の全Rust347件、本体採用・一般収束・全P6は別途受入を継続します。** [検証範囲・修正前の不具合・残件](interim/2026-10-30-SRM-restart-and-MCC-stop-history/README.ja.md)

**2026-10-30追補：乾燥MCの履歴再生SRM探索と、分布拘束の仮想仕事上端を隔離候補で検証しました。645版はRust320/Python219、650版はRust332/Python219が合格。実斜面1200要素・全32400積分点でF=2の離散MC釣合い排除を独立確認しました。正確なFs・2D変位5％基準・一般3D収束・P6全体は未達です。** [証拠・失敗・残件](interim/2026-10-30-dry-SRM-search-and-slope-work-bound/README.ja.md)

**2026-10-30追補：非同期表示候補のUI1,908試験が合格しました（別6件は無視）。斜面の材料積分幅を半減しても変位差15.6724％で元5％基準は未達です。限定条件の独立平均応力判定を隔離版へ追加し、Rust309件・Python219件と実CLIを検証しました。一般SRM/Fs_req、Native全体CI/実GPU、空間収束とP6全体は継続中です。** [検証範囲・失敗記録・残件](interim/2026-10-30-async-UI-and-independent-SRM-bound/README.ja.md)

**2026-10-30追補：公開635版のWindows CIでRust300件・Python219件と全9依存を検証しました。斜面2,400要素と載荷増分変更も全数値監査に合格しましたが、2D変位差約15.6〜15.9％は5％基準に未達です。壁を固定した34,350要素の入力・保存ジョブを準備し、全求解/監査/空間比較とP6全体は継続中です。** [CI・原基準の未達・次の入力](interim/2026-10-30-Root635-CI-and-refinement-controls/README.ja.md)

**2026-10-30追補：本体635版を正式採用し全219件のPython試験が合格しました。14,909要素の公開API/実3D画面と全数値監査、8,061要素の監査改善を確認しました。斜面の塑性履歴再開は全Run一致ですが、独立2D解との変位差約15.6％は5％基準に未達です。細分化と増分感度を検証中で、P6全体は未完了です。** [検証・未達・残作業](interim/2026-10-30-Root635-full-audits-slope-reference/README.ja.md)

**2026-10-30追補：14,909要素・全5工程の全有効積分点とVTUの表示データ照合が合格しました。実検証レポートの配置先の不一致も修正し、公開APIと3D画面の受入を続けています。空間収束・一般10万要素・P6全体は未完了です。** [検証記録](interim/2026-10-30-native-owned-source4/README.ja.md)

**2026-10-30追補：容量対応Nativeの通常全体CIが合格しました。夜間専用反例とChrome省略は保持し、Edgeの簡易オフライン試験を別に確認しました。所有解析が新しい積分点形式を拒否する問題を修正し、同一公開経路の7ケースと関連14試験を検証しました。修正版の通常全体CI・実MCC所有解析・実大容量GPU・P6全体は継続中です。** [検証・修正ソース・残件](interim/2026-10-30-native-owned-source4/README.ja.md)

**2026-10-30追補：検証環境のオフライン構築候補635ファイル版が、固定9依存・配置先汚染/改変拒否・全219試験に合格しました。82,944要素の降雨は3,600/7,200秒からの再開で全109フレームの非計測値が連続計算と一致。固定壁の空間差は1.4634→1.5278％で減らず、収束は未達です。周辺3領域の16,088要素入力を準備し、正式採用・実大容量GUI・一般10万要素とP6全体は継続中です。** [検証範囲・候補ソース・残件](interim/2026-10-30-offline-setup-and-rain-restarts/README.ja.md)

**2026-10-30追補：14,909要素の全5工程で力学・履歴・VTUと、初期K0・pc・間隙比・荷重・切戻しの独立監査が合格しました。固定壁の粗密比較と新しい大容量Native表示は継続中です。局所降雨の細分化は元の29基準を通過し、実ZIPから別配置・固定依存環境で全比較値を再現しました。力学との連成、細分化降雨の新規保存再開、一般空間収束とP6全体は未完了です。** [検証記録・再検証データと残件](interim/2026-10-30-rain-refinement-and-finer14909/README.ja.md)

**2026-10-30追補：大容量履歴の分割読込を含む633ソース候補を固定し、ハッシュを照合した9パッケージによる新規オフライン環境で218試験が合格しました。8,061要素の全工程・全有効積分点VTU比較も合格。14,909要素は計算・VTU出力まで完了し、全体監査・表示・粗密比較は継続中です。正式採用とP6全体は未完了です。** [固定ソース・新規環境・検証と残件](interim/2026-10-30-blocked-source633/README.ja.md)

**2026-10-30追補：8,061要素・21万7,647積分点の新形式を、変更後のSolidCraft実画面で読み込み、掘削の施工増分・中央断面・山留め壁の3D曲げ表示を確認しました。画面の生値は検証済み公開APIと一致し、実データ複製による4種類の改変も拒否しました。Native全体CI・14,909要素比較・正式配布・全P6は継続中です。** [画面確認・改変拒否・残件](interim/2026-10-30-native-source-point-GUI/README.ja.md)

**2026-10-30：目標に向けて再開し、大容量MCCの新参照形式をNative表示へ接続しました。8,061要素・全5段階の表示パケット45.3 MBと元結果1.459 GBを結び付け、全生値の外部VTU照合と公開APIの代表525項目を確認しました。Python208件・Native関連39件が合格。新形式の実画面・通常全体CI・14,909要素の全工程と比較・P6全体は未完了です。** [ソース・実データ検証・残件](interim/2026-10-30-native-source-point-view/README.ja.md)

[施工後MCの材料継続・中断/再開CLI](docs/MC_EPOCH_JOBS.ja.md)は、完成した未低減施工Runから独立に開始します。対象は乾燥・全MCで、既施工の荷重・境界・活動領域を固定します。

**途中成果物です。P0〜P6全体は未完了です。** 本体611ソースの外部ワーカーへ定期保存を接続し、元結果だけ1 GiBまで読める表示処理と、完了時の内部進捗更新を取り込みました。Rust全ソースは272件合格版と一致し、Python全167件、実CADの通常／定期保存の5工程・表示監査・既存物理8群との一致を確認しています。以下の162件などは前段階の履歴です。Native64の総合CI・release実画面と、異常終了後のNative GUI復旧は別の残件です。

 本体611ソースへ確定増分の定期保存・復旧CLIを追加しました。Rust272件・Python162件とfmt/clippy/buildが合格した候補から取り込み、本体の新ビルドでも実CAD274要素・全5工程の通常／定期保存の物理8群が、候補と従来610結果に完全一致しました。[CLI手順と検証範囲](docs/SOLIDCRAFT_JOBS.ja.md)を参照してください。外部ワーカーへの接続は別候補で検証中です。以下の610版のCIと構造容量の検証も履歴として保持します。本体の新ビルドによる従来設定の274要素・全5工程も、検証済み候補と全8群の物理履歴が完全一致しました。[7ae8873のWindows CI40743226376](https://github.com/tak063495-prog/solidcraft_soil_analysis/actions/runs/40743226376)も合格し、artifact12843340189のZIP SHA・全610ソース・269/162件・固定依存を照合済みです。後続の大容量Native表示改修は別に受入を進めます。


構造系の[明示的容量・記憶域制御](docs/STRUCTURAL_STORAGE.ja.md)を本体へ取り込みました。省略時の500節点上限と計算経路は保持し、指定時は事前に行列記憶域を検査し、全非局所結合を保持してキャッシュを制限します。実SolidCraftの2,807 Tet10・75,789 GP・662構造節点・1,264板は全5工程、7,506撤去GPの履歴凍結、3棄却復元と独立の力・面積積分を通過しました。掘削6.25％からの協調再開も連続計算と全8群が完全一致しました。底面の平均掘削増分隆起は6.825508 mm、周辺地表の増分は−0.028887 mmです。累積変位はそれぞれ+0.727111/−16.770905 mmで、空間収束の認定とは区別します。

公開した9ケースのアーカイブから、奥行き8 m・1,265要素を空白を含む新しいフォルダーで全再計算し、全8群の物理履歴と独立の力・材料状態の監査を確認しました。初回監査の工程ファイル併置不足は失敗記録を残して修正し、数値結果を再計算・書換えしていません。新規PC受入は未完です。

大きい2,807要素結果は535,711,781 bytesで、既存Nativeの256 MiB読込上限で拒否されました。分離した改修試作では原本全体のハッシュを検査しながら必要な工程を保持し、実データの全5工程・直前変位・全GP・解析条件が全読込と一致しました。表示用出力と全5工程のVTU照合も合格しましたが、改修Nativeの全体CI・実GPU表示は未受入です。新しいNative表示の完成とは扱いません。[入力・検証記録](interim/2026-10-29-structural-storage/README.ja.md)に範囲を保存します。

SolidCraftのコンパクトな壁面宣言から、二層・二材料・局所掘削の274/945 Tet10と128/320板を生成します。元の節点集合を保持し、生成した接続だけを、従来と同じ1e-8 m以内で一意に決まる座標結合にしました。945要素では263集合が91集合となり、Nativeの256集合上限を変えずに表示できます。粗密双方で変更前後の全物理8群が完全一致しました。

新しい945要素ジョブで掘削6.25％からの保存・再開と、同一の未解析入力による連続計算が全履歴で一致しました。全25515初期GP、1755撤去GPの履歴、棄却時の復元、節点・板の生値を照合し、公式GPUの底面隆起・壁曲げ・12 m²壁/18 m²地盤断面、CAD失効/Undo、所有アプリ終了を確認しました。保存設計は別CLIでも11 STEPを含む14入力が一致しています。この実画面受入は600版で実施し、607版までの変更が読み取り専用診断と試験の追加であることを照合しました。現在の610版は構造容量の計算経路を追加しており、前述の別の検証に対応します。Nativeの同じ62ファイル版の総合CIは6327件合格・失敗0件です。無視58件と、Chrome未検出によるWebオフライン試験の省略を別記しています。

同一PCの別フォルダー・新しい仮想環境へ固定wheelをオフライン導入した600ソース版も、全5工程と表示監査が合格し、全8群の物理履歴が一致しました。945要素の施工増分1/16→1/32→1/64による掘削増分の体積L2差は0.001752→0.000424％です。平均底面隆起は5.414266→5.414212→5.414200 mmでした。1324要素も1/16→1/32で掘削増分の体積L2差0.002211％、平均底面隆起5.980343→5.980256 mmを確認しました。1324側の1/64は未確認です。945→1324の空間差の二乗積分は、底面直下24 m³のLower11に96.4165％集中しました。MCC連続体接線・主応力の後処理と22件の回帰試験を加え、実際の載荷分枝・離散FEMの安定性や空間収束の認定と区別します。

**空間収束は未達です。** 274→945要素の掘削増分の全体積変位L2差は18.1664％、945→1324は12.7877％、1324→2262は9.9690％でした。平均底面隆起は5.312085→5.414266→5.980343→6.411661 mmで、平均値の近さだけでは認定しません。2262要素も全5工程・全61074初期GP・4968撤去GPの履歴凍結・3棄却復元と力の監査を通過しています。有限幅274要素モデル自体は独立100/200分割の全5工程・材料履歴・壁部材・掘削解放力と、Rust増分1/16→1/32の誤差半減の原基準を通過しました。同一離散モデルの合格と、未達の空間収束を区別します。

有限幅モデルの独立参照に対する細側の全工程最大差は、変位0.005332％、応力0.001776％、pc0.000274％、間隙比0.0000477％、塑性ひずみ0.029483％です。力と曲げ、並進と回転、設置基準を単位別に分けた追加照合も合格し、部材の最大相対差は0.025891％、独立100→200分割の部材差は6.52e-11以下でした。判定閾値は変更していません。再計算用に元の独立コード246本・依存固定表2本・未解析入力4本と未キャッシュ対照を保存し、空白を含む別フォルダーで253ファイルのハッシュ・固定依存・2つのRustジョブ準備を確認しました。この再配布経路の全再計算と、新規PC受入は未完です。

全体積を重み付けした追加検査では、当初1/16→1/32の壁設置の微小増分が誤差半減条件に届かず、未達記録を保存しました。通常の残差設定のまま1/32→1/64へ細分化した別計算は、全5工程の総変位・工程増分・応力・pc・間隙比・塑性ひずみの精度と誤差半減を通過し、微小増分の最大差は0.008386→0.001807％でした。単位別の部材比較も合格しています。残差だけを厳しくした1/16→1/32は未達が残り、許容値の緩和や元の失敗の置換はしていません。

面積平均の独立照合では、1/64の掘削増分は底面+5.312095361 mm（独立+5.312096621）、周辺地表−0.032562184 mm（独立−0.032561620）でした。累積表示はそれぞれ−0.774714917/−17.247559292 mmです。面積・重心・二次多項式の理論積分と精度基準は通過しましたが、追加した累積底面平均の単調半減条件は未達として保持します。1/32の各工程誤差が符号付き和で約208倍相殺され、累積誤差が偶然小さくなることを別記録で確認しました。全場の誤差と、相殺を含む一つの平均値の非単調性を区別します。

![空間差と底面直下への集中](interim/2026-10-28-mcc-verification/figures/mesh-diagnostics.png)

[同一メッシュの独立比較・微小増分と累積平均の検証図](interim/2026-10-28-finite-pit-independent/figures/finite-pit-independent.png)

[追加検証記録](interim/2026-10-28-mcc-verification/README.ja.md)、[入力モデル](interim/2026-10-27-compact-pit/README.ja.md)、[検証の詳細](docs/PROGRESS_20261027.ja.md)、[P6残件](docs/P6_STATUS.ja.md)、[MCC接線・主応力診断](docs/MCC_ACOUSTIC.ja.md)を参照してください。

SolidCraftで作成・編集した3Dソリッドを解析へ渡すための開発環境です。**多層地盤のK0/OCR/pc/e初期化、一般形状の初期応力読込と非線形重力平衡、MCC/MC・独自IDHの全体非線形Tet4/Tet10解析、局所掘削、指定水位工程、定常飽和浸透と不飽和水理から力学へのONE_WAY受渡し、CSR疎求解、保存再開を実装**しています。力学は小ひずみ・静的です。P6全体は未完了で、硬化モデルの現地同定と適用拡張、板の一般収束/不飽和湿潤JOINT、無応力MCC誕生、有限幅過渡降雨/SRM、SolidCraft画面内統合等の残りを[P6受入要件一覧](docs/P6_STATUS.ja.md)で管理します。

## 混合形式MCCの開発検証

底面無荷重の5工程もSolidCraft上で計算し、中断・再開の全履歴一致と独立比較済みケースへの対応、公式Viewerの変位・壁曲げ・断面表示を確認しました。底面隆起と周辺の累積沈下を区別して記録しています。[検証結果と残件](docs/PROGRESS_20261027.ja.md)。

選択式の[二次精度MCC中点積分](docs/MCC_MIDPOINT.ja.md)を全体FEMへ接続しました。GP体積/P1体積の圧密・除荷の理論解、実CAD壁8工程の独立全場・部材・保持力比較、掘削/除荷/壁撤去途中の別プロセス再開を検証しました。`settings.mcc_integration: "midpoint"` で指定し、既定の後退Euler方式も保持します。材料刻みと全体施工刻みを別々に細分化し、同じメッシュ上の検証と空間収束を区別します。

ボディ属性からMCCの[一次初期応力場](docs/MCC_AFFINE_SEED.ja.md)を与え、実SolidCraftの局所掘削途中の保存・別ワーカー再開から、公式GPUの地盤変位・板曲げ・断面表示まで限定検証しました。掘削底面を無荷重にした対照でも、粗密の全出力監査と保存再開が合格しています。元の壁ケースに残る底面面圧と、無荷重の底面を区別します。[実CAD壁の入力と結果](docs/CAD_MCC_WALL.ja.md)。独立参照のRK4と、研究用の二次材料積分は別の実行版として記録し、未達の精度基準を保持します。

後続のP1体積方式は、実CADの初期平衡・載除荷・局所掘削について固定メッシュの全場精度基準を満たしました。一般地形の空間収束に向け、[独立疎行列参照と細分化メッシュ](docs/MCC_SPARSE_REFERENCE.ja.md)を追加し、密行列参照との非線形経路の一致を確認しています。

ほぼ非圧縮時のロッキング対策として、Tet10変位・材料別P1平均有効応力・積分点体積ひずみの3場混合を、乾燥MCCの初期平衡・載除荷・掘削・切戻し・保存再開へ接続しています。一次圧力と材料履歴を分けたVTU/CSV出力も検証しました。後続でGP/P1体積MCCに梁・板と設置/撤去履歴を接続し、小さい二層地盤で独立全場比較を限定検証しました。一般地形の検証は継続中で、混合MCCの水理/JOINTとの未接続の組合せは拒否します。[方式・実行例・現在の検証結果](docs/MCC_MIXED.ja.md)。

## 不飽和水理と局所掘削

固定域のONE_WAYに、SolidCraftの掘削ボディによる水理領域変更を接続しました。残存水頭・貯留量と面トレースを保持し、撤去水量を別に累積します。応力解放中は物理時計を進めず、その後の時間刻みで新しい掘削面からの浸透を解きます。[入力・実行・検証範囲](docs/ONE_WAY_CONSTRUCTION.ja.md)。初期非有効地盤、時刻0の掘削、湿潤MCの無応力BIRTH、材料変更時の水頭/水量移送も追加しました。[施工履歴と実行ラッパー](docs/ONE_WAY_LIFECYCLE.ja.md)。総合受入は`pwsh -NoProfile -File scripts/Test-OneWayLifecycle.ps1`で取り直します。Richardsと湿潤JOINTの接続・湛水等は継続作業です。

施工履歴固定版の[総合受入](docs/LOCAL_RESULTS.ja.md#施工履歴の再開)は197 Rust試験、新施工33地点・従来施工28地点・固定域29地点・水理8地点の別プロセス再開、既存6ケース完全一致が合格。[追加の実CAD再開・理論解・独立増分FEMの結果](docs/ONE_WAY_LIFECYCLE.ja.md#限定受入結果)と[施工履歴固定版のソース照合](docs/LOCAL_RESULTS.ja.md#施工履歴の再開)も保存する。

## SolidCraft画面内連携の開発状況

新しいネイティブSolidCraftで、解析属性の保存/再読込・改名/Undo、実GUIからのSTEP出力、実形状→Rust MCC局所掘削→VTU/表示データ照合を[限定検証](docs/SOLIDCRAFT_NATIVE_VERIFICATION.ja.md)しました。[実GUI](docs/LOCAL_RESULTS.ja.md#cad形状)／[実入力からの3D結果図](docs/LOCAL_RESULTS.ja.md#cad形状)。小さい数値の表示を修正し、UI3試験・clippy・書式・WASMと実画面を確認しました。[外部ジョブの起動/状態/停止](docs/SOLIDCRAFT_JOBS.ja.md)も限定検証済みです。nativeジョブ操作・結果UIとP5/P6全体は未完です。

## 静水圧・定常浸透と湿潤JOINT

有効接触ばねと物理水圧荷重を分け、SOIL・CONTINUOUS・PRESCRIBEDを施工FEMへ接続しました。定常浸透では水頭だけを共有し、接触変位は分離します。部分DEATHの面荷重・水圧と履歴を保存します。[入力・実行・検証ゲート](docs/JOINT_WATER.ja.md)。総合受入は`pwsh -NoProfile -File scripts/Test-JointWater.ps1`で実行します。 [今回の総合受入](docs/LOCAL_RESULTS.ja.md#湿潤接触面)は全206 Rust試験、湿潤15ケース・34地点再開と既存結果の完全一致が合格しました。[実CADの3D図](docs/LOCAL_RESULTS.ja.md#湿潤接触面)と[独立弾性変位比較](docs/LOCAL_RESULTS.ja.md#湿潤接触面)、[当該固定版のソース照合](docs/LOCAL_RESULTS.ja.md#湿潤接触面)も保存しています。

C-01 の `joint_system.global_step_control.path_error.semismooth_contact = true` では、開口から法線ギャップが厳密にゼロとなるときに閉側の片側接線を使います。試行せん断力の勾配を Coulomb 上限の勾配で制限し、摩擦係数ゼロでは法線剛性だけを使います。未指定または `false` は従来の中心差分接線です。[再現試験と検証記録](interim/2026-11-24-issue-44/README.ja.md)

## 不飽和水理と地盤変形

```powershell
target\release\soil-fem-3d.exe solve-one-way examples\seepage-column-tet10-mesh.json examples\ground-one-way-mcc.json examples\one-way-mcc.json runs\my-one-way.json
.venv\Scripts\python.exe tools\export_one_way.py examples\seepage-column-tet10-mesh.json runs\my-one-way.json runs\my-one-way-vtu --solver target\release\soil-fem-3d.exe
pwsh -NoProfile -File scripts\Test-OneWay.ps1
```

物理水圧u、有効間隙応力χu、水重量、外水圧を分け、固定領域のMC/MCCへ物理時刻ごとに渡すONE_WAYを実装しました。初期水理条件に対する力学平衡を作り、水理・力学の両方が合格したときだけ確定します。片方が失敗した場合は両状態を戻して時間刻みを切り戻します。初回受入では全174件、連携計算29地点の別プロセス再開、既存6ケース完全一致、実CAD斜面、独立3D弾性計算と独立FV＋弾性柱理論の細分化比較が合格しました。[入力方針・実行・検証範囲](docs/ONE_WAY.ja.md)／[3D変位と独立比較の図](docs/LOCAL_RESULTS.ja.md#水理と力学)。乾燥かさ重量と固定水理間隙率を明示するモデルです。水理領域の撤去は上記の別コントローラへ接続し、Richards湿潤JOINT・湛水等は継続作業です。

## 不飽和水理・雨の休止と再開

```powershell
target\release\soil-fem-3d.exe solve-richards examples\seepage-column-tet10-mesh.json examples\richards-rain-pause.json runs\my-richards.json
```

3D混合RT0による保水・相対透水、保存形Richards時間積分、気相候補面の切替、無湛水降雨、切戻しと保存再開の基盤を追加しました。現行版の全174件、従来の水理8地点再開、独立1D有限体積法との時空間比較と既存6ケース完全一致を確認しました。全幅/中央給水の均質立方体も独立3D有限体積法と比較し、3方向細分化で水頭・流量差が減少しました。[定常3D比較・実行手順](docs/RICHARDS_DAM.ja.md)／[3D結果図](docs/LOCAL_RESULTS.ja.md#不飽和浸透流)。力学接続は上記の固定領域ONE_WAYで限定検証し、実CAD掘削排水の領域変更・有限幅降雨前線・湛水等は残っています。[水理の操作と定式化](docs/RICHARDS.ja.md)。

## 定常浸透から局所掘削へ

```powershell
pwsh -NoProfile -File scripts\Invoke-LocalExcavation.ps1 -GroundFile examples\ground-seepage-local-mcc.json -StageFile examples\stages-seepage-local.json -MeshSizeM 4
pwsh -NoProfile -File scripts\Test-Seepage.ps1
```

層別の3×3透水係数から水頭とDarcy流束を求め、積分点の間隙水圧をMC/MCCの全体Newtonへ渡します。掘削後の残存領域の再計算、水域別の境界・水収支検査、元の方程式に対する残差補正、圧力場の切戻し・保存再開を実装しました。151件のRust試験、20地点の別プロセス再開、既存6ケースの完全一致、実SolidCraft形状での独立3D弾性照合が合格しました。外水位は水頭境界と別に指定します。自由水面・降雨から力学への受渡しは継続作業です。[定式化・操作・受入範囲](docs/DARCY.ja.md)／[水頭・流束・沈下隆起の断面図](docs/LOCAL_RESULTS.ja.md#定常浸透流)。

## 工程水位と水中掘削

```powershell
pwsh -NoProfile -File scripts\Invoke-LocalExcavation.ps1 -GroundFile examples\ground-water-local.json -StageFile examples\stages-water-local-mcc.json -MeshSizeM 4
pwsh -NoProfile -File scripts\Test-Water.ps1
```

指定した水平水位に合わせて間隙水圧と外水圧を更新し、有効応力と変位を解き直します。曲面Tri6の部分水没積分、MCCの塑性履歴と水位の切戻し、MC/MCC/IDHで計26地点の別プロセス再開、実CADの箱形・円柱形の独立3D照合を限定検証しました。自由水面を未知量として求める浸透解析は後続です。[操作・定式化・検証記録](docs/HYDROSTATIC.ja.md)／[水位と3D変位の図](docs/LOCAL_RESULTS.ja.md#水位と変位)。

## 圧縮・せん断硬化と除荷再載荷

```powershell
pwsh -NoProfile -File scripts\Invoke-LocalExcavation.ps1 -GroundFile examples\ground-hardening-local.json -StageFile examples\stages-hardening-local.json -MeshSizeM 4
pwsh -NoProfile -File scripts\Test-Hardening.ps1
```

MCCとは別の不変量二重硬化モデルIDHを追加しました。cap圧という圧縮履歴に依存する除荷剛性、独立したせん断・圧縮硬化、間隙比を扱います。HS/PH/CYSoilと同一ではありません。独立材料点・排水三軸・塑性柱FEM、実SolidCraftの局所掘削、11地点の別プロセス再開で限定検証しました。MCCの箱形・円柱形の既存結果も完全一致しています。[定式化・操作・検証範囲](docs/HARDENING.ja.md)／[3D結果図](docs/LOCAL_RESULTS.ja.md#硬化モデル)。

## 斜面の初期平衡から施工へ

```powershell
.\scripts\Invoke-Stages.ps1 -Design examples\geostatic-slope.json -GroundFile examples\ground-geostatic-mcc-slope.json -StageFile examples\stages-geostatic-slope.json -ElementOrder 2 -MeshSizeM 4
.\scripts\Invoke-GeostaticSlopePit.ps1
.\scripts\Test-Geostatic.ps1
```

指定した初期応力と履歴から自重・外力・拘束に対する平衡を求め、形成した塑性履歴を施工へ引き継ぎます。初期化の変位と施工の沈下/隆起を別々に記録します。積分点入力、斜面の掘削、適用範囲は[初期平衡仕様](docs/GEOSTATIC.ja.md)／[検証記録](docs/GEOSTATIC_VERIFICATION.ja.md)を参照してください。

## 3D梁・切梁を地盤へ接続する

混合MCCのGP体積/P1投影体積にも梁・板を接続しました。二層K0地盤の塑性硬化・除荷・上層掘削と部材設置/撤去を独立3D解と比較し、数値刻み細分化で最大変位差は約0.350％から0.088％未満へ減少しました。16地点の別プロセス再開と生値出力も照合しています。[定式化・証拠・残件](docs/MCC_STRUCTURES.ja.md)。実CADの塑性山留めと一般空間収束、native部材表示は継続作業です。

```powershell
.\scripts\Invoke-Stages.ps1 -Design examples\geostatic-slope.json -GroundFile examples\ground-beam-slope.json -StageFile examples\stages-beam-slope.json -ElementOrder 2 -MeshSizeM 4
.\scripts\Test-Beams.ps1
```

線形Euler–Bernoulli/Timoshenko梁の軸伸び・曲げ・ねじり、自由節点、局所軸、端部解放、自重・初期軸力、設置/撤去をMCC/MC地盤へ接続しました。独立した全回転保持の3D解と比較し、梁と地盤を合わせた力・モーメント、切戻し・保存再開を検査します。[梁の操作・適用範囲](docs/BEAMS.ja.md)／[検証記録](docs/BEAMS_VERIFICATION.ja.md)。引張専用アンカーは下記へ追加しました。平板CST/DKTの膜・曲げ・節点回転を地盤と梁へ接続し、独立3Dの弾性対照・施工・5地点再開・生値出力を限定検証しました。[平板の入力・検証範囲](docs/PLATES.ja.md)を参照してください。[SolidCraft外壁面の粗密・感度対照](docs/CAD_PLATE_WALL.ja.md)も追加しました。山留め掘削・共有節点間の整合・一般収束・専用表示は未完です。乾燥した履歴JOINTは下記へ接続しました。

## 有限断面の3D単杭を地盤へ接続する

有限断面の単杭については、別に [SolidCraftの完全付着・弾性対照例](docs/SOLID_PILE.ja.md) を追加した。1 m角・長さ6 mの杭と地盤を共有面で結び、436/819/2279要素の全場を独立3D疎計算と照合し、3地点の保存再開を確認した。空間収束、杭先端/周面の分担、塑性・すべり、杭列への換算は残る。`scripts/Invoke-SolidPile.ps1` で再現する。

## 引張専用アンカーの緊張・定着・弛緩

```powershell
.\scripts\Invoke-Stages.ps1 -Design examples\geostatic-slope.json -GroundFile examples\ground-beam-slope.json -StageFile examples\stages-anchor-slope.json -ElementOrder 2 -MeshSizeM 4
.\scripts\Test-Anchors.ps1
```

自由長と分割した完全付着長、力制御による緊張→平衡→ロックオフ、弛緩/再緊張をMCC/MCへ接続しました。Tet4/Tet10内部への埋込みで地盤へ荷重を渡し、独立した張弛組合せの列挙解と比較します。付着すべり・引抜き耐力は対象外です。[操作・適用範囲](docs/ANCHORS.ja.md)／[検証記録](docs/ANCHORS_VERIFICATION.ja.md)。

## 乾燥JOINTの開閉・残留すべり

```powershell
pwsh -NoProfile -File scripts\Invoke-Joints.ps1
pwsh -NoProfile -File scripts\Invoke-Joints.ps1 -Mcc
pwsh -NoProfile -File scripts\Test-Joints.ps1
pwsh -NoProfile -File scripts\Test-FreeContact.ps1
```

SolidCraftの共形メッシュから指定した全共有面の変位節点を分離し、Tri3/Tri6の法線・接線2方向の履歴をMC/MCCへ接続します。開口中の移動と塑性すべり、摩擦散逸と数値散逸を分けます。片側掘削の接触力解放も対象です。明示拘束と接触を合わせた剛体モードを検査し、接触圧ゼロ・摩擦限界の支持消失を判定します。全6方向が自由な上部土塊の無応力接触からの初期化、載除荷・撤去を7条件と20地点の別プロセス再開で検証しました。Richards湿潤接触・部分亀裂先端・再BIRTHは残項目です。[JOINTの操作・適用範囲](docs/JOINTS.ja.md)／[支持判定](docs/JOINT_SUPPORT.ja.md)／[自由土塊の初期化と検証](docs/FREE_CONTACT.ja.md)。

## 盛土と材料変更

```powershell
.\scripts\Invoke-Stages.ps1 -Design examples\construction-fill.json -GroundFile examples\ground-construction-fill.json -StageFile examples\stages-construction-fill.json -ElementOrder 2 -MeshSizeM 4
.\scripts\Test-Construction.ps1
```

乾燥MC材料の無応力誕生、履歴継承/明示置換を選ぶ材料変更、密度変更、撤去後の再盛土を扱います。MCCの既存地盤へMC盛土を載せることもできます。[施工機能の仕様](docs/CONSTRUCTION.ja.md)／[検証記録](docs/CONSTRUCTION_VERIFICATION.ja.md)。

表示だけのRESET、明示した材料状態へのRESET/再平衡、MC強度係数ごとの独立した全施工再生も追加しました。`scripts/Test-ResetReplay.ps1`で検証できます。再生はSRMの基盤で、Fsや安定/崩壊の判定はまだ行いません。[RESET・再生仕様](docs/RESET_REPLAY.ja.md)／[検証記録](docs/RESET_REPLAY_VERIFICATION.ja.md)。

## 3D Mohr–Coulombを使う

```powershell
.\scripts\Invoke-LocalExcavation.ps1 -GroundFile examples\ground-mc-local.json -StageFile examples\stages-mc-local.json -MeshSizeM 4
.\scripts\Test-MohrCoulomb.ps1
```

φとψを分けたMC、明示する引張カットオフ、DAVIS比較を追加しました。MCCとMCは各材料の別の履歴を保存します。解析用exeも実行フォルダに固定します。[MCの仕様・操作](docs/MOHR_COULOMB.ja.md)／[検証記録](docs/MC_VERIFICATION.ja.md)。

## 曲面Tet10と一般境界条件

局所掘削スクリプトは既定で10節点四面体を生成し、曲面の中間節点、27/64/125点の体積積分、全積分点のMCC履歴を解析・保存再開へ渡します。任意方向拘束、強制変位、節点荷重、面トラクション・面圧も弾性解析とMCC施工解析に接続しています。

```powershell
.\scripts\Invoke-LocalExcavation.ps1 -MeshSizeM 4
.\scripts\Invoke-LocalExcavation.ps1 -Design examples\local-excavation-cylinder.json -MeshSizeM 4
.\scripts\Test-Tet10AndBoundary.ps1
```

仕様・入力例・適用範囲は[Tet10と境界条件](docs/TET10_BOUNDARY.ja.md)、実測結果は[追加検証記録](docs/TET10_VERIFICATION.ja.md)を参照してください。3D変位のVTUと積分点の生の履歴を別々に保存します。

## 疎求解・施工途中の保存再開

局所掘削スクリプトの既定値は`stages-local-sparse.json`です。CSRへ直接組み立て、非対称GMRES＋ILU(0)で解き、元行列の真残差を検査します。既存の密LUは小モデルの比較用として残しています。実行例と保存再開のコマンドは[疎求解・再開仕様](docs/SPARSE_RESTART.ja.md)を参照してください。

```powershell
.\scripts\Invoke-LocalExcavation.ps1 -ElementOrder 1 -MeshSizeM 0.75
.\scripts\Test-SparseAndRestart.ps1
```

保存再開では入力・バイナリ版と全履歴のSHA256を照合します。掘削中の保持荷重と解放進行度も復元し、連続計算との一致を検証しています。現在の検証範囲と実測は[疎求解・保存再開の検証記録](docs/SPARSE_RESTART_VERIFICATION.ja.md)を参照してください。

## SolidCraftの局所掘削領域を解析する

```powershell
cd D:\Work\soil-fem-3d
.\scripts\Invoke-LocalExcavation.ps1
# CAD分割・応力解放・塑性履歴の切戻し・別実装の3D計算との比較
.\scripts\Test-LocalExcavation.ps1
# Tet10の箱・円柱掘削、独立3D比較、塑性履歴の切戻し・別プロセス再開をまとめて検証
.\scripts\Test-LocalExcavationAcceptance.ps1
# SolidCraftで開いている地層と掘削用ボディを取得
.\scripts\Invoke-LocalExcavation.ps1 -Live -Connect 127.0.0.1:7879
```

SolidCraftに地層とは別の閉じたソリッド`Pit`を置き、`ground-local.json`の`excavation_bodies`へ名前を登録します。地盤は掘削前の体積を維持し、ツールとのBoolean交差から撤去要素を決定します。地表上載圧は周辺地表に残り、掘削床面の上載圧は0です。局所掘削では`pressure_on_original_surface_only: true`を必須としています。3D変位・応力・pc・間隙比はVTU/PVD、監視点の平均/最小/最大変位はCSVにも保存します。[操作・適用範囲](docs/LOCAL_EXCAVATION.ja.md)を参照してください。

現行版での箱形・円柱形の実行結果、独立比較の誤差と履歴復元の証跡は[局所掘削の現行受入記録](docs/LOCAL_EXCAVATION_ACCEPTANCE.ja.md)にまとめています。

## プレロード・除荷・掘削を実行する

```powershell
cd D:\Work\soil-fem-3d
.\scripts\Invoke-Stages.ps1
# 理論解・独立計算・履歴切戻しを含む検証
.\scripts\Test-Stages.ps1
```

標準例は初期上載圧100→105→100kPaの載除荷後、上層ボディを除去する検証例です。床面に残す上載圧も明示しています。沈下・床面隆起、塑性履歴、力残差をJSON/VTU/PVD/CSVへ保存します。[施工解析の操作と範囲](docs/STAGED_FEM.ja.md)／[検証記録](docs/STAGES_VERIFICATION.ja.md)。

初期地盤状態とMCC/圧縮硬化モデルを最優先に進めています。[今回の基盤の操作・仕様](docs/FOUNDATION.ja.md)と[実装検証記録](docs/FOUNDATION_VERIFICATION.ja.md)を参照してください。fixed-stress等の連成解法と材料の圧縮・硬化特性は別に扱います。計画全体の工数見積りは39–63人週、任意の飽和過渡圧密を含める場合43–70人週で、今回の部分実装による残工数の再見積りはまだ行っていません。

NC/OCの排水・非排水三軸材料点を独立中点速度式と限界状態理論で追加照合しました。[三軸検証と適用範囲](docs/MCC_TRIAXIAL_VERIFICATION.ja.md)。

## 多層地盤・K0・MCCの基盤を使う

```powershell
cd D:\Work\soil-fem-3d
.\scripts\Invoke-Ground.ps1
# 起動中の二層モデルから取得する場合
.\scripts\Invoke-Ground.ps1 -Live -Connect 127.0.0.1:7879
# 基盤全体の検証
.\scripts\Test-Foundation.ps1
```

地層ボディ名・材料・K0・圧密状態は`examples/ground.json`に指定します。OCRはMCCのpc/p比と鉛直OCRを区別します。現在のK0初期化は同じ矩形範囲を持つ水平直方体層に限定し、一般斜面・不整合な初期状態は拒否します。`Invoke-Ground`は初期化まで、上の`Invoke-Stages`は全体増分釣合いまでを実行します。

## 起動と使い方

PowerShellで次を実行します。PATHの変更はこのセッションに限定されます。

```powershell
cd D:\Work\soil-fem-3d
. .\scripts\Enter-Dev.ps1
cargo test --locked
```

### SolidCraftの画面でモデルを作成して解析

```powershell
.\scripts\Start-SolidCraft.ps1
# SolidCraftで編集。解析中はモデルを編集せず、次を実行。
.\scripts\Invoke-Analysis.ps1 -Live
```

`Start-SolidCraft.ps1`は10m角のサンプルを開き、127.0.0.1:7878でローカル制御を有効にします。SolidCraftをこの方法で一度起動した後は、同じ画面で別のモデルを開いて解析できます。CLI→MCP→起動中アプリの経路で現在のモデルをSTEPとして取得します。変更前後のinspectが異なる場合は停止します。

ローカル拡張版の画面内起動・監視・停止は、`scripts/Start-SolidCraftSoil.ps1 -Port 7894`で起動し、Soil AnalysisのAnalysisタブを使用します。2層K0/MCCの局所掘削で実GUIからの正常完了・求解中停止・CAD変更による失効を検証済みです。[起動手順と受入範囲](docs/SOLIDCRAFT_JOBS.ja.md)。3D結果の画面内描画と、停止時に保存点を作る協調中断は引き続き実装中です。

### 保存したSolidCraftモデルを解析

```powershell
.\scripts\Invoke-Analysis.ps1 -Design 'D:\path\terrain.solidcraft' -MeshSizeM 2.5
```

### 接続サンプルを画面なしで再実行

```powershell
.\scripts\Invoke-Analysis.ps1
# 斜面形状のサンプル（30000×20000mm、段差高さ10000mm）
.\scripts\Invoke-Analysis.ps1 -Design examples\slope.json -MeshSizeM 4.0
```

毎回新しい`runs/<日時-ID>/`にSTEP、メッシュ、解析条件、JSON結果、VTUを保存します。`result.vtu`はParaView等で開けます。ParaView自体は今回インストールしていません。

## 従来の単一ボディ弾性デモの条件と制限

- 閉じた単一ソリッド、材料1のみ。多ボディは材料対応が完成するまでエラーにします。
- 底面z最小の節点をXYZ固定し、自重だけを作用させる試験条件です。一般的な斜面の側面ローラー拘束・荷重条件は未実装です。
- E=10000kPa、ν=0.3、γ=20kN/m³はサンプル値。`examples/elastic.json`をコピーして`-CaseFile`で指定できます。CADの表示材料は解析物性へ自動変換しません。
- SolidCraftの長さはmm、解析側はm。たとえば10mはSolidCraft上では10000mmです。座標系はLOCAL、Z上向きです。
- 内部応力は引張正、工学せん断ひずみ順序はxx,yy,zz,xy,yz,zx。VTUには引張正と圧縮正の両応力配列を出します。
- ソルバーは弾性専用CGと小規模疎組立。弾塑性・非対称系へ流用しません。地形の自由表面メッシュだけからの閉領域化は未実装です。

## 設置した環境

|項目|版/状態|
|---|---|
|Rust|1.99.1、rustfmt、clippy。プロジェクトで固定。既存1.85のデフォルトは維持|
|MSVC|Visual Studio 2022 Build Toolsの既存環境を使用|
|SolidCraft|公式v0.20.0 Windows x64 portable。ZIP SHA-256照合済み|
|Python|3.13、専用`.venv`|
|Gmsh / meshio / numpy|4.15.2 / 5.3.5 / 2.5.4。全依存はrequirements.lock.txt|
|Rust依存|nalgebra / serde / serde_json / sha2 / thiserror、Cargo.lock固定|
|参照ソース|external/にSolidCraftと2D FEMの固定コミットを配置|

別環境では[Setup.ps1](scripts/Setup.ps1)を使用します。今回の動作確認は[検証記録](docs/VERIFICATION.ja.md)を参照してください。

## 主なファイル

|ファイル|内容|
|---|---|
|docs/PLAN.ja.md|2D機能対応、SolidCraft連携、3D材料則、要素/求解、工程、受入条件|
|docs/FOUNDATION.ja.md|多層地盤・K0/OCR・MCCの操作、定義と適用範囲|
|scripts/Invoke-Ground.ps1|名前付きCADボディ→整合メッシュ→初期地盤→独立検算/VTU|
|src/ground.rs / src/mcc.rs|初期状態検査・地圧平衡確認 / 圧縮硬化の局所材料点更新|
|scripts/Invoke-Analysis.ps1|CAD→メッシュ→Rust→VTUの一括実行|
|tools/solidcraft_bridge.py|起動中のSolidCraftからMCPでモデルを取得|
|tools/mesh_step.py|外部GmshによるSTEP体積メッシュとmm→m変換|
|src/mesh.rs|メッシュ入力・要素/参照/孤立節点等の検査|
|src/elastic.rs|3D Tet4要素、弾性行列、応力|
|src/solver.rs|自重・底面拘束・CG・真残差・反力|
|sources.lock.json|調査ソースと公式配布物の固定情報|

既存の固定版SolidCraft接続は[CLI/MCP](https://github.com/tangency-labs/solidcraft/blob/edf57cec293dcea301201f1d5173b33e16351466/docs/mcp.md)を利用します。新しい画面内連携は別のローカル作業ツリーで開発中で、上流への公開・マージはしていません。Gmshは別プロセスの前処理として使用し、Rust解析器にはリンクしていません。

施工の新しい総合受入は185 Rust試験・施工28地点再開・既存6ケース完全一致に合格しました。[受入範囲と実行](docs/ONE_WAY_CONSTRUCTION.ja.md#受入結果)／[3D変位と水量の図](docs/LOCAL_RESULTS.ja.md#施工による領域変更)。P6全体は継続中です。

P1体積を使うMCCの開発形式は[体積投影・凍結適合差の検証](docs/MCC_PROJECTED_VOLUME.ja.md)を参照。固定した実CADメッシュの初期平衡・載除荷・局所掘削を独立400分割と照合し、切戻し・再開と両応力定義の出力を検証した。一般メッシュ収束・他物理・native接続は未完了である。
