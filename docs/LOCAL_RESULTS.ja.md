# 過去の検証結果とローカル出力の場所

以下の図と数値ファイルは 2026 年 10 月 24 日の検証時に作成したものです。`runs/` は [Git の管理対象から除外](../.gitignore)しているため、リポジトリを取得してもこれらのファイルは付属しません。以前の出力を保管している場合は、プロジェクト直下から表のパスをたどれます。

各項目に、手元で読める説明と関連する検査を示しました。現在のコードで再実行すると、出力先や数値は当時のものと異なる場合があります。

今すぐ結果を確認するには、[掘削の施工レポート](stage-report-excavation.html)、[浸透流と静水圧の例](stage-stress-water.html)、[湿潤接触面の変位](stage-profile-wet.html)をブラウザーで開いてください。

## 施工履歴の再開

[施工履歴の保存と再開の説明](ONE_WAY_LIFECYCLE.ja.md)　[検査スクリプト](../scripts/Test-OneWayLifecycle.ps1)

|記録|当時の保存先|
|---|---|
|総合受入|`runs/lifecycle-acceptance-20261024-v2/final-validation.json`|
|施工履歴固定版のソース照合|`runs/lifecycle-current-source-binding-46a2ec18.json`|

## CAD形状

[SolidCraft での形状作成と解析の説明](SOLIDCRAFT_NATIVE_VERIFICATION.ja.md)

|記録|当時の保存先|
|---|---|
|実GUI|`runs/solidcraft-analysis-live-20261024-v1/gui-capture-export.png`|
|実入力からの3D結果図|`runs/solidcraft-analysis-live-20261024-v1/figure-v2/native-mcc-excavation.png`|

## 湿潤接触面

[湿潤接触面の説明](JOINT_WATER.ja.md)　[検査スクリプト](../scripts/Test-JointWater.ps1)

|記録|当時の保存先|
|---|---|
|今回の総合受入|`runs/wet-joint-acceptance-20261024-v1/final-validation.json`|
|実CADの3D図|`runs/wet-joint-figure-20261024-29784813-v1/wet-joint.png`|
|独立弾性変位比較|`runs/wet-joint-elastic-20261024-29784813-v1/verification.json`|
|当該固定版のソース照合|`runs/wet-joint-current-source-binding-29784813.json`|

## 水理と力学

[水理から力学への受け渡しの説明](ONE_WAY.ja.md)　[検査スクリプト](../scripts/Test-OneWay.ps1)

|記録|当時の保存先|
|---|---|
|3D変位と独立比較の図|`runs/one-way-figure-20261024-0aab493a-v2/one-way.png`|

## 不飽和浸透流

[不飽和浸透流の説明](RICHARDS.ja.md)　[検査スクリプト](../scripts/Test-RichardsDam.ps1)

|記録|当時の保存先|
|---|---|
|3D結果図|`runs/richards-dam-figure-20261024-2dbb9ff6-v1/richards-dam.png`|

## 定常浸透流

[定常浸透流の説明](DARCY.ja.md)　[検査スクリプト](../scripts/Test-Seepage.ps1)

|記録|当時の保存先|
|---|---|
|水頭・流束・沈下隆起の断面図|`runs/seepage-figure-20261024-0954/seepage-section.png`|

## 水位と変位

[水位と変位の説明](HYDROSTATIC.ja.md)　[検査スクリプト](../scripts/Test-Water.ps1)

|記録|当時の保存先|
|---|---|
|水位と3D変位の図|`runs/water-figure-20261024-0816-v2/water-stages.png`|

## 硬化モデル

[硬化モデルの説明](HARDENING.ja.md)　[検査スクリプト](../scripts/Test-Hardening.ps1)

|記録|当時の保存先|
|---|---|
|3D結果図|`runs/hardening-figure-20261024-0724-v2/local-hardening.png`|

## 施工による領域変更

[施工による領域変更の説明](ONE_WAY_CONSTRUCTION.ja.md)　[検査スクリプト](../scripts/Test-OneWayConstruction.ps1)

|記録|当時の保存先|
|---|---|
|3D変位と水量の図|`runs/construction-figure-20261024-c5b801f4-v2/construction.png`|
