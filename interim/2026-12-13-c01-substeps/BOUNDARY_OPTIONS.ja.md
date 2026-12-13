# C-01 で工程別の指定を試す

2026 年 12 月 13 日 11:19 JST。専用版の [元経路と別経路](RELOAD_PAIR.ja.md) では再載荷工程を名前と番号で固定した。これを任意の境界工程に指定できる設定に移し、[開離量 80% の経路](REACTION.ja.md)で全工程の最小刻みを変えた影響を分離する。試験の開始前に次の条件を決めた。

1. 片側から再接触を推定する設定をオンにする。境界工程だけをもつ、領域を変更しない初期係数 0 の MC 材料で、初期の間隙比と全変位から現在の間隙比を求める。接触則の局所分割下限を再載荷だけ 8 / 16 / 32 から 16 / 32 / 64 にする。
2. 元経路 N256 で、これまでの専用版と新設定の動作を比較する。採否・試行区間・残差・切替提案を含む全試行、散逸の履歴、7 工程の全 22 場を比較する。
3. 開離量を 80% にした経路について、開離工程だけ全体の最小刻みを 1/4 とする。再接触工程は元の刻み下限を保つ。初期釣合い、反転、復帰にもこの変更を適用しない。N1024、512、256 を初期状態から解く。事前に指定した 3 水準を全て報告する。
4. 従来と同じく試行は 1 工程 1,787 回まで。受理時の力の相対残差 10⁻¹⁰、滑りと散逸、棄却時の状態復元、独立の力の再構成、1,792 座標の連続場と離散場の判定を維持する。全体と工程別の結果を両方示す。

この追加試験は初期体積による間隙比と再載荷の細分割を併用する。以前の全工程 1/4 との比較では、開離前・再接触前の状態や試行履歴を確認し、どの区間まで同じだったかを区別する。

## 元経路 N256 の照合結果

**3,588 試行すべての記録、3,132 回の受理時の塑性散逸履歴、1,792 座標の全 22 場のファイルが従来の専用版と一致した。** [照合した識別値と件数](boundary-control.json)。独立再構成、工程ごとの集計、再接触候補も一致した。N512、N1024 や別の経路への同等性を保証する検査ではない。

## 試験設定

[試験用の差分](boundary-options.patch)は `0071e565` が起点。初期釣合いと後続工程を通して体積を追跡するため、体積の基準は表示変位のゼロ点に移さない。接触分割と刻みの指定は境界工程の任意の名前に対応する。既定値では新しい設定を出力しない。

下の例は **N256、開離量 80%** の入力に追加する項目を示す。元の滑り・散逸上限や境界条件はそのまま残す。数値は工程内の進行率に対する値で、最初の刻みは 1/256、全体の最小刻みは 1/16,777,216。開離中だけ最小刻みを 1/67,108,864 にする。

```json
{
  "settings": {
    "mc_seed_void_ratio": true,
    "boundary_refinements": {
      "open": { "minimum_increment": 1.4901161193847656e-8 },
      "reload": { "minimum_contact_substeps": 16 }
    }
  },
  "joint_system": {
    "global_step_control": {
      "path_error": {
        "one_sided_reclosure": true
      }
    }
  }
}
```

- `mc_seed_void_ratio` は、全領域が常時有効な Mohr–Coulomb 材料、初期係数ゼロでの `equilibrate` と `body_states`、境界工程のみの組み合わせを対象とする。
- `boundary_refinements` は JOINT の経路誤差制御が必要。未知の工程名や空の指定は入力エラーになる。工程別の最小刻みは正で全体値以下、接触点の分割下限は全体値以上で最大 50,000。履歴に応じた二分割と工程別の分割下限は併用できない。初期釣合いには工程別の設定を適用しない。
- `one_sided_reclosure` は `resolve_slip_path` を有効にした場合のみ使える。片側の傾きから区間内の再接触を推定できなければ既存の方法に戻る。推定値は再試行の位置を決めるためだけに使い、接触状態を補間しない。

## 再現方法

ソースと実行済みの結果を分ける。以下の準備は Git の指定リビジョンから `runs` 以下の新しいフォルダーに必要なソースと検査用データを展開し、そこにだけ差分を適用する。検査時には出力先を使い回さない。

```powershell
$d = 'interim/2026-12-13-c01-substeps'
$source = 'runs/c01-options-source'
$results = 'runs/c01-options-study'
python "$d/boundary_prepare.py" $source
if ($LASTEXITCODE) { throw 'source' }
cargo test --manifest-path "$source/Cargo.toml" --release --locked --offline --lib --test boundary_refinements --test joint_path_error --test stage_control
if ($LASTEXITCODE) { throw 'rust' }
python "$d/boundary_options.py" $results --build $source
if ($LASTEXITCODE) { throw 'driver' }
python "$d/boundary_options.py" $results --control
if ($LASTEXITCODE) { throw 'control' }
python "$d/boundary_audit.py" $results "$results/control.json"
if ($LASTEXITCODE) { throw 'audit' }
foreach ($n in 1024,512,256) {
  python "$d/boundary_options.py" $results --level $n
  if ($LASTEXITCODE) { throw $n }
}
# $current に以前の開離 80% の 2 条件の全履歴を残した場合
python "$d/boundary_audit.py" $results "$results/reduced.json" --compare $current
```

比較元は[元の最小刻み](TRANSFER.ja.md)と[全工程の最小刻みを 1/4 にした条件](OPENING.ja.md)。全工程を一括で変更した結果と比較するときは、特に再接触の試行記録と反力の全座標を確認する。
