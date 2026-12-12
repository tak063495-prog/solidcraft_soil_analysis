# 片側推定を工程終端補正・接触則の高速化と組み合わせる再試験

2026 年 12 月 13 日 05:32 JST に設定した。[片側推定](ROOT.ja.md)は 2 経路とも 22 場を通過したが、その隔離ビルドには工程終端の丸め修正と接触則の計算の変更が入っていなかった。以下の条件で変更後のソースと組み合わせて再現性を調べる。

- 起点は本体 5bd066b4。変更を含むのは src/stages.rs、src/joint_law.rs、src/joint_semismooth.rs。工程試行上限、計測、切替候補の作り方を元の片側推定試験と同じにする。通常のソルバーを変更せず、専用の実行ファイルで検査する。
- 元・別の 2 経路、N256・512・1,024 の入力を全件照合する。7 工程、局所下限 8・16・32、各工程 1,787 試行まで。途中停止も報告する。独立力残差、局所滑りと散逸、再平衡、全試行中の切替候補を同じ判定で調べる。
- 合格には各経路の全 1,792 共通座標で元の 22 場の判定をすべて満たすことを要求する。併せて旧候補との比較として各水準の試行数・受理数・全 22 場の差を報告する。終端の丸め補正による別経路の差も記録する。固定下限 32 や過去の判定を差し替えない。

## 再現

本体 5bd066b4 の Rust ソース、Cargo 設定、例題を使う。依存関係は事前に取得する。`$r` は [片側推定](ROOT.ja.md) で既に解析した 6 件の生データと集計である。更新版の処理は [ビルド](current_root.py) と [照合](current_audit.py) に分けた。

```powershell
$d = 'interim/2026-12-13-c01-substeps'
$current = 'runs/c01-current'
python "$d/current_root.py" $current
if ($LASTEXITCODE) { throw 'build' }
foreach ($route in 'original','alternate') {
  python "$d/uniform.py" $current --route $route --level 1024
  if ($LASTEXITCODE) { throw "$route 1024" }
  foreach ($n in 256,512) {
    python "$d/uniform.py" $current --route $route --level $n --refine-local
    if ($LASTEXITCODE) { throw "$route $n" }
  }
}
python "$d/current_audit.py" $r $current
```

比較元は保存済みの `root.json` との SHA-256 一致を要求する。再ビルドで実行ファイルのハッシュが変わる環境では、それぞれの生データと照合記録を別々に管理する。
