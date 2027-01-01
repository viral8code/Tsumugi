# 引き継ぎメモ (2026-12-22)

このリポジトリで開発を始めるときに、最初に読むメモです。

**今の状態は、このメモではなく作業記録にあります。** https://github.com/viral8code/Obsidian の `Tsumugi/00_Tsumugi ホーム.md` と `Tsumugi/06_作業/Tsumugi 進行中.md` を読んでください。
以下は移植した日 (2026-12-22) の内容です。「未着手」の節には、その後に済んだものが含まれます。

**2027-01-01 に、名前を Tsumugi から Tsuzuri に変えました。** 下の移植の経緯と、作業記録のパスは、当時の名前のままにしています。

## 目的と決定事項

| 項目 | 決めたこと |
|---|---|
| 対象 | 真核微生物の単離株。酵母・糸状菌が中心 |
| リード | 最初は Illumina ペアエンド。Nanopore は後 |
| 倍数性 | 二倍体以上は後回し |
| メモリ | 約 50 Mb まではピーク 8 GB 未満を目安にする (厳しい所もある見込み) |
| 言語 | C# (.NET 11) |
| 元にするもの | Tsumiki から流用できるものをできるだけ流用する |

シリーズ (Tsumiki・Kibako・Tsugiki) 共通の考え方も引き継ぎます。

- 誤結合を避けることを最優先にする
- 理解できないコードを溜めない (理解負債を積まない)
- 外部ツールに依存しない (評価に使うのは可)

## 進め方

- 開発は `viral` ブランチに push する。`main` は触らない。force push はしない
- CI は作らない。手元でビルドとテストを通してから push する
- 判断に迷うことは viral に訊く
- コーディング規則は Tsumiki と同じ (日本語の識別子、`#region`、XML ドキュメントコメント、`.editorconfig`)

```bash
dotnet build Tsuzuri.csproj -c Release
dotnet test Tsuzuri.Tests/Tsuzuri.Tests.csproj -c Release
```

## Tsumiki から移したもの

元は Tsumiki の `viral` ブランチの `6ed6c28` (2026-12-22) です。履歴は移していません。

- 本体 (`Commons`・`Cores`・`IO`・`Models`・`Utilities`・`Program.cs`) とテストのすべて
- `docs/options.md`・`docs/outputs.md`・`docs/junctions.md`、`.editorconfig`、`.gitattributes`、`.gitignore`、`LICENSE.txt`

変えたのは次の点だけです。処理の中身は変えていません。

- 名前: `Tsumiki` → `Tsumugi` (名前空間、プロジェクト名、ログ名、画面の文言、レポートの項目名)
- 版: `0.1.0`
- README を書き直した (`-mem` の既定値の説明は、コードに合わせて 1/4 に直した)

移さなかったもの:

- `.github/workflows/release.yml`: CI を作らないため
- `docs/benchmark.md` と README のベンチマーク表: Tsumiki で細菌を測った値のため

継ぎ目モデルの名前 `tsumiki-junction-v1` は、Tsumiki で細菌のデータから合わせたモデルなので、そのままにしています。

## 移した時点の確認

- Release ビルドは警告 0、テストは 1,703 件すべて通過 (移す前の Tsumiki も同じ件数で全件通過)
- 模擬リード (約 0.3 Mb、乱数で作った配列に反復 2 か所) では、`assembly.fasta` などの出力が Tsumiki と一致
- Linux x64 の Native AOT 発行も成功 (`System.Linq.Parallel` の AOT 解析の警告は出る)

## 未着手: 真核向けに見直す所の候補

移すときにコードを眺めて気づいたものです。どれも直していません。影響の大きさは測っていないので、推定です。

| 箇所 | 今の前提 | 真核で気になる点 |
|---|---|---|
| `CopyNumberEstimator` の `C_コピー数の上限 = 12` | コピー数は 12 まで | rDNA は 100 コピーを超えることがある |
| `GraphSimplifier`・`LinkedCircleOpener`・`ErrorFragmentRemover`・`LongReadBridger`・`CopyNumberEstimator` | 深い配列や独立した島はプラスミドとみなす | ミトコンドリアなど高コピーの配列の扱い |
| 環状の判定と、その文言 (「染色体またはプラスミドが完全長」) | 染色体は環状のことが多い | 核の染色体は線状で、端にテロメアの反復がある |
| `UnitigGraph` の単純バブル除去 | 一倍体 | 二倍体のヘテロ接合は 1 本に潰れる見込み (後回しの項目) |
| 継ぎ目の誤り確率モデル | 細菌のデータで合わせた値 | 真核では確率がずれる可能性 |
| `-mem` の既定 (最大 4 GB)、GC ヒープの上限 90% | 8 Mb 級のゲノム | 10〜50 Mb でのメモリのピークは未測定 |

ほかに未着手のもの:

- 真核の評価データと参照の用意 (例: 出芽酵母 S288C、約 12 Mb)。最初にここで今の性能を測ると、直す順番が決めやすい
- Nanopore の扱い (`-long` は Tsumiki の機能がそのまま入っている)
- リリース用のワークフロー
