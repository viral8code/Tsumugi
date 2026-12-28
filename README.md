# Tsumugi

**Tsumugi** は、真核微生物 (酵母・糸状菌が中心) の単離株を対象にした de novo ゲノムアセンブラです。
現在は開発を始めた段階で、中身は細菌向けアセンブラ [Tsumiki](https://github.com/viral8code/Tsumiki) をそのまま移したものです。

> [!CAUTION]
> 真核生物のデータでの検証はまだしていません。継ぎ目の誤り確率モデルなど、細菌を前提にした部分が残っています。
> 方針・前提・未着手の項目は [docs/handoff.md](docs/handoff.md) にあります。

## 目次

- [動作環境](#動作環境)
- [インストール](#インストール)
- [クイックスタート](#クイックスタート)
- [入力](#入力)
- [よく使うオプション](#よく使うオプション)
- [主な出力](#主な出力)
- [ヒント](#ヒント)
- [詳しい説明](#詳しい説明)
- [ライセンス](#ライセンス)

## 動作環境

- Windows (x64)
- Linux (x64)：Ubuntu 24.04 で動作を確認しています。まだ Release は配っていないので、ソースからビルドします
- ビルドには [.NET 11 SDK](https://dotnet.microsoft.com/download) が必要です
- Linux (arm64) / macOS は現時点で未検証です

## インストール

ソースからビルドします。

```bash
git clone https://github.com/viral8code/Tsumugi.git
```

```bash
cd Tsumugi
```

単体の実行ファイル (Native AOT) を作る場合は、Visual Studio の「C++ によるデスクトップ開発」ワークロードが必要です。

```bash
dotnet publish Tsumugi.csproj -c Release -o publish
```

C++ ツールチェーンがない場合は、Native AOT を無効にしてビルドします。この場合は `Tsumugi.exe` の実行に .NET 11 ランタイムが必要です。

```bash
dotnet publish Tsumugi.csproj -c Release -p:PublishAot=false -o publish
```

ヘルプが表示されればインストール完了です。

```bash
publish/Tsumugi.exe -h
```

## クイックスタート

ペアエンドリード:

```bash
Tsumugi.exe -1 reads_R1.fastq.gz -2 reads_R2.fastq.gz -t out
```

シングルエンドリード:

```bash
Tsumugi.exe -1 reads.fastq.gz -t out
```

スレッド数・メモリ・k を指定する例:

```bash
Tsumugi.exe -1 reads_R1.fastq.gz -2 reads_R2.fastq.gz -k 31,51,71 -th 16 -mem 4G -t out
```

完了すると `out/assembly.fasta` が最終的なアセンブリです。

既定では前処理・エラー訂正・multi-k・局所ギャップ充填・ポリッシュなど主要な処理がすべて有効になっているため、通常は入力と出力先を指定するだけで十分です。

## 入力

- FASTQ 形式 (`.gz` 圧縮にも対応)
- ペアエンドの場合は R1 と R2 を別ファイルで渡し、両ファイルのリード順を揃えてください (インターリーブ形式には未対応)
- クオリティのオフセット (Phred+33 / +64) は自動判定します
- `N` などの曖昧塩基を含む領域は、k-mer カウントから除外されます

## よく使うオプション

全オプションと、同時に指定できない組み合わせは [docs/options.md](docs/options.md) にあります。`Tsumugi.exe -h` でも確認できます。

| オプション | 説明 | 既定値 |
|---|---|---|
| `-1 <path>` | R1 (シングルエンドの場合はそのリード) の FASTQ。カンマ区切りで複数ライブラリを渡せます | **必須** |
| `-2 <path>` | R2 の FASTQ。`-1` と同じ順でカンマ区切り | なし |
| `-t <path>` | 出力ディレクトリ | `temp` |
| `-th <int>` | スレッド数 | 論理プロセッサ数 |
| `-mem <size>` | k-mer カウントに使うメモリの上限 (例: `512M`, `4G`) | 使えるメモリの 1/4 (`768M`〜`4G` の範囲) |
| `-maxmem <size>` | 実行全体のマネージドメモリ (GC のヒープ) の上限 (例: `16G`) | 使うリードの量から自動 |
| `-k <int[,int...]>` | k-mer 長 (奇数で、リード長より短く)。カンマ区切りで複数指定すると各 k で組んで最良の結果を選びます | リード長から自動選択 |
| `-mode <conservative\|normal\|bold>` | contig 同士をつなぐ積極性のプリセット。`conservative` は誤結合を減らし、`bold` はより長くつなぎます | `normal` |
| `-rs` | 既存の出力ディレクトリから再開する ([途中から再実行する](docs/outputs.md#途中から再実行する)) | 無効 |

## 主な出力

`-t` で指定したディレクトリに出力されます。通常は `assembly.fasta` を使います。

| ファイル | 内容 |
|---|---|
| `assembly.fasta` | 最終的なアセンブリ結果 |
| `assembly.safe.fasta` | `assembly.fasta` を、誤りの確率が 0.5 以上の継ぎ目で切ったもの |
| `assembly.junctions.tsv` | 継ぎ目ごとの、繋ぐ相手を誤っている確率 ([継ぎ目の誤り確率](docs/junctions.md)) |
| `assembly.gfa` | アセンブリグラフ (GFA1)。[Bandage](https://rrwick.github.io/Bandage/) などで可視化できます |
| `Tsumugi.log` | 実行ログ (`-log` の設定に関係なく全ログを保存) |

ほかの出力ファイルは [docs/outputs.md](docs/outputs.md) にあります。

## ヒント

- **メモリ**: `-mem` は k-mer カウントのみの上限です。グラフ構築などで別途メモリを使うため、実際の使用量はこれより大きくなります。
- **実行時間**: multi-k は複数の k でアセンブリを繰り返すため時間がかかります。急ぐ場合は `-k 55` のように k を 1 つだけ指定してください。
- **k の選び方**: `-k` を指定する場合は、リード長より小さい値にしてください。
- **正しさの確認**: N50 が大きいことや、配列が環状と判定されたことだけでは、正しく組めた保証にはなりません。

## 詳しい説明

- [オプション](docs/options.md): 全オプション、処理の有効・無効、同時に指定できない組み合わせ
- [出力](docs/outputs.md): 出力ファイルの一覧と、途中から再実行する方法
- [継ぎ目の誤り確率](docs/junctions.md): `assembly.junctions.tsv` と `assembly.safe.fasta` の求め方、モデルの差し替え
- [引き継ぎメモ](docs/handoff.md): 方針、Tsumiki から移したもの、未着手の項目

## ライセンス

MIT License。詳細は [LICENSE.txt](LICENSE.txt) を参照してください。
