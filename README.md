# Tsumugi

**Tsumugi** は酵母や糸状菌などの真核微生物向けの de novo ゲノムアセンブラです。単離株を読んだ Illumina のショートリードを渡すと、参照ゲノムなしでゲノムを組み立てます。

- 離れた所どうしを誤って繋がないことを、配列の長さより優先します
- k やカットオフなどの設定はリードから自動で決めます
- 前処理から仕上げの塩基の修正まで、1 つのコマンドで済みます

> [!CAUTION]
> Tsumugi は開発中の実験的なソフトウェアです。確かめたのは一倍体の 3 株 (最大 30 Mb) のペアエンドだけで、二倍体以上の株やメタゲノムなどでの挙動は分かっていません。
> 結果を解析に使う場合は、QUAST などによる参照ゲノムとの比較で正しさを確認してください。

## 動作環境

- Windows (x64)
- Linux (x64)：開発中のバージョンで動作を確認しています。Releases で配る実行ファイルは glibc 2.34 以上が必要です (Ubuntu 22.04・Debian 12・RHEL 9 以降)
- Linux (arm64) / macOS：Releases で実行ファイルを配りますが、動作は確認していません

ペアエンドのリードを 8 スレッドの Windows で組んだときの目安です。時間はほかの処理の混み具合で変わります。

| ゲノムの大きさ | 時間 | メモリの最大 |
|---|---|---|
| 約 12 Mb (酵母) | 20〜50 分 | 5〜6 GB |
| 約 30 Mb (糸状菌) | 1 時間〜1 時間半 | 11〜12 GB |

30 Mb のゲノムを組むには、16 GB 以上のメモリを勧めます。30 Mb を超えるゲノムでは、時間もメモリも測っていません。

## インストール

### 実行ファイルを使う

1. [Releases](https://github.com/viral8code/Tsumugi/releases/latest) から、OS に合うファイルをダウンロードします (Windows は `win-x64.zip`、Linux は `linux-x64.tar.gz` で終わるもの)
2. 展開します。中身は実行ファイル 1 つで、.NET のインストールは要りません
3. 展開したフォルダで、次のコマンドを実行します。ヘルプが表示されれば準備完了です

Windows (PowerShell):

```powershell
.\Tsumugi.exe -h
```

Linux / macOS:

```bash
./Tsumugi -h
```

### ソースからビルドする

[.NET 11 SDK](https://dotnet.microsoft.com/download) が必要です。

```bash
git clone https://github.com/viral8code/Tsumugi.git
```

```bash
cd Tsumugi
```

```bash
dotnet publish Tsumugi.csproj -c Release -p:PublishAot=false -o publish
```

`publish` フォルダに実行ファイルができます。次のコマンドでヘルプが表示されれば準備完了です。

```powershell
.\publish\Tsumugi.exe -h
```

.NET なしで動く実行ファイルを作るには、`-p:PublishAot=false` の代わりに `-r win-x64` か `-r linux-x64` を付けます。この場合は C++ のツールチェーンも要ります (Windows は Visual Studio の「C++ によるデスクトップ開発」、Ubuntu / Debian は `clang` と `zlib1g-dev`)。

## 使い方

このあとの例は Windows の書き方で、`Tsumugi.exe` のあるフォルダで実行します。Linux と macOS では `.\Tsumugi.exe` を `./Tsumugi` に読み替えてください。

ペアエンド:

```powershell
.\Tsumugi.exe -1 reads_R1.fastq.gz -2 reads_R2.fastq.gz -t out
```

シングルエンド:

```powershell
.\Tsumugi.exe -1 reads.fastq.gz -t out
```

スレッド数とメモリの上限を決める:

```powershell
.\Tsumugi.exe -1 reads_R1.fastq.gz -2 reads_R2.fastq.gz -th 8 -maxmem 16G -t out
```

`-t` は出力先です。同じ名前のディレクトリがすでにあると、実行を中止します。途中で止まった実行は、`-rs` を付けると[続きから再開](docs/outputs.md#途中から再実行する)できます。

### よく使うオプション

| オプション | 説明 | 既定値 |
|---|---|---|
| `-th <int>` | スレッド数 | 論理プロセッサ数 |
| `-maxmem <size>` | メモリの上限の目安 (例: `16G`)。実際の使用量はこれを少し超えます。足りないと途中で止まります | リードの量から自動 |
| `-mode <conservative\|normal\|bold>` | 繋ぐ積極性。`conservative` は誤結合を減らし、`bold` はより長く繋ぎます | `normal` |
| `-k <int[,int...]>` | k-mer 長 (奇数で、リード長より短く)。複数渡すと、それぞれで組んで最良の結果を選びます | リード長から自動 |

ほかのオプションは [オプション](docs/options.md) にあります。

## 結果の見方

組み上がった配列は `out/assembly.fasta` にあります。配列の統計と検査の結果は、`out/stats.md` に表でまとまっています。

まず `stats.md` の `assembly` の行で、500 bp 以上の配列 (`>= 500bp`) について次の点を見てください。

- 合計の長さ (`total length`): 近い種のゲノムの大きさに近いか。大きく外れるときは、別の生物の混入か、リードの不足が考えられます
- 本数 (`count`) と `N50`: N50 は長い順に足していって全体の半分に届いたときの配列の長さです。同じ配列が何度も出てくる所で切れるので、染色体は複数の配列に分かれるのがふつうです

`assembly.junctions.tsv` には継ぎ目ごとに、繋ぐ相手を誤っている確率を書き出します。この確率は細菌のデータで合わせた値なので、真核微生物では、値そのものより、確かめる継ぎ目の順番を決める目安として使ってください。

ほかの出力ファイルは [出力](docs/outputs.md) にあります。

## 精度

公開されているリードを既定の設定で組み、[QUAST](https://quast.sourceforge.net/) 5.3.0 (`--split-scaffolds --min-contig 500`) で参照ゲノムと比べた結果です。

| 株 | 誤結合 | 局所誤結合 | ゲノム被覆率 | NGA50 (N で切った値) | 配列の本数 | 総延長 |
|---|---:|---:|---:|---:|---:|---:|
| *Saccharomyces cerevisiae* S288C | 0 | 0 | 94.78% | 145,408 (97,779) | 234 | 11,614,484 |
| *Schizosaccharomyces pombe* h⁻ smt0 | 0 | 4 | 97.23% | 383,500 (335,336) | 183 | 12,280,139 |
| *Aspergillus nidulans* FGSC A4 | 40 | 11 | 99.15% | 435,196 (299,737) | 170 | 29,982,054 |

- *A. nidulans* の誤結合には参照と読んだ株の違いが多く含まれます。開発中のバージョンで 1 か所ずつ調べたときは、組み立ての誤りと言えたのは 1 か所でした
- この 3 株は Tsumugi の開発にも使い、設定の多くは S288C で決めました。ほかのデータでは結果が悪くなることがあります

NGA50 は参照と食い違う場所で配列を切り、長い順に足していって参照の長さの半分に届いたときの長さです。局所誤結合は離れた所どうしを繋ぐ誤りより小さい、近い所での配列の抜けや重複です。

リードと参照の番号は次のとおりです。

| 株 | リード (SRA) | 参照 |
|---|---|---|
| *S. cerevisiae* S288C | SRR4074255 | GCA_002057635.1 |
| *S. pombe* h⁻ smt0 | SRR6148597 | GCF_000002945.2 |
| *A. nidulans* FGSC A4 | SRR7724122 | GCF_000011425.1 |

## 詳しい説明

- [オプション](docs/options.md)：全オプションと既定値、同時に指定できない組み合わせ
- [出力](docs/outputs.md)：出力ファイルの一覧、途中からの再実行
- [継ぎ目の誤り確率](docs/junctions.md)：確率の求め方と、モデルの差し替え

## ライセンス

[MIT](LICENSE.txt)
