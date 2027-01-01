using System.Runtime.CompilerServices;
using Tsuzuri.Commons;
using Tsuzuri.IO;
using Tsuzuri.Models.Foundation;
using Tsuzuri.Models.Preprocessing;
using Tsuzuri.Models.Scaffolding;
using Tsuzuri.Utilities;

namespace Tsuzuri.Cores.Preprocessing
{
    /// <summary>
    /// ペアエンドの 2 本を、間の未読区間ごと 1 本の合成リード (SuperRead) に統合する
    /// </summary>
    internal static class SuperReadJoiner
    {
        #region 定数

        /// <summary>
        /// ペア結合に必要な最小重なり長
        /// </summary>
        private const int C_ペア結合の最小重なり長 = 15;

        /// <summary>
        /// ペア結合で許す不一致率
        /// </summary>
        private const double C_ペア結合の許容不一致率 = 0.05D;

        /// <summary>
        /// 橋渡しする長さの上限
        /// </summary>
        private const int C_橋渡し長の上限 = 500;

        /// <summary>
        /// 書き出す合成リードに付けるクオリティ文字
        /// </summary>
        private const char C_合成リードのクオリティ = 'I';

        /// <summary>
        /// 1 バッチあたりのペア数
        /// </summary>
        private const int C_バッチサイズ = 5_000;

        /// <summary>
        /// 前の束の重いペアを待つ間に、先に繋いでおく束の数の上限 (メモリに置く合成配列の量もこれで決まる)
        /// </summary>
        private const int C_先に繋ぐ束数 = 8;

        /// <summary>
        /// 1 ペアあたりに展開してよい探索状態の上限
        /// </summary>
        private const int C_橋渡しの状態数上限 = 20_000;

        /// <summary>
        /// -i でインサートサイズが分かっているときに、そこから見積もった橋渡し長に掛ける許容比
        /// </summary>
        private const double C_インサートサイズの許容比 = 1.5D;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// ペアの FASTQ を読み込み、統合できたペアを合成配列 (引き継ぎ配列) として返す
        /// </summary>
        /// <param name="p_順リードのパス">リード 1 のパス</param>
        /// <param name="p_逆リードのパス">リード 2 のパス</param>
        /// <param name="p_kmerインデックス">この k の信頼できる k-mer 集合</param>
        /// <param name="p_k長">この k の長さ</param>
        /// <param name="p_統計">統合の内訳</param>
        /// <param name="p_推定断片長上限">-i が無いときに橋渡し長の上限を見積もる断片長、分からなければ null</param>
        /// <param name="p_推定断片長下限">重なりを探すオフセットの下限を決める断片長、分からなければ null</param>
        /// <param name="p_重なり結合の出力パス">渡すと、重なりで繋いだ断片だけを FASTQ として書き出す</param>
        /// <returns>橋渡しで繋いだ合成配列 (重なりで繋いだものは p_重なり結合の出力パス へ書き出し、引き継ぎには含めない)</returns>
        public static List<引き継ぎ配列> Get_合成リード(string p_順リードのパス, string p_逆リードのパス, TrustedKmerIndex p_kmerインデックス, int p_k長, out SuperRead統計 p_統計, int? p_推定断片長上限 = null, int? p_推定断片長下限 = null, string? p_重なり結合の出力パス = null)
        {
            var l_統計 = new StrongBox<SuperRead統計>();
            List<引き継ぎ配列> l_結果 = [.. Get_合成リード列(p_順リードのパス, p_逆リードのパス, p_kmerインデックス, p_k長, l_統計, p_推定断片長上限, p_推定断片長下限, p_重なり結合の出力パス)];
            p_統計 = l_統計.Value;
            return l_結果;
        }

        /// <summary>
        /// ペアの FASTQ を束 (C_バッチサイズ ペア) ごとに読み込み、橋渡しで繋いだ合成配列を、読んだペアの順に 1 本ずつ返す (全部を一覧に溜めない)<br/>
        /// p_未観測の範囲 を渡すと、束の中で並列に、合成配列の生リードで観測されていない r-mer の範囲を求めて記す。統合の内訳は列を読み終えたときに p_統計 に入る
        /// </summary>
        /// <param name="p_順リードのパス">リード 1 のパス</param>
        /// <param name="p_逆リードのパス">リード 2 のパス</param>
        /// <param name="p_kmerインデックス">この k の信頼できる k-mer 集合</param>
        /// <param name="p_k長">この k の長さ</param>
        /// <param name="p_統計">統合の内訳を入れる先</param>
        /// <param name="p_推定断片長上限">-i が無いときに橋渡し長の上限を見積もる断片長、分からなければ null</param>
        /// <param name="p_推定断片長下限">重なりを探すオフセットの下限を決める断片長、分からなければ null</param>
        /// <param name="p_重なり結合の出力パス">渡すと、重なりで繋いだ断片だけを FASTQ として書き出す</param>
        /// <param name="p_未観測の範囲">合成配列から、生リードで観測されていない r-mer の範囲を求める (範囲が無ければ null を返す)。null なら記さない</param>
        /// <param name="p_短縮器">渡すと、前の合成配列に無い並びを含む部分だけを返す</param>
        /// <returns>橋渡しで繋いだ合成配列 (重なりで繋いだものは p_重なり結合の出力パス へ書き出し、列には含めない)</returns>
        public static IEnumerable<引き継ぎ配列> Get_合成リード列(string p_順リードのパス, string p_逆リードのパス, TrustedKmerIndex p_kmerインデックス, int p_k長, StrongBox<SuperRead統計> p_統計, int? p_推定断片長上限 = null, int? p_推定断片長下限 = null, string? p_重なり結合の出力パス = null, Func<string, IReadOnlyList<(int A_開始, int A_終了)>?>? p_未観測の範囲 = null, SuperReadTrimmer? p_短縮器 = null)
        {
            using var l_計測 = new StageTimer($"superread k={p_k長}");
            var l_スレッド数 = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数);
            var l_インサートサイズ = ConfigurationManager.A_実行時引数.A_インサートサイズ ?? p_推定断片長上限;
            var l_総ペア数 = 0;
            var l_統合数 = 0;
            var l_重なり結合数 = 0;
            var l_曖昧で捨てた数 = 0;
            var l_出力済みの区切り = 0UL;
            Logger.V_出力(メッセージID.SuperRead橋渡し開始);
            var l_探索器 = Get_探索器(p_kmerインデックス, p_k長, l_スレッド数);
            using var l_読み込み1 = 塩基列控え.Get_塩基列(p_順リードのパス).GetEnumerator();
            using var l_読み込み2 = 塩基列控え.Get_塩基列(p_逆リードのパス).GetEnumerator();
            using var l_書き出し = p_重なり結合の出力パス is null ? null : new FastqWriter(p_重なり結合の出力パス);
            var l_引き継ぎ群 = new 引き継ぎ配列?[C_バッチサイズ];
            // 束の中の重い 1 ペアを待つ間も、次の束のペアを繋ぐ。何束を重ねても、同時に動くのは l_スレッド数 まで
            var l_並列 = new ParallelOptions { MaxDegreeOfParallelism = l_スレッド数, TaskScheduler = new ConcurrentExclusiveSchedulerPair(TaskScheduler.Default, l_スレッド数).ConcurrentScheduler };
            Queue<Task<繋いだ束>> l_繋いでいる束 = new();
            var l_次の読み込み = Task.Run(() => Get_ペアの束(l_読み込み1, l_読み込み2));
            var l_Is読み終えた = false;
            try
            {
                while (true)
                {
                    while (!l_Is読み終えた && l_繋いでいる束.Count < C_先に繋ぐ束数)
                    {
                        var (l_順の束, l_逆の束) = l_次の読み込み.Result;
                        if (l_順の束.Length == 0)
                        {
                            l_Is読み終えた = true;
                            break;
                        }

                        l_次の読み込み = Task.Run(() => Get_ペアの束(l_読み込み1, l_読み込み2));
                        l_繋いでいる束.Enqueue(Task.Run(() => Get_繋いだ束(l_順の束.Length, l_並列, x => Get_合成配列_内訳つき(l_順の束[x], l_逆の束[x], p_kmerインデックス, p_k長, l_インサートサイズ, p_推定断片長下限, p_推定断片長上限, l_探索器), p_短縮器)));
                    }

                    if (!l_繋いでいる束.TryDequeue(out var l_先頭の束))
                    {
                        break;
                    }

                    var (l_統合結果群, l_窓の値群) = l_先頭の束.Result;
                    var l_件数 = l_統合結果群.Length;
                    l_総ペア数 += l_件数;

                    // 既に取り出したかは、前の束までをすべて取り出したあとに調べる (先に調べると、残る部分が変わる)
                    _ = Parallel.For(0, l_件数, new ParallelOptions { MaxDegreeOfParallelism = l_スレッド数 }, i =>
                    {
                        l_引き継ぎ群[i] = null;
                        if (l_統合結果群[i] is not { A_配列: { } l_合成, A_Is重なり結合: false } || p_短縮器?.Isすべて既出(l_窓の値群[i]) == true)
                        {
                            return;
                        }

                        var l_引き継ぎ = Get_引き継ぎ配列(l_合成, p_kmerインデックス, p_k長);
                        l_引き継ぎ群[i] = p_未観測の範囲?.Invoke(l_引き継ぎ.A_配列) is { } l_範囲 ? l_引き継ぎ with
                        {
                            A_未観測の連続範囲 = l_範囲
                        }

                        : l_引き継ぎ;
                    });
                    for (var l_件数の番号 = 0; l_件数の番号 < l_件数; l_件数の番号++)
                    {
                        l_曖昧で捨てた数 += l_統合結果群[l_件数の番号].A_曖昧で捨てた数;
                        if (l_統合結果群[l_件数の番号].A_配列 is not { } l_配列)
                        {
                            continue;
                        }

                        l_統合数++;
                        if (l_統合結果群[l_件数の番号].A_Is重なり結合)
                        {
                            l_重なり結合数++;
                            l_書き出し?.V_書き込み(FormattableString.Invariant($"@F{l_重なり結合数}"), l_配列, new string(C_合成リードのクオリティ, l_配列.Length));
                            continue;
                        }

                        if (l_引き継ぎ群[l_件数の番号] is not { } l_引き継ぎ)
                        {
                            continue;
                        }

                        if (p_短縮器 is null)
                        {
                            yield return l_引き継ぎ;
                            continue;
                        }

                        foreach (var l_部分 in p_短縮器.Get_新しい部分(l_引き継ぎ, l_窓の値群[l_件数の番号]))
                        {
                            yield return l_部分;
                        }
                    }

                    var l_区切り = (ulong)l_総ペア数 / Consts.進捗ログ間隔;
                    if (l_区切り > l_出力済みの区切り)
                    {
                        l_出力済みの区切り = l_区切り;
                        Logger.V_出力(メッセージID.SuperRead橋渡し進捗, l_総ペア数, l_統合数);
                    }
                }
            }
            finally
            {
                try
                {
                    Task.WaitAll([l_次の読み込み, .. l_繋いでいる束]);
                }
                catch (AggregateException)
                {
                }
            }

            p_統計.Value = new SuperRead統計(l_総ペア数, l_統合数, l_重なり結合数, l_曖昧で捨てた数);
        }

        /// <summary>
        /// 統合の内訳をログへ出力する
        /// </summary>
        /// <param name="p_統計">統合の内訳</param>
        public static void V_出力_統計(SuperRead統計 p_統計)
        {
            Logger.V_出力(メッセージID.SuperRead統計, p_統計.A_統合数, p_統計.A_総ペア数);
            Logger.V_出力(メッセージID.SuperRead統計_重なり, p_統計.A_重なり結合数, p_統計.A_橋渡し数);
            if (p_統計.A_曖昧で捨てた数 > 0)
            {
                Logger.V_出力(メッセージID.SuperRead統計_曖昧, p_統計.A_曖昧で捨てた数);
            }
        }

        /// <summary>
        /// 1 ペア分の統合を、どちらの手段で繋いだかと一緒に返す
        /// </summary>
        /// <param name="p_基準配列">read1 の配列</param>
        /// <param name="p_比較配列">read2 の配列</param>
        /// <param name="p_kmerインデックス">この k の信頼できる k-mer 集合</param>
        /// <param name="p_k長">この k の長さ</param>
        /// <param name="p_インサートサイズ">-i で指定されたインサートサイズ、未指定なら null</param>
        /// <param name="p_断片長下限">重なりを探す断片長の下限、分からなければ null</param>
        /// <param name="p_断片長上限">重なりを探す断片長の上限、分からなければ null</param>
        /// <param name="p_探索器">分岐の無い区間ごとに経路を探す探索器、null なら k-mer を 1 つずつ辿る</param>
        /// <returns>合成配列と、重なりで繋いだかどうか、重なりが曖昧で捨てた数</returns>
        public static (string? A_配列, bool A_Is重なり結合, int A_曖昧で捨てた数) Get_合成配列_内訳つき(string p_基準配列, string p_比較配列, TrustedKmerIndex p_kmerインデックス, int p_k長, int? p_インサートサイズ, int? p_断片長下限 = null, int? p_断片長上限 = null, UnitigPathFinder? p_探索器 = null)
        {
            var l_曖昧 = 0;
            if (Get_重なりで結合(p_基準配列, p_比較配列, p_kmerインデックス, p_k長, ref l_曖昧, p_断片長下限, p_断片長上限) is { } l_重なり結合)
            {
                return (l_重なり結合, true, 0);
            }

            return (Get_橋渡しで結合(p_基準配列, p_比較配列, p_kmerインデックス, p_k長, p_インサートサイズ, p_探索器), false, l_曖昧);
        }

        #endregion

        #region テストメソッド

        /// <summary>
        /// 1 ペア分の統合を試みる
        /// </summary>
        /// <param name="p_基準配列">read1 の配列</param>
        /// <param name="p_比較配列">read2 の配列</param>
        /// <param name="p_kmerインデックス">この k の信頼できる k-mer 集合</param>
        /// <param name="p_k長">この k の長さ</param>
        /// <param name="p_インサートサイズ">-i で指定されたインサートサイズ、未指定なら null</param>
        /// <returns>合成配列、統合できなかった場合は null</returns>
        public static string? Get_合成配列(string p_基準配列, string p_比較配列, TrustedKmerIndex p_kmerインデックス, int p_k長, int? p_インサートサイズ = null)
        {
            return Get_合成配列_内訳つき(p_基準配列, p_比較配列, p_kmerインデックス, p_k長, p_インサートサイズ).A_配列;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// この k の k-mer 集合を分岐の無い区間にまとめた探索器を作る
        /// </summary>
        /// <param name="p_kmerインデックス">この k の信頼できる k-mer 集合</param>
        /// <param name="p_k長">この k の長さ</param>
        /// <param name="p_スレッド数">並べるスレッド数</param>
        /// <returns>扱えない k なら null</returns>
        private static UnitigPathFinder? Get_探索器(TrustedKmerIndex p_kmerインデックス, int p_k長, int p_スレッド数)
        {
            if (!UnitigPathFinder.Is対応(p_k長))
            {
                return null;
            }

            using var l_計測 = new StageTimer($"superread-graph k={p_k長}");
            return UnitigPathFinder.Get_探索器(p_kmerインデックス, p_kmerインデックス.Get_信頼パック値一覧(), p_k長, p_スレッド数);
        }

        /// <summary>
        /// read1 と RC (read2) の重なりから断片を復元する
        /// </summary>
        /// <param name="p_基準配列">read1 の配列</param>
        /// <param name="p_比較配列">read2 の配列</param>
        /// <param name="p_kmerインデックス">この k の信頼できる k-mer 集合</param>
        /// <param name="p_k長">この k の長さ</param>
        /// <param name="p_曖昧で捨てた数">重なりが一つに定まらず捨てた数、該当すれば 1 加算する</param>
        /// <param name="p_断片長下限">重なりを探す断片長の下限、分からなければ null</param>
        /// <param name="p_断片長上限">重なりを探す断片長の上限、分からなければ null</param>
        /// <returns>復元した断片<br/> 重なりが見つからない (断片がリード長の 2 倍を超える) 場合と、繋いでも伸びない場合は null</returns>
        private static string? Get_重なりで結合(string p_基準配列, string p_比較配列, TrustedKmerIndex p_kmerインデックス, int p_k長, ref int p_曖昧で捨てた数, int? p_断片長下限 = null, int? p_断片長上限 = null)
        {
            var l_RC比較配列 = Util.V_逆相補_曖昧塩基あり(p_比較配列);
            var l_最小オフセット = p_断片長下限 is { } l_下限 ? l_下限 - p_比較配列.Length : (int?)null;
            var l_最大オフセット = p_断片長上限 is { } l_上限 ? l_上限 - p_比較配列.Length : (int?)null;
            var l_重なり = Preprocessor.Get_最適オーバーラップ(Util.V_変換_塩基列(p_基準配列), Util.V_変換_塩基列(l_RC比較配列), C_ペア結合の最小重なり長, C_ペア結合の許容不一致率, out var l_対抗馬があるか, l_最小オフセット, l_最大オフセット);
            if (l_重なり is not { } l_位置合わせ || l_位置合わせ.A_offset < 0)
            {
                return null;
            }

            if (l_対抗馬があるか)
            {
                p_曖昧で捨てた数++;
                return null;
            }

            var l_フラグメント長 = l_位置合わせ.A_offset + p_比較配列.Length;
            if (l_フラグメント長 <= p_基準配列.Length)
            {
                return null;
            }

            var l_合成 = p_基準配列 + l_RC比較配列[(p_基準配列.Length - l_位置合わせ.A_offset)..];
            return l_合成.Length >= p_k長 && Has継ぎ目支持(l_合成, p_基準配列.Length, p_kmerインデックス, p_k長) ? l_合成 : null;
        }

        /// <summary>
        /// 合成配列の継ぎ目 (read1 から RC (read2) へ切り替わる位置) を跨ぐ k-mer が、信頼できる k-mer 集合に入っているか
        /// </summary>
        /// <param name="p_合成">継ぎ目を含む合成配列</param>
        /// <param name="p_継ぎ目">read1 から RC (read2) へ切り替わる位置</param>
        /// <param name="p_kmerインデックス">この k の信頼できる k-mer 集合</param>
        /// <param name="p_k長">この k の長さ</param>
        /// <returns>継ぎ目を跨ぐ k-mer がすべて集合にあれば true</returns>
        private static bool Has継ぎ目支持(string p_合成, int p_継ぎ目, TrustedKmerIndex p_kmerインデックス, int p_k長)
        {
            var l_開始 = Math.Max(0, p_継ぎ目 - p_k長 + 1);
            var l_終了 = Math.Min(p_継ぎ目, p_合成.Length - p_k長);
            var l_塩基列 = Util.V_変換_塩基列(p_合成);
            for (var l_位置 = l_開始; l_位置 <= l_終了; l_位置++)
            {
                var l_kmer = l_塩基列.AsSpan(l_位置, p_k長);
                if (l_kmer.IndexOf(Consts.無効な塩基) >= 0 || !p_kmerインデックス.Haskmer(l_kmer))
                {
                    return false;
                }
            }

            return true;
        }

        /// <summary>
        /// read1 の末尾 k-mer から RC (read2) の先頭 k-mer まで、信頼できる k-mer 集合の中で経路を探して繋ぐ
        /// </summary>
        /// <param name="p_基準配列">read1 の配列</param>
        /// <param name="p_比較配列">read2 の配列</param>
        /// <param name="p_kmerインデックス">この k の信頼できる k-mer 集合</param>
        /// <param name="p_k長">この k の長さ</param>
        /// <param name="p_インサートサイズ">-i で指定されたインサートサイズ、未指定なら null</param>
        /// <param name="p_探索器">分岐の無い区間ごとに経路を探す探索器、null なら k-mer を 1 つずつ辿る</param>
        /// <returns>繋いだ配列<br/> どちらかの端の k-mer が集合に無い、あるいは経路が一意に定まらない場合は null</returns>
        private static string? Get_橋渡しで結合(string p_基準配列, string p_比較配列, TrustedKmerIndex p_kmerインデックス, int p_k長, int? p_インサートサイズ, UnitigPathFinder? p_探索器)
        {
            if (p_基準配列.Length < p_k長 || p_比較配列.Length < p_k長)
            {
                return null;
            }

            var l_最大長 = Get_橋渡し長上限(p_基準配列.Length, p_比較配列.Length, p_インサートサイズ);
            if (l_最大長 < 0)
            {
                return null;
            }

            var l_左のkmer = Util.V_変換_塩基列(p_基準配列[^p_k長..]);
            if (Array.IndexOf(l_左のkmer, Consts.無効な塩基) >= 0 || !p_kmerインデックス.Haskmer(l_左のkmer))
            {
                return null;
            }

            var l_目標kmer = Util.V_変換_塩基列(Util.V_逆相補_曖昧塩基あり(p_比較配列[^p_k長..]));
            if (Array.IndexOf(l_目標kmer, Consts.無効な塩基) >= 0 || !p_kmerインデックス.Haskmer(l_目標kmer))
            {
                return null;
            }

            if (Util.V_変換_塩基列(p_基準配列).AsSpan().IndexOf(l_目標kmer) >= 0)
            {
                return null;
            }

            if (p_探索器 is not null)
            {
                return p_探索器.Get_経路(l_左のkmer, l_目標kmer, l_最大長, C_橋渡しの状態数上限) is { } l_埋める配列 ? p_基準配列 + l_埋める配列 + Util.V_逆相補_曖昧塩基あり(p_比較配列) : null;
            }

            var (l_橋渡し配列, l_判定) = ConstrainedPathFinder.Get_経路(l_左のkmer, l_目標kmer, p_最小長: 0, p_最大長: l_最大長, p_kmerインデックス, p_k長, C_橋渡しの状態数上限);
            return l_判定 == ギャップ充填判定.充填済み ? p_基準配列 + l_橋渡し配列 + Util.V_逆相補_曖昧塩基あり(p_比較配列) : null;
        }

        /// <summary>
        /// このペアで探索してよい橋渡し長の上限
        /// </summary>
        /// <param name="p_基準長">read1 の長さ</param>
        /// <param name="p_比較長">read2 の長さ</param>
        /// <param name="p_インサートサイズ">-i で指定されたインサートサイズ、未指定なら null</param>
        /// <returns>探索してよい橋渡し長の上限</returns>
        private static int Get_橋渡し長上限(int p_基準長, int p_比較長, int? p_インサートサイズ)
        {
            if (p_インサートサイズ is not { } l_インサートサイズ)
            {
                return C_橋渡し長の上限;
            }

            var l_見積もり = (int)(l_インサートサイズ * C_インサートサイズの許容比) - p_基準長 - p_比較長;
            return Math.Min(C_橋渡し長の上限, l_見積もり);
        }

        /// <summary>
        /// 束のペアを並列に繋ぎ、橋渡しで繋いだものは窓の値も求める
        /// </summary>
        /// <param name="p_件数">束のペアの数</param>
        /// <param name="p_並列">並列に流すときの決まり</param>
        /// <param name="p_繋ぎ方">束の中の番号から、合成配列と内訳を求める処理</param>
        /// <param name="p_短縮器">窓の値を求めるもの、null なら求めない</param>
        /// <returns>繋いだ結果</returns>
        private static 繋いだ束 Get_繋いだ束(int p_件数, ParallelOptions p_並列, Func<int, (string? A_配列, bool A_Is重なり結合, int A_曖昧で捨てた数)> p_繋ぎ方, SuperReadTrimmer? p_短縮器)
        {
            var l_統合結果群 = new (string? A_配列, bool A_Is重なり結合, int A_曖昧で捨てた数)[p_件数];
            var l_窓の値群 = new ulong[p_件数][];
            _ = Parallel.For(0, l_統合結果群.Length, p_並列, i =>
            {
                l_統合結果群[i] = p_繋ぎ方(i);
                l_窓の値群[i] = l_統合結果群[i] is { A_配列: { } l_合成, A_Is重なり結合: false } ? p_短縮器?.Get_窓の値(l_合成) ?? [] : [];
            });
            return new 繋いだ束(l_統合結果群, l_窓の値群);
        }

        /// <summary>
        /// read1/read2 の配列をバッチサイズぶん読み込む
        /// </summary>
        /// <param name="p_読み込み1">read1 の読み込み</param>
        /// <param name="p_読み込み2">read2 の読み込み</param>
        /// <returns>読み込んだ配列の組、読み終えていれば空</returns>
        private static (string[] A_順リード配列群, string[] A_逆リード配列群) Get_ペアの束(IEnumerator<string> p_読み込み1, IEnumerator<string> p_読み込み2)
        {
            var l_読み込み1 = Task.Run(() => Get_配列の束(p_読み込み1));
            var l_比較配列群 = Get_配列の束(p_読み込み2);
            var l_基準配列群 = l_読み込み1.Result;
            return l_基準配列群.Count != l_比較配列群.Count ? throw new InvalidDataException($"ペアのリードの本数が違う (read1 の束 {l_基準配列群.Count} 本、read2 の束 {l_比較配列群.Count} 本)。") : ([.. l_基準配列群], [.. l_比較配列群]);
        }

        /// <summary>
        /// 1 本のファイルからバッチサイズぶんの配列を読み込む
        /// </summary>
        /// <param name="p_読み込み">読み込み</param>
        /// <returns>読み込んだ配列</returns>
        private static List<string> Get_配列の束(IEnumerator<string> p_読み込み)
        {
            List<string> l_束 = new(C_バッチサイズ);
            while (l_束.Count < C_バッチサイズ && p_読み込み.MoveNext())
            {
                l_束.Add(p_読み込み.Current);
            }

            return l_束;
        }

        /// <summary>
        /// 合成配列を、位置ごとのカバレッジ付きの引き継ぎ配列にする
        /// </summary>
        /// <param name="p_配列">合成配列</param>
        /// <param name="p_kmerインデックス">この k の信頼できる k-mer 集合</param>
        /// <param name="p_k長">この k の長さ</param>
        /// <returns>次の k へ渡す引き継ぎ配列</returns>
        private static 引き継ぎ配列 Get_引き継ぎ配列(string p_配列, TrustedKmerIndex p_kmerインデックス, int p_k長)
        {
            return new 引き継ぎ配列(p_配列, SequenceKmerScanner.Get_カバレッジ列(p_kmerインデックス, p_配列), p_k長);
        }

        /// <summary>
        /// 繋いだ束の結果
        /// </summary>
        /// <param name="A_統合結果群">ペアごとの、合成配列と内訳</param>
        /// <param name="A_窓の値群">ペアごとの、橋渡しで繋いだ合成配列の窓の値 (ほかは空)</param>
        private sealed record 繋いだ束((string? A_配列, bool A_Is重なり結合, int A_曖昧で捨てた数)[] A_統合結果群, ulong[][] A_窓の値群);

        #endregion
    }
}
