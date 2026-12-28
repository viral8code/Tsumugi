using Tsumugi.Commons;
using Tsumugi.Cores.Pipeline;
using Tsumugi.Models.Foundation;
using Tsumugi.Models.Scaffolding;
using Tsumugi.Utilities;

namespace Tsumugi.Cores.Scaffolding
{
    /// <summary>
    /// 最後まで残った N の列を、両側の片の周りのリード (組の相手を含む) の、同じ塩基の連なりを 1 文字に畳んだ de Bruijn グラフの道で埋める<br/>
    /// Illumina の誤りは連なりの長さに集まるので、そのままの k-mer では道が切れる領域でも、畳むと道が繋がる<br/>
    /// k と条件を変えて道を探し、いちばん多くの組み合わせで一致した道を採る
    /// </summary>
    internal static class CompressedPathGapFiller
    {
        #region 定数

        /// <summary>
        /// 両側の片として見る長さの上限
        /// </summary>
        private const int C_片の長さ = 300;

        /// <summary>
        /// 両側の片がこれより短い N の列は対象にしない
        /// </summary>
        private const int C_片の最短長 = 60;

        /// <summary>
        /// リードを集める種の長さ
        /// </summary>
        private const int C_種長 = 21;

        /// <summary>
        /// 種を取る、片の N の列側の長さ
        /// </summary>
        private const int C_種を取る長さ = 150;

        /// <summary>
        /// 1 つの N の列に集めるリードの組の上限 (読み込み順)
        /// </summary>
        private const int C_集める組の上限 = 3_000;

        /// <summary>
        /// リードを 1 回読む間に扱う N の列の数の上限
        /// </summary>
        private const int C_一度に扱う数 = 2_000;

        /// <summary>
        /// 種の照合を並列にする 1 まとまりの組の数
        /// </summary>
        private const int C_照合のバッチサイズ = 16_384;

        /// <summary>
        /// 道の長さの上限に足す、間の見積もりの倍率
        /// </summary>
        private const double C_見積もりの倍率 = 1.2D;

        /// <summary>
        /// 道の長さの上限に足す余裕
        /// </summary>
        private const int C_長さの余裕 = 500;

        /// <summary>
        /// 道の長さの上限に使う、間の見積もりの下限
        /// </summary>
        private const int C_見積もりの下限 = 10;

        /// <summary>
        /// 道が 2 本以上のとき、最も支えのある道の支えが次点の何倍以上なら採るか
        /// </summary>
        private const int C_支えの優勢比 = 3;

        /// <summary>
        /// 候補の間で、片に対する長さの増減がこれより大きく違えば食い違うとする
        /// </summary>
        private const int C_食い違うとする差 = 20;

        /// <summary>
        /// 長さの増減が N の数に合うとする差の下限
        /// </summary>
        private const int C_合うとする差の下限 = 5;

        /// <summary>
        /// 長さの増減が N の数に合うとする差の、N の数に対する割る数
        /// </summary>
        private const int C_合うとする差の割る数 = 10;

        /// <summary>
        /// 組の向きが隣り合うと言った N の列で、道の分かれの比がこれ以上なら見送る
        /// </summary>
        private const double C_見送る分かれの比 = 1D;

        /// <summary>
        /// 分かれを調べる、置き換える区間の外側の長さ
        /// </summary>
        private const int C_分かれを調べる外側の長さ = 150;

        /// <summary>
        /// 道を探す k (畳んだ文字数)、大きいものから
        /// </summary>
        private static readonly int[] C_k長群 = [81, 71, 65, 61, 55, 51, 45, 41, 37, 33, 31, 29, 27, 25, 23, 21, 19, 17, 15];

        /// <summary>
        /// 道を探す条件 (両側の片の端から捨てる連なりの数・辿る辺に要る数・分かれの中の最多に対する割合)、前から順に試す
        /// </summary>
        private static readonly (int A_捨てる数, int A_下限, double A_割合)[] C_条件群 = [(6, 2, 0.15D), (20, 2, 0.15D), (45, 2, 0.15D), (75, 2, 0.15D), (6, 3, 0.3D), (20, 3, 0.3D), (45, 3, 0.3D), (2, 2, 0.05D), (20, 2, 0.05D)];

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 配列群の N の列を、連なりを畳んだリードの道で埋める
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <param name="p_ペア群">リードの組を流す関数 (対象があるときだけ呼ぶ)</param>
        /// <param name="p_統計">結果の統計</param>
        /// <param name="p_埋めた番号">FASTA の ID 行ごとの、埋めた N の列の番号 (埋める前の配列での番号)</param>
        /// <returns>埋めた後の配列の ID と配列 (順と ID は入力のまま)</returns>
        public static List<(string A_ID, string A_配列)> Get_埋めた配列群(IReadOnlyList<(string A_ID, string A_配列)> p_配列群, Func<IEnumerable<(string A_順リード, string A_逆リード)>> p_ペア群, out 畳んだ道で埋めた統計 p_統計, out Dictionary<string, HashSet<int>> p_埋めた番号)
        {
            var l_隙間群 = Get_隙間群(p_配列群);
            var l_埋め方群 = new 畳んだ道の候補?[l_隙間群.Count];
            var l_Is見送り = new bool[l_隙間群.Count];
            var l_並列設定 = new ParallelOptions
            {
                MaxDegreeOfParallelism = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数)
            };
            for (var l_始め = 0; l_始め < l_隙間群.Count; l_始め += C_一度に扱う数)
            {
                var l_一群 = l_隙間群.GetRange(l_始め, Math.Min(C_一度に扱う数, l_隙間群.Count - l_始め));
                var l_リード群 = Get_周りのリード群<byte[]>(l_一群, p_ペア群(), 畳んだkmerグラフ.V_追加_詰めたリード, l_並列設定);
                var l_始めの番号 = l_始め;
                _ = Parallel.For(0, l_一群.Count, l_並列設定, static () => new Dictionary<ulong, int>(), (j, _, l_作業用) =>
                {
                    l_埋め方群[l_始めの番号 + j] = Get_埋め方(l_一群[j], l_リード群[j], l_作業用, out l_Is見送り[l_始めの番号 + j]);
                    l_リード群[j] = [];
                    return l_作業用;
                }, static _ => { });
            }

            var l_結果 = Get_書き換えた配列群(p_配列群, l_隙間群, l_埋め方群, メッセージID.畳んだ道で埋めたNの列の内訳, out p_埋めた番号);
            var l_埋めた数 = p_埋めた番号.Sum(static x => x.Value.Count);
            var l_見送った数 = l_Is見送り.Count(static x => x);
            p_統計 = new 畳んだ道で埋めた統計(l_隙間群.Count, l_埋めた数, l_埋め方群.Count(static x => x is null) - l_見送った数, l_見送った数);
            return l_結果;
        }

        /// <summary>
        /// 両側の片が十分に長い N の列を、配列の順・位置の順に集める
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <returns>N の列の一覧</returns>
        public static List<畳んだ隙間> Get_隙間群(IReadOnlyList<(string A_ID, string A_配列)> p_配列群)
        {
            List<畳んだ隙間> l_結果 = [];
            for (var l_配列番号 = 0; l_配列番号 < p_配列群.Count; l_配列番号++)
            {
                var l_配列 = p_配列群[l_配列番号].A_配列;
                var l_列群 = Util.Get_Nの列群(l_配列);
                for (var l_列番号 = 0; l_列番号 < l_列群.Count; l_列番号++)
                {
                    var (l_始め, l_終わり) = l_列群[l_列番号];
                    var l_左の始め = Math.Max(l_列番号 > 0 ? l_列群[l_列番号 - 1].A_終わり : 0, l_始め - C_片の長さ);
                    var l_右の終わり = Math.Min(l_列番号 + 1 < l_列群.Count ? l_列群[l_列番号 + 1].A_始め : l_配列.Length, l_終わり + C_片の長さ);
                    if (l_終わり - l_始め <= JunctionConsensusFiller.C_対象のNの長さ上限 && l_始め - l_左の始め >= C_片の最短長 && l_右の終わり - l_終わり >= C_片の最短長)
                    {
                        l_結果.Add(new 畳んだ隙間(l_配列番号, l_列番号, l_始め, l_終わり, l_配列[l_左の始め..l_始め].ToUpperInvariant(), l_配列[l_終わり..l_右の終わり].ToUpperInvariant()));
                    }
                }
            }

            return l_結果;
        }

        /// <summary>
        /// リードの組を 1 回読み、どちらかが片の種を持つ組の両方を、N の列ごとに集める
        /// </summary>
        /// <typeparam name="T">集めるときのリードの形</typeparam>
        /// <param name="p_隙間群">N の列の一覧</param>
        /// <param name="p_ペア群">リードの組</param>
        /// <param name="p_足し方">リードを集める形にして足す関数</param>
        /// <param name="p_並列設定">並列の設定</param>
        /// <returns>N の列ごとのリード</returns>
        public static List<T>[] Get_周りのリード群<T>(IReadOnlyList<畳んだ隙間> p_隙間群, IEnumerable<(string A_順リード, string A_逆リード)> p_ペア群, Action<string, List<T>> p_足し方, ParallelOptions p_並列設定)
        {
            var l_種表 = Get_集める種表(p_隙間群);
            var l_リード群 = Enumerable.Range(0, p_隙間群.Count).Select(static _ => new List<T>()).ToArray();
            var l_組の数 = new int[p_隙間群.Count];
            var l_バッチ = new List<(string A_順リード, string A_逆リード)>(C_照合のバッチサイズ);
            foreach (var l_組 in p_ペア群)
            {
                l_バッチ.Add(l_組);
                if (l_バッチ.Count == C_照合のバッチサイズ)
                {
                    V_振り分け(l_バッチ, l_種表, l_リード群, l_組の数, p_足し方, p_並列設定);
                    l_バッチ.Clear();
                }
            }

            V_振り分け(l_バッチ, l_種表, l_リード群, l_組の数, p_足し方, p_並列設定);
            return l_リード群;
        }

        /// <summary>
        /// 採った候補を配列に当てる (前の N の列で置き換えた所と重なるものは当てない)
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <param name="p_隙間群">N の列の一覧 (配列の順・位置の順)</param>
        /// <param name="p_埋め方群">N の列ごとの候補</param>
        /// <param name="p_内訳">当てた N の列ごとに出すログの文言</param>
        /// <param name="p_埋めた番号">FASTA の ID 行ごとの、当てた N の列の番号</param>
        /// <returns>書き換えた配列の ID と配列</returns>
        public static List<(string A_ID, string A_配列)> Get_書き換えた配列群(IReadOnlyList<(string A_ID, string A_配列)> p_配列群, IReadOnlyList<畳んだ隙間> p_隙間群, 畳んだ道の候補?[] p_埋め方群, メッセージID p_内訳, out Dictionary<string, HashSet<int>> p_埋めた番号)
        {
            p_埋めた番号 = [];
            var l_配列ごと = Enumerable.Range(0, p_隙間群.Count).Where(x => p_埋め方群[x] is not null).GroupBy(x => p_隙間群[x].A_配列番号).ToDictionary(static x => x.Key, static x => x.ToList());
            List<(string A_ID, string A_配列)> l_結果 = [];
            for (var l_配列番号 = 0; l_配列番号 < p_配列群.Count; l_配列番号++)
            {
                var (l_ID, l_配列) = p_配列群[l_配列番号];
                if (!l_配列ごと.TryGetValue(l_配列番号, out var l_番号群))
                {
                    l_結果.Add((l_ID, l_配列));
                    continue;
                }

                var l_出力 = new System.Text.StringBuilder(l_配列.Length);
                var l_次の始め = 0;
                foreach (var l_番号 in l_番号群)
                {
                    var l_隙間 = p_隙間群[l_番号];
                    var l_候補 = p_埋め方群[l_番号]!.Value;
                    var l_左の終わり = l_隙間.A_始め - l_隙間.A_左の片.Length + l_候補.A_頭の長さ;
                    var l_右の始め = l_隙間.A_終わり + l_隙間.A_右の片.Length - l_候補.A_尾の長さ;
                    if (l_左の終わり < l_次の始め || l_右の始め < l_左の終わり)
                    {
                        continue;
                    }

                    _ = l_出力.Append(l_配列, l_次の始め, l_左の終わり - l_次の始め).Append(l_候補.A_中);
                    l_次の始め = l_右の始め;
                    if (!p_埋めた番号.TryGetValue(l_ID, out var l_埋めた))
                    {
                        l_埋めた = [];
                        p_埋めた番号[l_ID] = l_埋めた;
                    }

                    _ = l_埋めた.Add(l_隙間.A_列番号);
                    Logger.V_出力(p_内訳, l_ID, l_隙間.A_始め, l_隙間.A_終わり - l_隙間.A_始め, l_候補.A_全体.Length - l_隙間.A_左の片.Length - l_隙間.A_右の片.Length, l_候補.A_k長);
                }

                l_結果.Add((l_ID, l_出力.Append(l_配列, l_次の始め, l_配列.Length - l_次の始め).ToString()));
            }

            return l_結果;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 両側の片の N の列側から、種の正準キーと、それを持つ N の列の番号の表を作る<br/>
        /// いくつもの N の列にある種は、最初の列だけに割り当てる<br/>反復の種で、ほかの列の固有のリードが上限の外に押し出されないようにする
        /// </summary>
        /// <param name="p_隙間群">N の列の一覧</param>
        /// <returns>表</returns>
        private static Dictionary<UInt128, int> Get_集める種表(IReadOnlyList<畳んだ隙間> p_隙間群)
        {
            Dictionary<UInt128, int> l_表 = [];
            for (var l_番号 = 0; l_番号 < p_隙間群.Count; l_番号++)
            {
                var l_左 = p_隙間群[l_番号].A_左の片;
                var l_右 = p_隙間群[l_番号].A_右の片;
                foreach (var l_窓 in new[] { l_左[Math.Max(0, l_左.Length - C_種を取る長さ)..], l_右[..Math.Min(l_右.Length, C_種を取る長さ)], })
                {
                    var l_転がし = new RollingKmer(C_種長);
                    foreach (var l_塩基 in l_窓)
                    {
                        if (l_転がし.Is成功_追加(l_塩基, out var l_キー))
                        {
                            _ = l_表.TryAdd(l_キー.A_下位, l_番号);
                        }
                    }
                }
            }

            return l_表;
        }

        /// <summary>
        /// 1 まとまりの組の種の照合を並列に行い、当たった N の列へ読み込み順に足す
        /// </summary>
        /// <typeparam name="T">集めるときのリードの形</typeparam>
        /// <param name="p_バッチ">リードの組</param>
        /// <param name="p_種表">種の正準キーから N の列の番号を引く表</param>
        /// <param name="p_リード群">N の列ごとのリード (足す先)</param>
        /// <param name="p_組の数">N の列ごとの、集めた組の数</param>
        /// <param name="p_足し方">リードを集める形にして足す関数</param>
        /// <param name="p_並列設定">並列の設定</param>
        private static void V_振り分け<T>(List<(string A_順リード, string A_逆リード)> p_バッチ, Dictionary<UInt128, int> p_種表, List<T>[] p_リード群, int[] p_組の数, Action<string, List<T>> p_足し方, ParallelOptions p_並列設定)
        {
            var l_当たり群 = new HashSet<int>?[p_バッチ.Count];
            _ = Parallel.For(0, p_バッチ.Count, p_並列設定, i =>
            {
                V_当てる(p_バッチ[i].A_順リード, p_種表, ref l_当たり群[i]);
                V_当てる(p_バッチ[i].A_逆リード, p_種表, ref l_当たり群[i]);
            });
            List<T> l_足す群 = [];
            for (var l_バッチの番号 = 0; l_バッチの番号 < p_バッチ.Count; l_バッチの番号++)
            {
                if (l_当たり群[l_バッチの番号] is not { } l_番号群)
                {
                    continue;
                }

                l_足す群.Clear();
                p_足し方(p_バッチ[l_バッチの番号].A_順リード, l_足す群);
                p_足し方(p_バッチ[l_バッチの番号].A_逆リード, l_足す群);
                foreach (var l_番号 in l_番号群)
                {
                    if (p_組の数[l_番号] < C_集める組の上限)
                    {
                        p_組の数[l_番号]++;
                        p_リード群[l_番号].AddRange(l_足す群);
                    }
                }
            }
        }

        /// <summary>
        /// リードの種が当たる N の列の番号を足す
        /// </summary>
        /// <param name="p_リード">リードの配列</param>
        /// <param name="p_種表">種の正準キーから N の列の番号を引く表</param>
        /// <param name="p_当たり">当たった番号 (足す先、無ければ作る)</param>
        private static void V_当てる(string p_リード, Dictionary<UInt128, int> p_種表, ref HashSet<int>? p_当たり)
        {
            var l_転がし = new RollingKmer(C_種長);
            foreach (var l_塩基 in p_リード)
            {
                if (l_転がし.Is成功_追加(l_塩基, out var l_キー) && p_種表.TryGetValue(l_キー.A_下位, out var l_番号))
                {
                    p_当たり ??= [];
                    _ = p_当たり.Add(l_番号);
                }
            }
        }

        /// <summary>
        /// k と条件を変えて道の候補を集め、いちばん多く一致した候補を採る<br/>
        /// N の数が間の見積もりで、候補の長さが食い違うときは、N の数に合う候補を採る<br/>
        /// 組が隣り合うと言った N の列 (N の数が <see cref="PairBridgeFiller.C_隣り合う組のNの数"/>) は、道の途中に強い分かれがあれば見送る
        /// </summary>
        /// <param name="p_隙間">N の列と両側の片</param>
        /// <param name="p_リード群">詰めたリード</param>
        /// <param name="p_作業用">数える辞書</param>
        /// <param name="p_Is見送り">分かれで見送ったか</param>
        /// <returns>採る候補、無ければ null</returns>
        private static 畳んだ道の候補? Get_埋め方(畳んだ隙間 p_隙間, IReadOnlyList<byte[]> p_リード群, Dictionary<ulong, int> p_作業用, out bool p_Is見送り)
        {
            p_Is見送り = false;
            var l_左 = 畳んだkmerグラフ.Get_畳んだ配列(p_隙間.A_左の片);
            var l_右 = 畳んだkmerグラフ.Get_畳んだ配列(p_隙間.A_右の片);
            var l_Nの数 = p_隙間.A_終わり - p_隙間.A_始め;
            List<畳んだ道の候補> l_候補群 = [];
            foreach (var l_k長 in C_k長群)
            {
                if (Math.Min(l_左.A_塩基.Length, l_右.A_塩基.Length) < l_k長 + C_条件群.Min(static x => x.A_捨てる数) + 2)
                {
                    continue;
                }

                var l_グラフ = new 畳んだkmerグラフ(p_リード群, l_k長, p_作業用);
                foreach (var (l_捨てる数, l_下限, l_割合) in C_条件群)
                {
                    if (Get_候補(p_隙間, l_左, l_右, l_グラフ, l_k長, l_捨てる数, l_下限, l_割合) is { } l_候補)
                    {
                        l_候補群.Add(l_候補);
                        break;
                    }
                }
            }

            if (l_候補群.Count == 0)
            {
                return null;
            }

            var l_選んだ = l_候補群.GroupBy(static x => x.A_全体, StringComparer.Ordinal).OrderByDescending(static x => x.Count()).First().First();
            var l_Is見積もり = l_Nの数 != FinalAssemblyPipeline.C_長さ不明のギャップ長 && l_Nの数 != PairBridgeFiller.C_隣り合う組のNの数;
            var l_片の長さ = p_隙間.A_左の片.Length + p_隙間.A_右の片.Length;
            if (l_Is見積もり && l_候補群.Max(static x => x.A_全体.Length) - l_候補群.Min(static x => x.A_全体.Length) > C_食い違うとする差)
            {
                var l_許す差 = Math.Max(C_合うとする差の下限, l_Nの数 / C_合うとする差の割る数);
                foreach (var l_候補 in l_候補群)
                {
                    if (Math.Abs(l_候補.A_全体.Length - l_片の長さ - l_Nの数) <= l_許す差)
                    {
                        l_選んだ = l_候補;
                        break;
                    }
                }
            }

            if (l_Nの数 == PairBridgeFiller.C_隣り合う組のNの数)
            {
                var l_区間の始め = Math.Max(0, l_選んだ.A_頭の長さ - C_分かれを調べる外側の長さ);
                var l_区間の終わり = Math.Min(l_選んだ.A_全体.Length, l_選んだ.A_頭の長さ + l_選んだ.A_中.Length + C_分かれを調べる外側の長さ);
                var l_区間 = 畳んだkmerグラフ.Get_畳んだ配列(l_選んだ.A_全体[l_区間の始め..l_区間の終わり]);
                if (new 畳んだkmerグラフ(p_リード群, l_選んだ.A_k長, p_作業用).Get_分かれの比(l_区間.A_塩基) >= C_見送る分かれの比)
                {
                    p_Is見送り = true;
                    return null;
                }
            }

            return l_選んだ;
        }

        /// <summary>
        /// 両側の片の端から連なりを捨て、残った端の k-mer の間の道を探して候補を作る
        /// </summary>
        /// <param name="p_隙間">N の列と両側の片</param>
        /// <param name="p_左">畳んだ左の片</param>
        /// <param name="p_右">畳んだ右の片</param>
        /// <param name="p_グラフ">グラフ</param>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_捨てる数">両側の片の端から捨てる連なりの数</param>
        /// <param name="p_下限">辿る辺に要る数</param>
        /// <param name="p_割合">分かれの中の最多に対する割合</param>
        /// <returns>候補、道が 1 本に決まらなければ null</returns>
        private static 畳んだ道の候補? Get_候補(畳んだ隙間 p_隙間, 畳んだ配列 p_左, 畳んだ配列 p_右, 畳んだkmerグラフ p_グラフ, int p_k長, int p_捨てる数, int p_下限, double p_割合)
        {
            if (Math.Min(p_左.A_塩基.Length, p_右.A_塩基.Length) < p_k長 + p_捨てる数 + 2)
            {
                return null;
            }

            var l_左の残り = p_左.A_塩基.Length - p_捨てる数 - p_k長;
            var l_右の始まり = p_捨てる数 + p_k長;
            var l_見積もり = Math.Max(p_隙間.A_終わり - p_隙間.A_始め, C_見積もりの下限);
            var l_上限 = (int)((2 * p_捨てる数) + (l_見積もり * C_見積もりの倍率) + C_長さの余裕) + p_k長;
            var l_道群 = p_グラフ.Get_道群(p_左.A_塩基.AsSpan(l_左の残り, p_k長), p_右.A_塩基.AsSpan(p_捨てる数, p_k長), l_上限, p_下限, p_割合);
            if (l_道群 is null || l_道群.Count == 0)
            {
                return null;
            }

            var l_道 = l_道群[0];
            if (l_道群.Count > 1)
            {
                var l_支え群 = l_道群.Select(x => (A_支え: p_グラフ.Get_支え(x), A_道: x)).OrderByDescending(static x => x.A_支え).ToList();
                if (l_支え群[0].A_支え < C_支えの優勢比 * l_支え群[1].A_支え)
                {
                    return null;
                }

                l_道 = l_支え群[0].A_道;
            }

            var l_長さ群 = p_グラフ.Get_連なりの長さ群(l_道, p_左.A_長さ.AsSpan(l_左の残り, p_k長), p_右.A_長さ.AsSpan(p_捨てる数, p_k長));
            var l_中 = 畳んだkmerグラフ.Get_展開した配列(l_道, l_長さ群);
            var l_頭の長さ = p_左.A_長さ.AsSpan(0, l_左の残り).ToArray().Sum();
            var l_尾の長さ = p_右.A_長さ.AsSpan(l_右の始まり).ToArray().Sum();
            var l_全体 = string.Concat(p_隙間.A_左の片.AsSpan(0, l_頭の長さ), l_中, p_隙間.A_右の片.AsSpan(p_隙間.A_右の片.Length - l_尾の長さ));
            return new 畳んだ道の候補(p_k長, l_頭の長さ, l_中, l_尾の長さ, l_全体);
        }

        #endregion
    }
}
