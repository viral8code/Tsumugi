using Tsumugi.Commons;
using Tsumugi.Cores.Pipeline;
using Tsumugi.Models.Foundation;
using Tsumugi.Models.Scaffolding;
using Tsumugi.Utilities;

namespace Tsumugi.Cores.Scaffolding
{
    /// <summary>
    /// なお残った N の列を、両側の片から別々にリードで伸ばし、同じ塩基の連なりの中で合わせて閉じる<br/>
    /// 長い連なりの後はリードが崩れて片側からは通り抜けられないが、手前まではどちらの側からも届く<br/>
    /// 連なりの両脇を続けて読み通すリードがある組み合わせだけを閉じ、連なりの長さはその中央値にする
    /// </summary>
    internal static class RunMeetingGapFiller
    {
        #region 定数

        /// <summary>
        /// リードを 1 回読む間に扱う N の列の数の上限
        /// </summary>
        private const int C_一度に扱う数 = 500;

        /// <summary>
        /// 合わせる所とみなす、同じ塩基の連なりの最短の長さ
        /// </summary>
        private const int C_連なりの最短長 = 12;

        /// <summary>
        /// 片の中で連なりを探す、N の列側の長さ
        /// </summary>
        private const int C_片の中を見る長さ = 60;

        /// <summary>
        /// 片から伸ばす長さの上限
        /// </summary>
        private const int C_伸ばす上限 = 500;

        /// <summary>
        /// 次の塩基に要るリードの数
        /// </summary>
        private const int C_次の塩基に要る数 = 3;

        /// <summary>
        /// 次の塩基に要る、最多の塩基の割合の分子
        /// </summary>
        private const int C_次の塩基に要る割合の分子 = 4;

        /// <summary>
        /// 次の塩基に要る、最多の塩基の割合の分母
        /// </summary>
        private const int C_次の塩基に要る割合の分母 = 5;

        /// <summary>
        /// 連なりのすぐ外に置く目印の長さ
        /// </summary>
        private const int C_目印の長さ = 12;

        /// <summary>
        /// 連なりを読んだ後の側の目印に許す不一致の数
        /// </summary>
        private const int C_目印に許す不一致 = 2;

        /// <summary>
        /// 閉じるのに要る、連なりを読み通して長さが中央値の近くにそろうリードの数
        /// </summary>
        private const int C_読み通すリードの下限 = 3;

        /// <summary>
        /// 中央値の近くとみなす長さの差
        /// </summary>
        private const int C_中央値からの差 = 2;

        /// <summary>
        /// 中央値の近くに要るリードの割合の分子
        /// </summary>
        private const int C_近くに要る割合の分子 = 3;

        /// <summary>
        /// 中央値の近くに要るリードの割合の分母
        /// </summary>
        private const int C_近くに要る割合の分母 = 5;

        /// <summary>
        /// N の数が見積もりのとき、閉じた長さとの差に許す下限
        /// </summary>
        private const int C_見積もりとの差の下限 = 20;

        /// <summary>
        /// N の数が見積もりのとき、閉じた長さとの差に許す、N の数を割る数
        /// </summary>
        private const int C_見積もりとの差の割る数 = 5;

        /// <summary>
        /// 伸ばすときの k、大きいものから
        /// </summary>
        private static readonly int[] C_k長群 = [41, 31, 25, 21];

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 配列群の N の列を、両側から伸ばして同じ塩基の連なりで合わせて閉じる
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <param name="p_ペア群">リードの組を流す関数 (対象があるときだけ呼ぶ)</param>
        /// <param name="p_対象数">両側の片が十分に長い N の列の数</param>
        /// <param name="p_閉じた番号">FASTA の ID 行ごとの、閉じた N の列の番号 (閉じる前の配列での番号)</param>
        /// <returns>閉じた後の配列の ID と配列 (順と ID は入力のまま)</returns>
        public static List<(string A_ID, string A_配列)> Get_閉じた配列群(IReadOnlyList<(string A_ID, string A_配列)> p_配列群, Func<IEnumerable<(string A_順リード, string A_逆リード)>> p_ペア群, out int p_対象数, out Dictionary<string, HashSet<int>> p_閉じた番号)
        {
            var l_隙間群 = CompressedPathGapFiller.Get_隙間群(p_配列群);
            var l_埋め方群 = new 畳んだ道の候補?[l_隙間群.Count];
            var l_並列設定 = new ParallelOptions
            {
                MaxDegreeOfParallelism = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数)
            };
            for (var l_始め = 0; l_始め < l_隙間群.Count; l_始め += C_一度に扱う数)
            {
                var l_一群 = l_隙間群.GetRange(l_始め, Math.Min(C_一度に扱う数, l_隙間群.Count - l_始め));
                var l_リード群 = CompressedPathGapFiller.Get_周りのリード群<string>(l_一群, p_ペア群(), static (x, y) => y.Add(x.ToUpperInvariant()), l_並列設定);
                var l_始めの番号 = l_始め;
                _ = Parallel.For(0, l_一群.Count, l_並列設定, j =>
                {
                    l_埋め方群[l_始めの番号 + j] = Get_埋め方(l_一群[j], l_リード群[j]);
                    l_リード群[j] = [];
                });
            }

            p_対象数 = l_隙間群.Count;
            return CompressedPathGapFiller.Get_書き換えた配列群(p_配列群, l_隙間群, l_埋め方群, メッセージID.連なりで合わせて閉じたNの列の内訳, out p_閉じた番号);
        }

        /// <summary>
        /// 読み通したリードの連なりの長さから、採る長さを決める
        /// </summary>
        /// <param name="p_長さ群">リードごとの連なりの長さ</param>
        /// <returns>中央値。中央値の近くにそろうリードが足りなければ null</returns>
        public static int? Get_連なりの長さ(IReadOnlyList<int> p_長さ群)
        {
            if (p_長さ群.Count == 0)
            {
                return null;
            }

            var l_中央値 = p_長さ群.Order().ElementAt(p_長さ群.Count / 2);
            var l_近い数 = p_長さ群.Count(x => Math.Abs(x - l_中央値) <= C_中央値からの差);
            return l_近い数 >= C_読み通すリードの下限 && l_近い数 * C_近くに要る割合の分母 >= p_長さ群.Count * C_近くに要る割合の分子 ? l_中央値 : null;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// k を変えて両側を伸ばし、合わせられる連なりがただ 1 通りなら、その埋め方を返す
        /// </summary>
        /// <param name="p_隙間">N の列と両側の片</param>
        /// <param name="p_リード群">周りのリード</param>
        /// <returns>埋め方、1 通りに決まらなければ null</returns>
        private static 畳んだ道の候補? Get_埋め方(畳んだ隙間 p_隙間, IReadOnlyList<string> p_リード群)
        {
            var l_逆のリード群 = p_リード群.Select(static x => Util.V_逆相補_曖昧塩基あり(x)).ToList();
            var l_逆の右の片 = Util.V_逆相補_曖昧塩基あり(p_隙間.A_右の片);
            Dictionary<string, 畳んだ道の候補> l_候補群 = [];
            Dictionary<(string A_左の目印, char A_塩基, string A_右の目印), int?> l_調べた長さ = [];
            foreach (var l_k長 in C_k長群)
            {
                var l_次の表 = Get_次の塩基の表(p_リード群, l_逆のリード群, l_k長);
                var l_左 = Get_伸ばした配列(p_隙間.A_左の片, l_次の表, l_k長);
                var l_右 = Util.V_逆相補_曖昧塩基あり(Get_伸ばした配列(l_逆の右の片, l_次の表, l_k長));
                var l_右の連なり群 = Get_連なり群(l_右, 0, l_右.Length - p_隙間.A_右の片.Length + C_片の中を見る長さ);
                foreach (var (l_左の始め, _) in Get_連なり群(l_左, p_隙間.A_左の片.Length - C_片の中を見る長さ, l_左.Length))
                {
                    foreach (var (_, l_右の終わり) in l_右の連なり群)
                    {
                        var l_塩基 = l_左[l_左の始め];
                        if (l_塩基 != l_右[l_右の終わり - 1] || l_左の始め < C_目印の長さ || l_右.Length - l_右の終わり < C_目印の長さ)
                        {
                            continue;
                        }

                        var l_鍵 = (l_左.Substring(l_左の始め - C_目印の長さ, C_目印の長さ), l_塩基, l_右.Substring(l_右の終わり, C_目印の長さ));
                        if (!l_調べた長さ.TryGetValue(l_鍵, out var l_長さ))
                        {
                            l_長さ = Get_連なりの長さ(Get_読み通した長さ群(p_リード群, l_鍵.Item1, l_塩基, l_鍵.Item3));
                            l_調べた長さ[l_鍵] = l_長さ;
                        }

                        if (l_長さ is { } l_決まった長さ && Get_候補(p_隙間, l_左[..l_左の始め], new string(l_塩基, l_決まった長さ), l_右[l_右の終わり..]) is { } l_候補)
                        {
                            _ = l_候補群.TryAdd(l_候補.A_全体, l_候補);
                        }
                    }
                }
            }

            return l_候補群.Count == 1 ? l_候補群.Values.First() : null;
        }

        /// <summary>
        /// k-mer ごとに、次に来る塩基をリードの両方の向きで数える
        /// </summary>
        /// <param name="p_リード群">リード</param>
        /// <param name="p_逆のリード群">リードの逆相補</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>k-mer から塩基ごとの数を引く表</returns>
        private static Dictionary<string, int[]>.AlternateLookup<ReadOnlySpan<char>> Get_次の塩基の表(IReadOnlyList<string> p_リード群, IReadOnlyList<string> p_逆のリード群, int p_k長)
        {
            var l_表 = new Dictionary<string, int[]>(StringComparer.Ordinal).GetAlternateLookup<ReadOnlySpan<char>>();
            foreach (var l_リード in p_リード群.Concat(p_逆のリード群))
            {
                for (var l_位置 = 0; l_位置 + p_k長 < l_リード.Length; l_位置++)
                {
                    var l_塩基 = Consts.塩基文字.IndexOf(l_リード[l_位置 + p_k長]);
                    if (l_塩基 < 0)
                    {
                        continue;
                    }

                    var l_kmer = l_リード.AsSpan(l_位置, p_k長);
                    if (!l_表.TryGetValue(l_kmer, out var l_数))
                    {
                        l_数 = new int[Consts.塩基文字.Length];
                        l_表[l_kmer] = l_数;
                    }

                    l_数[l_塩基]++;
                }
            }

            return l_表;
        }

        /// <summary>
        /// 片の末尾から、次の塩基がリードの多数決で決まる間だけ伸ばす (同じ k-mer に戻ったら止める)
        /// </summary>
        /// <param name="p_片">伸ばす片</param>
        /// <param name="p_次の表">k-mer から次の塩基ごとの数を引く表</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>片と伸ばした分を繋いだ配列</returns>
        private static string Get_伸ばした配列(string p_片, Dictionary<string, int[]>.AlternateLookup<ReadOnlySpan<char>> p_次の表, int p_k長)
        {
            var l_配列 = new char[p_片.Length + C_伸ばす上限];
            p_片.CopyTo(l_配列);
            var l_長さ = p_片.Length;
            var l_通った = new HashSet<string>(StringComparer.Ordinal).GetAlternateLookup<ReadOnlySpan<char>>();
            while (l_長さ < l_配列.Length)
            {
                var l_末尾 = l_配列.AsSpan(l_長さ - p_k長, p_k長);
                if (!l_通った.Add(l_末尾) || !p_次の表.TryGetValue(l_末尾, out var l_数))
                {
                    break;
                }

                var l_最多 = l_数.Max();
                if (l_最多 < C_次の塩基に要る数 || l_最多 * C_次の塩基に要る割合の分母 < l_数.Sum() * C_次の塩基に要る割合の分子)
                {
                    break;
                }

                l_配列[l_長さ] = Consts.塩基文字[Array.IndexOf(l_数, l_最多)];
                l_長さ++;
            }

            return new string(l_配列, 0, l_長さ);
        }

        /// <summary>
        /// 範囲に掛かる、最短の長さ以上の同じ塩基の連なりを集める
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_範囲の始め">範囲の始め</param>
        /// <param name="p_範囲の終わり">範囲の終わり (含まない)</param>
        /// <returns>連なりの始めと終わり (含まない)</returns>
        private static List<(int A_始め, int A_終わり)> Get_連なり群(string p_配列, int p_範囲の始め, int p_範囲の終わり)
        {
            List<(int A_始め, int A_終わり)> l_結果 = [];
            for (var l_始め = 0; l_始め < p_配列.Length;)
            {
                var l_終わり = l_始め + 1;
                while (l_終わり < p_配列.Length && p_配列[l_終わり] == p_配列[l_始め])
                {
                    l_終わり++;
                }

                if (l_終わり - l_始め >= C_連なりの最短長 && l_終わり > p_範囲の始め && l_始め < p_範囲の終わり && p_配列[l_始め] != Consts.塩基コード.N)
                {
                    l_結果.Add((l_始め, l_終わり));
                }

                l_始め = l_終わり;
            }

            return l_結果;
        }

        /// <summary>
        /// 左の目印・同じ塩基だけの連なり・右の目印と続けて読んだリードの、連なりの長さを集める<br/>
        /// 連なりより先に読んだ側の目印は完全に一致し、後に読んだ側は少しの不一致を許す
        /// </summary>
        /// <param name="p_リード群">リード</param>
        /// <param name="p_左の目印">連なりのすぐ左の配列</param>
        /// <param name="p_塩基">連なりの塩基</param>
        /// <param name="p_右の目印">連なりのすぐ右の配列</param>
        /// <returns>リードごとの連なりの長さ</returns>
        private static List<int> Get_読み通した長さ群(IReadOnlyList<string> p_リード群, string p_左の目印, char p_塩基, string p_右の目印)
        {
            List<int> l_結果 = [];
            foreach (var l_リード in p_リード群)
            {
                V_追加_読み通した長さ(l_リード, p_左の目印, p_塩基, p_右の目印, l_結果);
            }

            var l_逆の左 = Util.V_逆相補_曖昧塩基あり(p_右の目印);
            var l_逆の塩基 = Util.V_逆相補_曖昧塩基あり(p_塩基.ToString())[0];
            var l_逆の右 = Util.V_逆相補_曖昧塩基あり(p_左の目印);
            foreach (var l_リード in p_リード群)
            {
                V_追加_読み通した長さ(l_リード, l_逆の左, l_逆の塩基, l_逆の右, l_結果);
            }

            return l_結果;
        }

        /// <summary>
        /// リードが目印と連なりを続けて読んでいれば、連なりの長さを足す
        /// </summary>
        /// <param name="p_リード">リード (読んだ向き)</param>
        /// <param name="p_先の目印">連なりより先に読む目印</param>
        /// <param name="p_塩基">連なりの塩基</param>
        /// <param name="p_後の目印">連なりより後に読む目印</param>
        /// <param name="p_長さ群">長さを足す先</param>
        private static void V_追加_読み通した長さ(string p_リード, string p_先の目印, char p_塩基, string p_後の目印, List<int> p_長さ群)
        {
            for (var l_位置 = p_リード.IndexOf(p_先の目印, StringComparison.Ordinal); l_位置 >= 0; l_位置 = p_リード.IndexOf(p_先の目印, l_位置 + 1, StringComparison.Ordinal))
            {
                var l_始め = l_位置 + p_先の目印.Length;
                var l_終わり = l_始め;
                while (l_終わり < p_リード.Length && p_リード[l_終わり] == p_塩基)
                {
                    l_終わり++;
                }

                if (l_終わり == l_始め || l_終わり + p_後の目印.Length > p_リード.Length)
                {
                    continue;
                }

                var l_不一致 = 0;
                for (var l_目印の位置 = 0; l_目印の位置 < p_後の目印.Length; l_目印の位置++)
                {
                    l_不一致 += p_リード[l_終わり + l_目印の位置] == p_後の目印[l_目印の位置] ? 0 : 1;
                }

                if (l_不一致 <= C_目印に許す不一致)
                {
                    p_長さ群.Add(l_終わり - l_始め);
                    return;
                }
            }
        }

        /// <summary>
        /// 左の配列・連なり・右の配列から埋め方を作る
        /// </summary>
        /// <param name="p_隙間">N の列と両側の片</param>
        /// <param name="p_左">左の片と伸ばした分の、連なりの手前まで</param>
        /// <param name="p_連なり">連なり</param>
        /// <param name="p_右">右の片と伸ばした分の、連なりの後から</param>
        /// <returns>埋め方、N の数の見積もりと合わなければ null</returns>
        private static 畳んだ道の候補? Get_候補(畳んだ隙間 p_隙間, string p_左, string p_連なり, string p_右)
        {
            var l_全体 = string.Concat(p_左, p_連なり, p_右);
            var l_Nの数 = p_隙間.A_終わり - p_隙間.A_始め;
            var l_閉じた長さ = l_全体.Length - p_隙間.A_左の片.Length - p_隙間.A_右の片.Length;
            if (l_Nの数 != FinalAssemblyPipeline.C_長さ不明のギャップ長 && l_Nの数 != PairBridgeFiller.C_隣り合う組のNの数 && Math.Abs(l_閉じた長さ - l_Nの数) > Math.Max(C_見積もりとの差の下限, l_Nの数 / C_見積もりとの差の割る数))
            {
                return null;
            }

            var l_頭の長さ = Math.Min(p_左.Length, p_隙間.A_左の片.Length);
            var l_尾の長さ = Math.Min(p_右.Length, p_隙間.A_右の片.Length);
            return new 畳んだ道の候補(p_連なり.Length, l_頭の長さ, l_全体[l_頭の長さ..(l_全体.Length - l_尾の長さ)], l_尾の長さ, l_全体);
        }

        #endregion
    }
}
