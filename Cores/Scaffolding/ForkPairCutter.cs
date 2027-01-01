using Tsuzuri.Commons;
using Tsuzuri.IO;
using Tsuzuri.Models.Foundation;
using Tsuzuri.Models.Scaffolding;
using Tsuzuri.Utilities;

namespace Tsuzuri.Cores.Scaffolding
{
    /// <summary>
    /// 配列の途中から別の配列 (枝) が分かれていて、分かれ目より手前のリードの相手が、そのまま先へは行かず枝の側へ行くとき、分かれ目で配列を切る<br/>
    /// 短い反復の両側の本来の続きが、リードの薄い所で途切れてグラフから落ちると、残った一本道が反復を通って別の所どうしを繋ぐ
    /// </summary>
    internal static class ForkPairCutter
    {
        #region 定数

        /// <summary>
        /// 枝分かれとリードの当たりに使う k-mer の長さ
        /// </summary>
        private const int C_k長 = 31;

        /// <summary>
        /// 枝分かれとみなす、途中を共有される配列の両端からの距離の下限
        /// </summary>
        private const int C_端の余白 = 200;

        /// <summary>
        /// 枝とみなす、共有の先に残る長さの下限
        /// </summary>
        private const int C_枝の先の下限 = 100;

        /// <summary>
        /// 手前のリードを探す長さ
        /// </summary>
        private const int C_手前の窓長 = 600;

        /// <summary>
        /// 分かれ目より先で、相手を探す長さ
        /// </summary>
        private const int C_先の窓長 = 1000;

        /// <summary>
        /// リードから k-mer を取る位置の間隔
        /// </summary>
        private const int C_取る間隔 = 30;

        /// <summary>
        /// リードから k-mer を取る位置の数 (末尾の 1 つを除く)
        /// </summary>
        private const int C_取る数 = 3;

        /// <summary>
        /// 切るのに要る、枝の側へ行くペアの数
        /// </summary>
        private const int C_枝へ行くペアの下限 = 10;

        /// <summary>
        /// 切るのに要る、枝の側へ行くペアの、そのまま先へ行くペアに対する比
        /// </summary>
        private const int C_枝の優勢比 = 10;

        /// <summary>
        /// この距離より近い切り所は 1 つにまとめる
        /// </summary>
        private const int C_まとめる距離 = 1_000;

        /// <summary>
        /// k-mer の途切れ (A・C・G・T 以外) を表す文字
        /// </summary>
        private const char C_途切れの文字 = 'N';

        /// <summary>
        /// 切った片の名前の書式
        /// </summary>
        private const string C_片の名前の書式 = "{0}_{1}";

        /// <summary>
        /// 切り所の書式
        /// </summary>
        private const string C_切り所の書式 = "{0}:{1}";

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 枝の側へペアが行く分かれ目で切った配列群を返す<br/>
        /// 環状の配列は切らない
        /// </summary>
        /// <param name="p_配列群">配列の ID と配列</param>
        /// <param name="p_ライブラリ群">ペアのリードの組</param>
        /// <param name="p_長さ不明の番号">配列名ごとの長さ不明のギャップの N の連続の番号。切った片の名前と番号に写し替える</param>
        /// <param name="p_切り所">切った所の一覧 (配列名と位置)</param>
        /// <returns>切った配列群 (切る所が無ければ元のまま)</returns>
        public static List<(string A_ID, string A_配列)> Get_切った配列群(IReadOnlyList<(string A_ID, string A_配列)> p_配列群, IReadOnlyList<(string A_順リード, string A_逆リード)> p_ライブラリ群, Dictionary<string, HashSet<int>> p_長さ不明の番号, out List<string> p_切り所)
        {
            p_切り所 = [];
            var l_向き群 = p_配列群.SelectMany(static x => new[] { x.A_配列, Util.V_逆相補_曖昧塩基あり(x.A_配列) }).ToList();
            var l_枝分かれ群 = Get_枝分かれ群(l_向き群).Where(x => !Util.Is環状の名前(p_配列群[x.A_配列 >> 1].A_ID)).ToList();
            if (l_枝分かれ群.Count == 0)
            {
                return [.. p_配列群];
            }

            var (l_進む, l_枝へ) = Get_ペアの数(l_向き群, l_枝分かれ群, p_ライブラリ群);
            var l_切り所 = Enumerable.Range(0, l_枝分かれ群.Count).Where(x => Is切る(l_進む[x], l_枝へ[x])).Select(x => l_枝分かれ群[x]).GroupBy(static x => x.A_配列 >> 1, x => (x.A_配列 & 1) == 0 ? x.A_分かれ目 : l_向き群[x.A_配列].Length - x.A_分かれ目).ToDictionary(static x => x.Key, static x => x.Order().ToList());
            List<(string A_ID, string A_配列)> l_結果 = [];
            for (var l_番号 = 0; l_番号 < p_配列群.Count; l_番号++)
            {
                if (!l_切り所.TryGetValue(l_番号, out var l_位置群))
                {
                    l_結果.Add(p_配列群[l_番号]);
                    continue;
                }

                var l_まとめた位置群 = Get_まとめた切り所(l_位置群);
                var l_名前 = p_配列群[l_番号].A_ID.TrimStart('>').Split(' ', 2)[0];
                p_切り所.AddRange(l_まとめた位置群.Select(x => string.Format(C_切り所の書式, l_名前, x)));
                l_結果.AddRange(Get_分けた配列群(l_名前, p_配列群[l_番号].A_配列, l_まとめた位置群, p_長さ不明の番号));
            }

            return l_結果;
        }

        #endregion

        #region テストメソッド

        /// <summary>
        /// 分かれ目で切るかを返す
        /// </summary>
        /// <param name="p_進む数">分かれ目の手前のリードの相手が、同じ配列の分かれ目より先にあるペアの数</param>
        /// <param name="p_枝へ行く数">相手が枝の共有の先にあるペアの数</param>
        /// <returns></returns>
        internal static bool Is切る(int p_進む数, int p_枝へ行く数)
        {
            return p_枝へ行く数 >= C_枝へ行くペアの下限 && p_枝へ行く数 >= C_枝の優勢比 * p_進む数;
        }

        /// <summary>
        /// 枝の先頭が、別の配列の途中と一致してから分かれる所をすべて返す
        /// </summary>
        /// <param name="p_向き群">向きつきの配列 (配列の番号 × 2 が順向き、次が逆相補)</param>
        /// <returns></returns>
        internal static List<配列の枝分かれ> Get_枝分かれ群(IReadOnlyList<string> p_向き群)
        {
            var l_転がし = new 順鎖Kmer転がし(C_k長);
            var l_先頭 = new Dictionary<KmerKey, List<int>>();
            for (var l_向き = 0; l_向き < p_向き群.Count; l_向き++)
            {
                if (p_向き群[l_向き].Length >= C_k長 + C_枝の先の下限 && Is成功_キー(l_転がし, p_向き群[l_向き], 0, out var l_キー))
                {
                    if (!l_先頭.TryGetValue(l_キー, out var l_一覧))
                    {
                        l_先頭[l_キー] = l_一覧 = [];
                    }

                    l_一覧.Add(l_向き);
                }
            }

            List<配列の枝分かれ> l_結果 = [];
            for (var l_向き = 0; l_向き < p_向き群.Count; l_向き++)
            {
                var l_配列 = p_向き群[l_向き];
                _ = l_転がし.Is成功_追加(C_途切れの文字, out _);
                for (var l_末尾 = 0; l_末尾 < l_配列.Length; l_末尾++)
                {
                    var l_始め = l_末尾 - C_k長 + 1;
                    if (!l_転がし.Is成功_追加(l_配列[l_末尾], out var l_キー) || l_始め < C_端の余白 || l_始め >= l_配列.Length - C_k長 - C_端の余白 || !l_先頭.TryGetValue(l_キー, out var l_一覧))
                    {
                        continue;
                    }

                    foreach (var l_枝 in l_一覧)
                    {
                        if (l_枝 >> 1 == l_向き >> 1)
                        {
                            continue;
                        }

                        var l_共有長 = C_k長 + l_配列.AsSpan(l_始め + C_k長).CommonPrefixLength(p_向き群[l_枝].AsSpan(C_k長));
                        if (p_向き群[l_枝].Length - l_共有長 >= C_枝の先の下限 && l_配列.Length - (l_始め + l_共有長) >= C_端の余白)
                        {
                            l_結果.Add(new 配列の枝分かれ(l_向き, l_始め, l_共有長, l_枝));
                        }
                    }
                }
            }

            return l_結果;
        }

        /// <summary>
        /// 昇順の切り所のうち、直前に残した所から C_まとめる距離 より近いものを省く
        /// </summary>
        /// <param name="p_位置群">昇順の切り所</param>
        /// <returns></returns>
        internal static List<int> Get_まとめた切り所(IReadOnlyList<int> p_位置群)
        {
            List<int> l_結果 = [];
            foreach (var l_位置 in p_位置群)
            {
                if (l_結果.Count == 0 || l_位置 - l_結果[^1] >= C_まとめる距離)
                {
                    l_結果.Add(l_位置);
                }
            }

            return l_結果;
        }

        /// <summary>
        /// 配列を切り所で分け、長さ不明のギャップの番号を片ごとに写し替える
        /// </summary>
        /// <param name="p_名前">元の配列名</param>
        /// <param name="p_配列">元の配列</param>
        /// <param name="p_位置群">昇順の切り所</param>
        /// <param name="p_長さ不明の番号">配列名ごとの長さ不明のギャップの N の連続の番号</param>
        /// <returns></returns>
        internal static List<(string A_ID, string A_配列)> Get_分けた配列群(string p_名前, string p_配列, IReadOnlyList<int> p_位置群, Dictionary<string, HashSet<int>> p_長さ不明の番号)
        {
            _ = p_長さ不明の番号.Remove(p_名前, out var l_元の番号);
            List<(string A_ID, string A_配列)> l_結果 = [];
            var l_始め = 0;
            var l_前の連続の数 = 0;
            foreach (var l_終わり in p_位置群.Append(p_配列.Length))
            {
                var l_片 = p_配列[l_始め..l_終わり];
                var l_名前 = string.Format(C_片の名前の書式, p_名前, l_結果.Count + 1);
                var l_連続の数 = Get_Nの連続の数(l_片);
                var l_番号群 = l_元の番号?.Where(x => x >= l_前の連続の数 && x < l_前の連続の数 + l_連続の数).Select(x => x - l_前の連続の数).ToHashSet();
                if (l_番号群 is { Count: > 0 })
                {
                    p_長さ不明の番号[l_名前] = l_番号群;
                }

                l_結果.Add((l_名前, l_片));
                l_前の連続の数 += l_連続の数;
                l_始め = l_終わり;
            }

            return l_結果;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 配列の中の N の連続の数
        /// </summary>
        /// <param name="p_配列"></param>
        /// <returns></returns>
        private static int Get_Nの連続の数(string p_配列)
        {
            var l_数 = 0;
            for (var l_位置 = 0; l_位置 < p_配列.Length; l_位置++)
            {
                if (p_配列[l_位置] == C_途切れの文字 && (l_位置 == 0 || p_配列[l_位置 - 1] != C_途切れの文字))
                {
                    l_数++;
                }
            }

            return l_数;
        }

        /// <summary>
        /// 配列の指定の位置から始まる k-mer のキーを作る
        /// </summary>
        /// <param name="p_転がし"></param>
        /// <param name="p_配列"></param>
        /// <param name="p_位置"></param>
        /// <param name="p_キー"></param>
        /// <returns>A・C・G・T だけで k 塩基そろえば true</returns>
        private static bool Is成功_キー(順鎖Kmer転がし p_転がし, string p_配列, int p_位置, out KmerKey p_キー)
        {
            _ = p_転がし.Is成功_追加(C_途切れの文字, out p_キー);
            var l_Is成功 = false;
            for (var l_位置 = p_位置; l_位置 < p_位置 + C_k長; l_位置++)
            {
                l_Is成功 = p_転がし.Is成功_追加(p_配列[l_位置], out p_キー);
            }

            return l_Is成功;
        }

        /// <summary>
        /// 枝分かれの周りの k-mer の索引を作る
        /// </summary>
        /// <param name="p_向き群"></param>
        /// <param name="p_枝分かれ群"></param>
        /// <returns></returns>
        private static Dictionary<KmerKey, List<枝分かれの当たり>> Get_索引(IReadOnlyList<string> p_向き群, IReadOnlyList<配列の枝分かれ> p_枝分かれ群)
        {
            var l_転がし = new 順鎖Kmer転がし(C_k長);
            var l_索引 = new Dictionary<KmerKey, List<枝分かれの当たり>>();
            for (var l_番号 = 0; l_番号 < p_枝分かれ群.Count; l_番号++)
            {
                var l_枝分かれ = p_枝分かれ群[l_番号];
                var l_配列 = p_向き群[l_枝分かれ.A_配列];
                var l_下 = Math.Max(0, l_枝分かれ.A_始め - C_手前の窓長);
                var l_上 = Math.Min(l_配列.Length, l_枝分かれ.A_分かれ目 + C_先の窓長);
                V_登録(l_索引, l_転がし, l_配列, l_下, l_上, l_番号, p_Is枝: false);
                var l_枝 = p_向き群[l_枝分かれ.A_枝];
                V_登録(l_索引, l_転がし, l_枝, Math.Max(0, l_枝分かれ.A_共有長 - C_k長 + 1), Math.Min(l_枝.Length, l_枝分かれ.A_共有長 + C_先の窓長), l_番号, p_Is枝: true);
            }

            return l_索引;
        }

        /// <summary>
        /// 範囲の k-mer を、両方の鎖で索引に足す
        /// </summary>
        /// <param name="p_索引"></param>
        /// <param name="p_転がし"></param>
        /// <param name="p_配列"></param>
        /// <param name="p_下">範囲の始まり</param>
        /// <param name="p_上">範囲の終わり (含まない)</param>
        /// <param name="p_番号">枝分かれの番号</param>
        /// <param name="p_Is枝">枝の配列か</param>
        private static void V_登録(Dictionary<KmerKey, List<枝分かれの当たり>> p_索引, 順鎖Kmer転がし p_転がし, string p_配列, int p_下, int p_上, int p_番号, bool p_Is枝)
        {
            if (p_上 - p_下 < C_k長)
            {
                return;
            }

            var l_範囲 = p_配列[p_下..p_上];
            foreach (var l_Is逆 in new[] { false, true })
            {
                var l_読む配列 = l_Is逆 ? Util.V_逆相補_曖昧塩基あり(l_範囲) : l_範囲;
                _ = p_転がし.Is成功_追加(C_途切れの文字, out _);
                for (var l_末尾 = 0; l_末尾 < l_読む配列.Length; l_末尾++)
                {
                    if (!p_転がし.Is成功_追加(l_読む配列[l_末尾], out var l_キー))
                    {
                        continue;
                    }

                    var l_始め = l_末尾 - C_k長 + 1;
                    var l_位置 = l_Is逆 ? p_上 - C_k長 - l_始め : p_下 + l_始め;
                    if (!p_索引.TryGetValue(l_キー, out var l_一覧))
                    {
                        p_索引[l_キー] = l_一覧 = [];
                    }

                    l_一覧.Add(new 枝分かれの当たり(p_番号, p_Is枝, l_位置, l_Is逆));
                }
            }
        }

        /// <summary>
        /// 索引にある k-mer の、全配列の両方の鎖での出現数を数える
        /// </summary>
        /// <param name="p_向き群"></param>
        /// <param name="p_索引"></param>
        /// <returns></returns>
        private static Dictionary<KmerKey, int> Get_出現数(IReadOnlyList<string> p_向き群, Dictionary<KmerKey, List<枝分かれの当たり>> p_索引)
        {
            var l_転がし = new 順鎖Kmer転がし(C_k長);
            var l_出現数 = new Dictionary<KmerKey, int>(p_索引.Count);
            foreach (var l_配列 in p_向き群)
            {
                _ = l_転がし.Is成功_追加(C_途切れの文字, out _);
                foreach (var l_塩基 in l_配列)
                {
                    if (l_転がし.Is成功_追加(l_塩基, out var l_キー) && p_索引.ContainsKey(l_キー))
                    {
                        l_出現数[l_キー] = l_出現数.GetValueOrDefault(l_キー) + 1;
                    }
                }
            }

            return l_出現数;
        }

        /// <summary>
        /// リードの当たりを返す<br/>
        /// 索引にある k-mer がどれも配列全体で 1 か所だけのリードに限る
        /// </summary>
        /// <param name="p_リード"></param>
        /// <param name="p_索引"></param>
        /// <param name="p_出現数"></param>
        /// <returns>当たりが無いか、一意でなければ null</returns>
        private static List<枝分かれの当たり>? Get_一意な当たり(string p_リード, Dictionary<KmerKey, List<枝分かれの当たり>> p_索引, Dictionary<KmerKey, int> p_出現数)
        {
            if (p_リード.Length < C_k長)
            {
                return null;
            }

            var l_転がし = new 順鎖Kmer転がし(C_k長);
            List<枝分かれの当たり>? l_結果 = null;
            for (var l_番号 = 0; l_番号 <= C_取る数; l_番号++)
            {
                var l_位置 = l_番号 == C_取る数 ? p_リード.Length - C_k長 : l_番号 * C_取る間隔;
                if (l_位置 > p_リード.Length - C_k長 || !Is成功_キー(l_転がし, p_リード, l_位置, out var l_キー) || !p_索引.TryGetValue(l_キー, out var l_一覧))
                {
                    continue;
                }

                if (p_出現数.GetValueOrDefault(l_キー) != 1)
                {
                    return null;
                }

                (l_結果 ??= []).AddRange(l_一覧);
            }

            return l_結果;
        }

        /// <summary>
        /// 枝分かれごとに、手前のリードの相手がそのまま先へ行くペアと、枝へ行くペアを数える
        /// </summary>
        /// <param name="p_向き群"></param>
        /// <param name="p_枝分かれ群"></param>
        /// <param name="p_ライブラリ群"></param>
        /// <returns></returns>
        private static (int[] A_進む, int[] A_枝へ) Get_ペアの数(IReadOnlyList<string> p_向き群, IReadOnlyList<配列の枝分かれ> p_枝分かれ群, IReadOnlyList<(string A_順リード, string A_逆リード)> p_ライブラリ群)
        {
            var l_索引 = Get_索引(p_向き群, p_枝分かれ群);
            var l_出現数 = Get_出現数(p_向き群, l_索引);
            var l_進む = new int[p_枝分かれ群.Count];
            var l_枝へ = new int[p_枝分かれ群.Count];
            var l_スレッド数 = Math.Max(1, ConfigurationManager.A_実行時引数.A_スレッド数);
            foreach (var (l_順リード, l_逆リード) in p_ライブラリ群.Where(static x => !string.IsNullOrWhiteSpace(x.A_逆リード)))
            {
                ReadPipeline.V_実行(l_スレッド数, l_スレッド数 * 256, FastqReader.Get_ペア塩基列(l_順リード, l_逆リード), (l_組, _) =>
                {
                    var l_当たり1 = Get_一意な当たり(l_組.A_順リード, l_索引, l_出現数);
                    var l_当たり2 = l_当たり1 is null ? null : Get_一意な当たり(l_組.A_逆リード, l_索引, l_出現数);
                    if (l_当たり1 is not null && l_当たり2 is not null)
                    {
                        V_数える(l_当たり1, l_当たり2, p_枝分かれ群, l_進む, l_枝へ);
                        V_数える(l_当たり2, l_当たり1, p_枝分かれ群, l_進む, l_枝へ);
                    }
                });
            }

            return (l_進む, l_枝へ);
        }

        /// <summary>
        /// 片方のリードが分かれ目の手前を順向きに読んでいる枝分かれについて、相手の行き先を数える
        /// </summary>
        /// <param name="p_手前">手前のリードの当たり</param>
        /// <param name="p_相手">相手のリードの当たり</param>
        /// <param name="p_枝分かれ群"></param>
        /// <param name="p_進む"></param>
        /// <param name="p_枝へ"></param>
        private static void V_数える(List<枝分かれの当たり> p_手前, List<枝分かれの当たり> p_相手, IReadOnlyList<配列の枝分かれ> p_枝分かれ群, int[] p_進む, int[] p_枝へ)
        {
            foreach (var l_群 in p_手前.GroupBy(static x => x.A_枝分かれ))
            {
                var l_枝分かれ = p_枝分かれ群[l_群.Key];
                if (!l_群.All(x => !x.A_Is枝 && !x.A_Is逆 && x.A_位置 + C_k長 <= l_枝分かれ.A_始め))
                {
                    continue;
                }

                var l_Is進む = p_相手.Exists(x => x.A_枝分かれ == l_群.Key && !x.A_Is枝 && x.A_Is逆 && x.A_位置 > l_枝分かれ.A_分かれ目 - C_k長);
                var l_Is枝へ = p_相手.Exists(x => x.A_枝分かれ == l_群.Key && x.A_Is枝);
                if (l_Is進む != l_Is枝へ)
                {
                    _ = Interlocked.Increment(ref (l_Is進む ? p_進む : p_枝へ)[l_群.Key]);
                }
            }
        }

        #endregion
    }
}
