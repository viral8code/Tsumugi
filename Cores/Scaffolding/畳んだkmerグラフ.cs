using System.Runtime.InteropServices;
using System.Text;
using Tsumugi.Commons;
using Tsumugi.Models.Scaffolding;

namespace Tsumugi.Cores.Scaffolding
{
    /// <summary>
    /// 同じ塩基の連なりを 1 文字に畳んだリードの (k+1)-mer を両方の向きで数えた、局所の de Bruijn グラフ<br/>
    /// Illumina の連なりの長さの誤りは畳むと消えるので、連なりの多い領域でも道が切れにくい<br/>
    /// k-mer は多項式ハッシュ (2 の 64 乗を法とする) で持つ
    /// </summary>
    internal sealed class 畳んだkmerグラフ
    {
        #region 定数

        /// <summary>
        /// 塩基の番号の数
        /// </summary>
        private const int C_塩基の数 = 4;

        /// <summary>
        /// A・C・G・T 以外の塩基の番号
        /// </summary>
        private const byte C_塩基以外 = 4;

        /// <summary>
        /// 詰めたリードの 1 バイトの中で、塩基の番号が使うビット数
        /// </summary>
        private const int C_塩基のビット数 = 2;

        /// <summary>
        /// 詰めたリードの 1 バイトの中の、塩基の番号のマスク
        /// </summary>
        private const int C_塩基のマスク = 3;

        /// <summary>
        /// 詰めたリードに持つ連なりの長さの上限
        /// </summary>
        private const int C_詰める長さの上限 = 63;

        /// <summary>
        /// 多項式ハッシュの底 (奇数)
        /// </summary>
        private const ulong C_ハッシュの底 = 0x9E3779B97F4A7C15UL;

        /// <summary>
        /// 道を探すときに取り出す状態の数の上限
        /// </summary>
        private const int C_手数の上限 = 200_000;

        /// <summary>
        /// 数える道の数の上限
        /// </summary>
        private const int C_道の数の上限 = 64;

        /// <summary>
        /// 分かれとして調べる枝に要る数の下限
        /// </summary>
        private const int C_分かれに要る数 = 3;

        /// <summary>
        /// 分かれとして調べる枝に要る、道の辺の数に対する比
        /// </summary>
        private const double C_分かれに要る比 = 0.3D;

        /// <summary>
        /// 分かれた枝を辿る長さの上限 (畳んだ文字数)、ここまで道に戻らず続けば長い枝とする
        /// </summary>
        private const int C_枝を辿る長さ = 150;

        #endregion

        #region 内部変数

        /// <summary>
        /// k 長 (畳んだ文字数)
        /// </summary>
        private readonly int _k長;

        /// <summary>
        /// 詰めたリード
        /// </summary>
        private readonly IReadOnlyList<byte[]> _リード群;

        /// <summary>
        /// (k+1)-mer のハッシュごとの、リードに出た数
        /// </summary>
        private readonly Dictionary<ulong, int> _辺の数;

        /// <summary>
        /// ハッシュの底の k 乗
        /// </summary>
        private readonly ulong _k乗;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// リードの (k+1)-mer を両方の向きで数える
        /// </summary>
        /// <param name="p_リード群">詰めたリード</param>
        /// <param name="p_k長">k 長 (畳んだ文字数)</param>
        /// <param name="p_作業用">数える辞書 (中身は消して使う)</param>
        public 畳んだkmerグラフ(IReadOnlyList<byte[]> p_リード群, int p_k長, Dictionary<ulong, int> p_作業用)
        {
            this._k長 = p_k長;
            this._リード群 = p_リード群;
            this._辺の数 = p_作業用;
            this._辺の数.Clear();
            this._k乗 = Get_冪(p_k長);
            var l_抜ける冪 = this._k乗 * C_ハッシュの底;
            foreach (var l_リード in p_リード群)
            {
                if (l_リード.Length <= p_k長)
                {
                    continue;
                }

                foreach (var l_Is逆 in new[] { false, true, })
                {
                    var l_値 = 0UL;
                    for (var l_位置 = 0; l_位置 < l_リード.Length; l_位置++)
                    {
                        l_値 = (l_値 * C_ハッシュの底) + (ulong)(Get_リードの塩基(l_リード, l_位置, l_Is逆) + 1);
                        if (l_位置 > p_k長)
                        {
                            l_値 -= (ulong)(Get_リードの塩基(l_リード, l_位置 - p_k長 - 1, l_Is逆) + 1) * l_抜ける冪;
                        }

                        if (l_位置 >= p_k長)
                        {
                            CollectionsMarshal.GetValueRefOrAddDefault(this._辺の数, l_値, out _)++;
                        }
                    }
                }
            }
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 配列の同じ塩基の連なりを 1 文字に畳む
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <returns>畳んだ配列</returns>
        public static 畳んだ配列 Get_畳んだ配列(string p_配列)
        {
            List<byte> l_塩基群 = [];
            List<int> l_長さ群 = [];
            var l_前 = default(char);
            foreach (var l_文字 in p_配列)
            {
                var l_塩基 = char.ToUpperInvariant(l_文字);
                if (l_長さ群.Count > 0 && l_塩基 == l_前)
                {
                    l_長さ群[^1]++;
                    continue;
                }

                l_塩基群.Add(Get_塩基番号(l_塩基));
                l_長さ群.Add(1);
                l_前 = l_塩基;
            }

            return new 畳んだ配列([.. l_塩基群], [.. l_長さ群]);
        }

        /// <summary>
        /// リードを A・C・G・T 以外で切り、区間ごとに畳んで 1 バイトに塩基の番号と連なりの長さを詰める
        /// </summary>
        /// <param name="p_リード">リードの配列</param>
        /// <param name="p_追加先">詰めた区間を足す先</param>
        public static void V_追加_詰めたリード(string p_リード, List<byte[]> p_追加先)
        {
            var (l_塩基群, l_長さ群) = Get_畳んだ配列(p_リード);
            var l_始め = 0;
            for (var l_位置 = 0; l_位置 <= l_塩基群.Length; l_位置++)
            {
                if (l_位置 < l_塩基群.Length && l_塩基群[l_位置] != C_塩基以外)
                {
                    continue;
                }

                if (l_位置 > l_始め)
                {
                    var l_区間 = new byte[l_位置 - l_始め];
                    for (var l_区間の位置 = 0; l_区間の位置 < l_区間.Length; l_区間の位置++)
                    {
                        l_区間[l_区間の位置] = (byte)((Math.Min(C_詰める長さの上限, l_長さ群[l_始め + l_区間の位置]) << C_塩基のビット数) | l_塩基群[l_始め + l_区間の位置]);
                    }

                    p_追加先.Add(l_区間);
                }

                l_始め = l_位置 + 1;
            }
        }

        /// <summary>
        /// 畳んだ配列を元の形に戻す
        /// </summary>
        /// <param name="p_塩基群">連なりごとの塩基の番号</param>
        /// <param name="p_長さ群">連なりごとの長さ</param>
        /// <returns>配列</returns>
        public static string Get_展開した配列(ReadOnlySpan<byte> p_塩基群, ReadOnlySpan<int> p_長さ群)
        {
            var l_出力 = new StringBuilder();
            for (var l_位置 = 0; l_位置 < p_塩基群.Length; l_位置++)
            {
                _ = l_出力.Append(p_塩基群[l_位置] < C_塩基の数 ? Consts.塩基文字[p_塩基群[l_位置]] : Consts.塩基コード.N, p_長さ群[l_位置]);
            }

            return l_出力.ToString();
        }

        /// <summary>
        /// 始めの k-mer から終わりの k-mer への道を全て集める<br/>
        /// 次の塩基は、数が下限以上で、分かれの中の最多の一定の割合以上のものを辿る
        /// </summary>
        /// <param name="p_始め">始めの k-mer</param>
        /// <param name="p_終わり">終わりの k-mer</param>
        /// <param name="p_長さの上限">道の長さの上限 (畳んだ文字数)</param>
        /// <param name="p_下限">辿る辺に要る数</param>
        /// <param name="p_割合">分かれの中の最多に対する下限の割合</param>
        /// <returns>道の一覧、数えきれなければ null</returns>
        public List<byte[]>? Get_道群(ReadOnlySpan<byte> p_始め, ReadOnlySpan<byte> p_終わり, int p_長さの上限, int p_下限, double p_割合)
        {
            var l_k長 = this._k長;
            var l_道 = new byte[Math.Max(p_長さの上限, l_k長) + 1];
            var l_累積 = new ulong[l_道.Length + 1];
            p_始め.CopyTo(l_道);
            for (var l_位置 = 0; l_位置 < l_k長; l_位置++)
            {
                l_累積[l_位置 + 1] = (l_累積[l_位置] * C_ハッシュの底) + (ulong)(l_道[l_位置] + 1);
            }

            var l_目標 = Get_ハッシュ(p_終わり);
            List<byte[]> l_見つけた道群 = [];
            Stack<(int A_長さ, byte A_塩基)> l_待ち = new();
            var l_長さ = l_k長;
            var l_手数 = 0;
            while (true)
            {
                if (++l_手数 > C_手数の上限)
                {
                    return null;
                }

                var l_節 = l_累積[l_長さ] - (l_累積[l_長さ - l_k長] * this._k乗);
                if (l_節 == l_目標 && l_長さ > l_k長)
                {
                    l_見つけた道群.Add(l_道.AsSpan(0, l_長さ).ToArray());
                    if (l_見つけた道群.Count > C_道の数の上限)
                    {
                        return null;
                    }
                }
                else if (l_長さ < p_長さの上限)
                {
                    var l_末尾 = l_道[l_長さ - 1];
                    var l_最多 = 0;
                    for (byte l_塩基 = 0; l_塩基 < C_塩基の数; l_塩基++)
                    {
                        if (l_塩基 != l_末尾)
                        {
                            l_最多 = Math.Max(l_最多, this.Get_数(l_節, l_塩基));
                        }
                    }

                    for (byte l_塩基 = 0; l_最多 >= p_下限 && l_塩基 < C_塩基の数; l_塩基++)
                    {
                        var l_数 = l_塩基 == l_末尾 ? 0 : this.Get_数(l_節, l_塩基);
                        if (l_数 >= p_下限 && l_数 >= p_割合 * l_最多)
                        {
                            l_待ち.Push((l_長さ, l_塩基));
                        }
                    }
                }

                if (!l_待ち.TryPop(out var l_次))
                {
                    return l_見つけた道群;
                }

                l_道[l_次.A_長さ] = l_次.A_塩基;
                l_累積[l_次.A_長さ + 1] = (l_累積[l_次.A_長さ] * C_ハッシュの底) + (ulong)(l_次.A_塩基 + 1);
                l_長さ = l_次.A_長さ + 1;
            }
        }

        /// <summary>
        /// 道の辺の数の最小値を返す
        /// </summary>
        /// <param name="p_道">道</param>
        /// <returns>最小値</returns>
        public int Get_支え(ReadOnlySpan<byte> p_道)
        {
            var l_最小 = int.MaxValue;
            for (var l_位置 = 0; l_位置 + this._k長 < p_道.Length; l_位置++)
            {
                l_最小 = Math.Min(l_最小, this.Get_数(Get_ハッシュ(p_道.Slice(l_位置, this._k長)), p_道[l_位置 + this._k長]));
            }

            return l_最小;
        }

        /// <summary>
        /// 道の連なりごとの長さを、同じ (k+1)-mer を持つリードの中央値 (偶数本なら小さい方) で決める<br/>
        /// (k+1)-mer の中央で決まらない道の両端は、両側の片の長さを使う
        /// </summary>
        /// <param name="p_道">道</param>
        /// <param name="p_始めの長さ群">始めの k-mer の連なりの長さ</param>
        /// <param name="p_終わりの長さ群">終わりの k-mer の連なりの長さ</param>
        /// <returns>道の連なりごとの長さ</returns>
        public int[] Get_連なりの長さ群(ReadOnlySpan<byte> p_道, ReadOnlySpan<int> p_始めの長さ群, ReadOnlySpan<int> p_終わりの長さ群)
        {
            var l_k長 = this._k長;
            var l_中央 = (l_k長 / 2) + 1;
            var l_辺群 = new ulong[p_道.Length - l_k長];
            Dictionary<ulong, List<byte>> l_長さの表 = [];
            for (var l_位置 = 0; l_位置 < l_辺群.Length; l_位置++)
            {
                l_辺群[l_位置] = Get_ハッシュ(p_道.Slice(l_位置, l_k長 + 1));
                _ = l_長さの表.TryAdd(l_辺群[l_位置], []);
            }

            var l_抜ける冪 = this._k乗 * C_ハッシュの底;
            foreach (var l_リード in this._リード群)
            {
                if (l_リード.Length <= l_k長)
                {
                    continue;
                }

                foreach (var l_Is逆 in new[] { false, true, })
                {
                    var l_値 = 0UL;
                    for (var l_位置 = 0; l_位置 < l_リード.Length; l_位置++)
                    {
                        l_値 = (l_値 * C_ハッシュの底) + (ulong)(Get_リードの塩基(l_リード, l_位置, l_Is逆) + 1);
                        if (l_位置 > l_k長)
                        {
                            l_値 -= (ulong)(Get_リードの塩基(l_リード, l_位置 - l_k長 - 1, l_Is逆) + 1) * l_抜ける冪;
                        }

                        if (l_位置 >= l_k長 && l_長さの表.TryGetValue(l_値, out var l_一覧))
                        {
                            var l_中央の位置 = l_位置 - l_k長 + l_中央;
                            l_一覧.Add((byte)(l_リード[l_Is逆 ? l_リード.Length - 1 - l_中央の位置 : l_中央の位置] >> C_塩基のビット数));
                        }
                    }
                }
            }

            var l_結果 = new int[p_道.Length];
            for (var l_位置 = 0; l_位置 < l_辺群.Length; l_位置++)
            {
                var l_一覧 = l_長さの表[l_辺群[l_位置]];
                l_一覧.Sort();
                l_結果[l_位置 + l_中央] = l_一覧.Count == 0 ? 1 : l_一覧[(l_一覧.Count - 1) / 2];
            }

            for (var l_位置 = 0; l_位置 < p_道.Length; l_位置++)
            {
                if (l_結果[l_位置] > 0)
                {
                    continue;
                }

                var l_終わりの位置 = l_位置 - (p_道.Length - l_k長);
                l_結果[l_位置] = l_位置 < l_中央 ? p_始めの長さ群[l_位置] : l_終わりの位置 >= 0 ? p_終わりの長さ群[l_終わりの位置] : 1;
            }

            return l_結果;
        }

        /// <summary>
        /// 配列に沿う道から分かれて、道に戻らずに長く続く枝のうち、道の辺の数に対する比が最も大きいものの比を返す (両方の向きで調べる)
        /// </summary>
        /// <param name="p_配列">畳んだ塩基の番号の列</param>
        /// <returns>比の最大、長い枝が無ければ 0</returns>
        public double Get_分かれの比(ReadOnlySpan<byte> p_配列)
        {
            var l_逆向き = new byte[p_配列.Length];
            for (var l_位置 = 0; l_位置 < p_配列.Length; l_位置++)
            {
                var l_塩基 = p_配列[p_配列.Length - 1 - l_位置];
                l_逆向き[l_位置] = l_塩基 < C_塩基の数 ? (byte)(C_塩基のマスク - l_塩基) : C_塩基以外;
            }

            return Math.Max(this.Get_片向きの分かれの比(p_配列), this.Get_片向きの分かれの比(l_逆向き));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 塩基の文字の番号を返す
        /// </summary>
        /// <param name="p_塩基">大文字の塩基</param>
        /// <returns>A・C・G・T なら 0〜3、ほかは 4</returns>
        private static byte Get_塩基番号(char p_塩基)
        {
            var l_番号 = Consts.塩基文字.IndexOf(p_塩基);
            return l_番号 < 0 ? C_塩基以外 : (byte)l_番号;
        }

        /// <summary>
        /// 詰めたリードの、向きを考えた位置の塩基の番号を返す
        /// </summary>
        /// <param name="p_リード">詰めたリード</param>
        /// <param name="p_位置">位置</param>
        /// <param name="p_Is逆">逆相補の向きで読むか</param>
        /// <returns>塩基の番号</returns>
        private static int Get_リードの塩基(byte[] p_リード, int p_位置, bool p_Is逆)
        {
            return p_Is逆 ? C_塩基のマスク - (p_リード[p_リード.Length - 1 - p_位置] & C_塩基のマスク) : p_リード[p_位置] & C_塩基のマスク;
        }

        /// <summary>
        /// ハッシュの底の冪を返す
        /// </summary>
        /// <param name="p_指数">指数</param>
        /// <returns>冪</returns>
        private static ulong Get_冪(int p_指数)
        {
            var l_値 = 1UL;
            for (var l_回数 = 0; l_回数 < p_指数; l_回数++)
            {
                l_値 *= C_ハッシュの底;
            }

            return l_値;
        }

        /// <summary>
        /// 塩基の番号の列のハッシュを返す
        /// </summary>
        /// <param name="p_配列">塩基の番号の列</param>
        /// <returns>ハッシュ</returns>
        private static ulong Get_ハッシュ(ReadOnlySpan<byte> p_配列)
        {
            var l_値 = 0UL;
            foreach (var l_塩基 in p_配列)
            {
                l_値 = (l_値 * C_ハッシュの底) + (ulong)(l_塩基 + 1);
            }

            return l_値;
        }

        /// <summary>
        /// k-mer の後ろに塩基が続く (k+1)-mer がリードに出た数を返す
        /// </summary>
        /// <param name="p_節">k-mer のハッシュ</param>
        /// <param name="p_塩基">続く塩基の番号</param>
        /// <returns>数</returns>
        private int Get_数(ulong p_節, byte p_塩基)
        {
            return this._辺の数.GetValueOrDefault((p_節 * C_ハッシュの底) + (ulong)(p_塩基 + 1));
        }

        /// <summary>
        /// 一方の向きで、道から分かれて長く続く枝の比の最大を返す
        /// </summary>
        /// <param name="p_配列">畳んだ塩基の番号の列</param>
        /// <returns>比の最大</returns>
        private double Get_片向きの分かれの比(ReadOnlySpan<byte> p_配列)
        {
            var l_k長 = this._k長;
            HashSet<ulong> l_道の節群 = [];
            for (var l_位置 = 0; l_位置 + l_k長 <= p_配列.Length; l_位置++)
            {
                _ = l_道の節群.Add(Get_ハッシュ(p_配列.Slice(l_位置, l_k長)));
            }

            var l_最大 = 0D;
            var l_枝 = new byte[l_k長];
            for (var l_位置 = 0; l_位置 + l_k長 < p_配列.Length; l_位置++)
            {
                var l_節 = Get_ハッシュ(p_配列.Slice(l_位置, l_k長));
                var l_道の数 = this.Get_数(l_節, p_配列[l_位置 + l_k長]);
                for (byte l_塩基 = 0; l_塩基 < C_塩基の数; l_塩基++)
                {
                    if (l_塩基 == p_配列[l_位置 + l_k長] || l_塩基 == p_配列[l_位置 + l_k長 - 1])
                    {
                        continue;
                    }

                    var l_数 = this.Get_数(l_節, l_塩基);
                    if (l_数 < C_分かれに要る数 || l_数 < C_分かれに要る比 * l_道の数)
                    {
                        continue;
                    }

                    p_配列.Slice(l_位置 + 1, l_k長 - 1).CopyTo(l_枝);
                    l_枝[l_k長 - 1] = l_塩基;
                    if (this.Is長い枝(l_枝, l_道の節群))
                    {
                        l_最大 = Math.Max(l_最大, (double)l_数 / Math.Max(1, l_道の数));
                    }
                }
            }

            return l_最大;
        }

        /// <summary>
        /// k-mer から最多の辺を辿り、道に戻らず行き止まりにもならずに長く続くかを調べる
        /// </summary>
        /// <param name="p_始め">始めの k-mer</param>
        /// <param name="p_道の節群">道の k-mer のハッシュ</param>
        /// <returns>長く続けば true</returns>
        private bool Is長い枝(ReadOnlySpan<byte> p_始め, HashSet<ulong> p_道の節群)
        {
            var l_k長 = this._k長;
            var l_枝 = new byte[l_k長 + C_枝を辿る長さ];
            p_始め.CopyTo(l_枝);
            for (var l_長さ = l_k長; l_長さ < l_枝.Length; l_長さ++)
            {
                var l_節 = Get_ハッシュ(l_枝.AsSpan(l_長さ - l_k長, l_k長));
                if (p_道の節群.Contains(l_節))
                {
                    return false;
                }

                var l_最多 = 0;
                byte l_次の塩基 = 0;
                for (byte l_塩基 = 0; l_塩基 < C_塩基の数; l_塩基++)
                {
                    var l_数 = l_塩基 == l_枝[l_長さ - 1] ? 0 : this.Get_数(l_節, l_塩基);
                    if (l_数 >= l_最多)
                    {
                        l_最多 = l_数;
                        l_次の塩基 = l_塩基;
                    }
                }

                if (l_最多 < C_分かれに要る数)
                {
                    return false;
                }

                l_枝[l_長さ] = l_次の塩基;
            }

            return true;
        }

        #endregion
    }
}
