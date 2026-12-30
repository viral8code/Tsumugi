using Tsumugi.Models.Foundation;
using Tsumugi.Utilities;

namespace Tsumugi.Cores.Scaffolding
{
    /// <summary>
    /// 配列の k-mer (正準形) から、その k-mer を端に持つギャップの番号を引く索引 (キーごとに一覧を持たず、ギャップが 1 つならその番号を値に持つ)
    /// </summary>
    internal sealed class ギャップkmer索引
    {
        #region 定数

        /// <summary>
        /// 1 語に収まる k 長の上限
        /// </summary>
        private const int C_1語のk長の上限 = 32;

        /// <summary>
        /// リードを照らす間に、足し終えたことを覚えておく一覧の数
        /// </summary>
        private const int C_覚える一覧の数 = 16;

        /// <summary>
        /// 種の位置の数がこれ以下なら、印をスタックに置く
        /// </summary>
        private const int C_スタックに置く種の数 = 512;

        /// <summary>
        /// 1 語に詰める塩基の数
        /// </summary>
        private const int C_1語の塩基数 = 32;

        /// <summary>
        /// 詰めた語をスタックに置くリードの長さの上限
        /// </summary>
        private const int C_スタックに置くリード長 = 1_024;

        #endregion

        #region 内部変数

        /// <summary>
        /// k 長
        /// </summary>
        private readonly int _k長;

        /// <summary>
        /// k が 32 以下のときの表
        /// </summary>
        private readonly ギャップkmer表<ulong>? _短い表;

        /// <summary>
        /// k が 32 を超えるときの表 (キーは 128 bit に詰めるか混ぜた値)
        /// </summary>
        private readonly ギャップkmer表<UInt128>? _長い表;

        /// <summary>
        /// ギャップが 2 つ以上あるキーの番号の一覧 (値はこの番号のビット反転)
        /// </summary>
        private readonly List<List<int>> _複数の一覧 = [];

        #endregion

        #region プロパティ

        /// <summary>
        /// 登録したキーの数
        /// </summary>
        public int A_キー数 => this._短い表?.A_鍵の数 ?? this._長い表!.A_鍵の数;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 空の索引を作る
        /// </summary>
        /// <param name="p_k長">k 長</param>
        public ギャップkmer索引(int p_k長)
        {
            this._k長 = p_k長;
            if (p_k長 <= C_1語のk長の上限)
            {
                this._短い表 = new ギャップkmer表<ulong>();
            }
            else
            {
                this._長い表 = new ギャップkmer表<UInt128>();
            }
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 配列の k-mer を、どのギャップの端かと一緒に登録する (同じキーに同じギャップは 1 回だけ、番号は入れた順)
        /// </summary>
        /// <param name="p_配列">元の配列</param>
        /// <param name="p_ギャップ番号">ギャップの番号</param>
        public void V_登録_配列(string p_配列, int p_ギャップ番号)
        {
            if (this._短い表 is { } l_短い表)
            {
                var l_窓 = new SmallRollingKmer(this._k長);
                foreach (var l_塩基 in p_配列)
                {
                    if (l_窓.Is成功_追加(l_塩基, out var l_鍵))
                    {
                        this.V_登録(l_短い表, l_鍵, p_ギャップ番号);
                    }
                }

                return;
            }

            var l_広い窓 = new WideRollingKmer(this._k長);
            foreach (var l_塩基 in p_配列)
            {
                if (l_広い窓.Is成功_追加(l_塩基, out var l_鍵))
                {
                    this.V_登録(this._長い表!, Get_詰めた鍵(l_鍵), p_ギャップ番号);
                }
            }
        }

        /// <summary>
        /// リードの k-mer が端に当たるギャップの番号を、見つけた順に返す (登録の途中で呼ばないこと)
        /// </summary>
        /// <param name="p_リード">リードの配列</param>
        /// <returns>当たったギャップの番号、無ければ null</returns>
        public HashSet<int>? Get_一致するギャップ(string p_リード)
        {
            return p_リード.Length < this._k長 ? null : this.Get_一致するギャップ(p_リード, 0, p_リード.Length - this._k長 + 1, [], 1);
        }

        /// <summary>
        /// リードの種をふるいに掛け、残った種を含む k-mer だけを引いて、端に当たるギャップの番号を見つけた順に返す<br/>
        /// ふるいに索引の配列の種を全部入れてあれば、全部の k-mer を引いたときと同じ答えになる
        /// </summary>
        /// <param name="p_リード">リードの配列</param>
        /// <param name="p_種のふるい">登録した配列の種をすべて入れたふるい</param>
        /// <param name="p_種長">種の長さ (32 以下、k 以下)</param>
        /// <returns>当たったギャップの番号、無ければ null</returns>
        public HashSet<int>? Get_一致するギャップ(string p_リード, ブルームフィルタ p_種のふるい, int p_種長)
        {
            var l_間隔 = this._k長 - p_種長 + 1;
            var l_種の数 = Get_種の数(p_リード.Length, p_種長, this._k長);
            if (l_種の数 == 0)
            {
                return null;
            }

            var l_残る種 = l_種の数 <= C_スタックに置く種の数 ? stackalloc bool[l_種の数] : new bool[l_種の数];
            if (Get_残る種の数(p_リード, p_種のふるい, p_種長, this._k長, l_残る種) == 0)
            {
                return null;
            }

            var l_初めの種 = l_残る種.IndexOf(true);
            var l_終わりの種 = l_残る種.LastIndexOf(true);
            return this.Get_一致するギャップ(p_リード, l_初めの種 * l_間隔, Math.Min((l_終わりの種 + 1) * l_間隔, p_リード.Length - this._k長 + 1), l_残る種, l_間隔);
        }

        /// <summary>
        /// 種を取る位置の数 (k-mer の始まりを間隔ごとに区切った、区切りの数と同じ)
        /// </summary>
        /// <param name="p_リード長">リードの長さ</param>
        /// <param name="p_種長">種の長さ</param>
        /// <param name="p_k長">k 長</param>
        /// <returns>種の数</returns>
        public static int Get_種の数(int p_リード長, int p_種長, int p_k長)
        {
            return p_リード長 < p_k長 ? 0 : (p_リード長 - p_種長 + 1) / (p_k長 - p_種長 + 1);
        }

        /// <summary>
        /// リードの種を間隔を空けて取り、ふるいに残るものに印を付ける<br/>
        /// b 番目の種は、b 番目の区切りから始まる k-mer の全部に含まれるので、k-mer が一致すればその区切りの種は必ず残る
        /// </summary>
        /// <param name="p_リード">リードの配列</param>
        /// <param name="p_種のふるい">探す k-mer の種をすべて入れたふるい</param>
        /// <param name="p_種長">種の長さ (32 以下、k 以下)</param>
        /// <param name="p_k長">k 長</param>
        /// <param name="p_残る種">印の書き込み先 (長さは種の数)</param>
        /// <returns>残った種の数</returns>
        public static int Get_残る種の数(string p_リード, ブルームフィルタ p_種のふるい, int p_種長, int p_k長, Span<bool> p_残る種)
        {
            var l_間隔 = p_k長 - p_種長 + 1;
            Span<ulong> l_語群 = stackalloc ulong[(C_スタックに置くリード長 / C_1語の塩基数) + 1];
            var l_Is詰めた = Is成功_詰める(p_リード, l_語群);
            var l_窓 = new SmallRollingKmer(p_種長);
            var l_読み終え = 0;
            Span<ulong> l_ハッシュ群 = stackalloc ulong[ブルームフィルタ.C_まとめて引く数];
            Span<int> l_種の番号群 = stackalloc int[ブルームフィルタ.C_まとめて引く数];
            var l_溜めた数 = 0;
            var l_残った数 = 0;
            for (var l_種の番号 = 0; l_種の番号 < p_残る種.Length; l_種の番号++)
            {
                var l_種の位置 = (l_種の番号 * l_間隔) + l_間隔 - 1;
                if (l_Is詰めた)
                {
                    l_読み終え = l_種の位置 + p_種長;
                }
                else if (l_種の位置 > l_読み終え)
                {
                    l_窓 = new SmallRollingKmer(p_種長);
                    l_読み終え = l_種の位置;
                }

                var l_Is揃い = l_Is詰めた;
                var l_キー = l_Is詰めた ? Get_切り出した正規形(l_語群, l_種の位置, p_種長) : 0UL;
                for (; l_読み終え < l_種の位置 + p_種長; l_読み終え++)
                {
                    l_Is揃い = l_窓.Is成功_追加(p_リード[l_読み終え], out l_キー);
                }

                p_残る種[l_種の番号] = false;
                if (l_Is揃い)
                {
                    l_ハッシュ群[l_溜めた数] = ブルームフィルタ.Get_混合(l_キー);
                    l_種の番号群[l_溜めた数++] = l_種の番号;
                }

                if (l_溜めた数 == ブルームフィルタ.C_まとめて引く数 || (l_種の番号 == p_残る種.Length - 1 && l_溜めた数 > 0))
                {
                    var l_候補 = p_種のふるい.Get_候補の印(l_ハッシュ群[..l_溜めた数]);
                    l_残った数 += System.Numerics.BitOperations.PopCount(l_候補);
                    for (var l_溜めた番号 = 0; l_溜めた番号 < l_溜めた数; l_溜めた番号++)
                    {
                        p_残る種[l_種の番号群[l_溜めた番号]] = (l_候補 >> l_溜めた番号 & 1UL) != 0UL;
                    }

                    l_溜めた数 = 0;
                }
            }

            return l_残った数;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 始まりが範囲に入る k-mer のうち、印の付いた区切りにあるものを引く
        /// </summary>
        /// <param name="p_リード">リードの配列</param>
        /// <param name="p_初め">k-mer の始まりの範囲の初め</param>
        /// <param name="p_終わり">k-mer の始まりの範囲の終わり (含まない)</param>
        /// <param name="p_引く区切り">区切りごとの、引くかの印 (空なら全部引く)</param>
        /// <param name="p_間隔">区切りの長さ</param>
        /// <returns>当たったギャップの番号、無ければ null</returns>
        private HashSet<int>? Get_一致するギャップ(string p_リード, int p_初め, int p_終わり, ReadOnlySpan<bool> p_引く区切り, int p_間隔)
        {
            HashSet<int>? l_見つかった = null;
            Span<int> l_足した一覧 = stackalloc int[C_覚える一覧の数];
            var l_足した一覧の数 = 0;
            var l_溜めた数 = 0;
            if (this._短い表 is { } l_短い表)
            {
                Span<ulong> l_鍵群 = stackalloc ulong[ギャップkmer表<ulong>.C_まとめて引く数];
                Span<ulong> l_語群 = stackalloc ulong[(C_スタックに置くリード長 / C_1語の塩基数) + 1];
                if (Is成功_詰める(p_リード, l_語群))
                {
                    for (var l_始まり = p_初め; l_始まり < p_終わり; l_始まり++)
                    {
                        if (!p_引く区切り.IsEmpty && !p_引く区切り[l_始まり / p_間隔])
                        {
                            continue;
                        }

                        l_鍵群[l_溜めた数++] = Get_切り出した正規形(l_語群, l_始まり, this._k長);
                        if (l_溜めた数 == l_鍵群.Length)
                        {
                            this.V_引いて足す(l_短い表, l_鍵群, ref l_見つかった, l_足した一覧, ref l_足した一覧の数);
                            l_溜めた数 = 0;
                        }
                    }

                    this.V_引いて足す(l_短い表, l_鍵群[..l_溜めた数], ref l_見つかった, l_足した一覧, ref l_足した一覧の数);
                    return l_見つかった;
                }

                var l_窓 = new SmallRollingKmer(this._k長);
                for (var l_位置 = p_初め; l_位置 < p_終わり + this._k長 - 1; l_位置++)
                {
                    var l_始まり = l_位置 - this._k長 + 1;
                    if (!l_窓.Is成功_追加(p_リード[l_位置], out var l_鍵) || (!p_引く区切り.IsEmpty && !p_引く区切り[l_始まり / p_間隔]))
                    {
                        continue;
                    }

                    l_鍵群[l_溜めた数++] = l_鍵;
                    if (l_溜めた数 == l_鍵群.Length)
                    {
                        this.V_引いて足す(l_短い表, l_鍵群, ref l_見つかった, l_足した一覧, ref l_足した一覧の数);
                        l_溜めた数 = 0;
                    }
                }

                this.V_引いて足す(l_短い表, l_鍵群[..l_溜めた数], ref l_見つかった, l_足した一覧, ref l_足した一覧の数);
                return l_見つかった;
            }

            Span<UInt128> l_長い鍵群 = stackalloc UInt128[ギャップkmer表<UInt128>.C_まとめて引く数];
            var l_広い窓 = new WideRollingKmer(this._k長);
            for (var l_位置 = p_初め; l_位置 < p_終わり + this._k長 - 1; l_位置++)
            {
                var l_始まり = l_位置 - this._k長 + 1;
                if (!l_広い窓.Is成功_追加(p_リード[l_位置], out var l_鍵) || (!p_引く区切り.IsEmpty && !p_引く区切り[l_始まり / p_間隔]))
                {
                    continue;
                }

                l_長い鍵群[l_溜めた数++] = Get_詰めた鍵(l_鍵);
                if (l_溜めた数 == l_長い鍵群.Length)
                {
                    this.V_引いて足す(this._長い表!, l_長い鍵群, ref l_見つかった, l_足した一覧, ref l_足した一覧の数);
                    l_溜めた数 = 0;
                }
            }

            this.V_引いて足す(this._長い表!, l_長い鍵群[..l_溜めた数], ref l_見つかった, l_足した一覧, ref l_足した一覧の数);
            return l_見つかった;
        }

        /// <summary>
        /// A・C・G・T だけのリードを、先頭の塩基を上位にして 1 塩基 2 bit で詰める
        /// </summary>
        /// <param name="p_リード">リードの配列</param>
        /// <param name="p_語群">書き込み先 (リードの語数より 1 語多く要る)</param>
        /// <returns>詰められれば真、書き込み先に入らないか、ほかの文字があれば偽</returns>
        private static bool Is成功_詰める(string p_リード, Span<ulong> p_語群)
        {
            if (p_リード.Length > (p_語群.Length - 1) * C_1語の塩基数 || p_リード.AsSpan().ContainsAnyExcept("ACGT"))
            {
                return false;
            }

            var l_語 = 0UL;
            for (var l_位置 = 0; l_位置 < p_リード.Length; l_位置++)
            {
                // 文字の 1〜2 bit 目は A=0、C=1、T=2、G=3 なので、T と G を入れ替える
                var l_値 = (uint)p_リード[l_位置] >> 1 & 3U;
                l_語 = (l_語 << 2) | (l_値 ^ (l_値 >> 1));
                if ((l_位置 & (C_1語の塩基数 - 1)) == C_1語の塩基数 - 1)
                {
                    p_語群[l_位置 / C_1語の塩基数] = l_語;
                }
            }

            var l_端数 = p_リード.Length & (C_1語の塩基数 - 1);
            p_語群[p_リード.Length / C_1語の塩基数] = l_端数 == 0 ? 0UL : l_語 << (2 * (C_1語の塩基数 - l_端数));
            return true;
        }

        /// <summary>
        /// 詰めた語から配列を切り出し、逆相補と比べて小さい方を返す (SmallRollingKmer と同じ値)
        /// </summary>
        /// <param name="p_語群">詰めた語</param>
        /// <param name="p_位置">切り出しの始まり</param>
        /// <param name="p_長さ">切り出す長さ (32 以下)</param>
        /// <returns>正規形 (右詰め)</returns>
        private static ulong Get_切り出した正規形(ReadOnlySpan<ulong> p_語群, int p_位置, int p_長さ)
        {
            var l_語の番号 = p_位置 / C_1語の塩基数;
            var l_ずれ = 2 * (p_位置 & (C_1語の塩基数 - 1));
            var l_左詰め = p_語群[l_語の番号] << l_ずれ;
            if (l_ずれ != 0)
            {
                l_左詰め |= p_語群[l_語の番号 + 1] >> (64 - l_ずれ);
            }

            var l_余り = 64 - (2 * p_長さ);
            var l_順 = l_左詰め >> l_余り;
            var l_逆 = System.Buffers.Binary.BinaryPrimitives.ReverseEndianness(~l_順);
            l_逆 = (l_逆 >> 4 & 0x0F0F_0F0F_0F0F_0F0FUL) | (l_逆 & 0x0F0F_0F0F_0F0F_0F0FUL) << 4;
            l_逆 = (l_逆 >> 2 & 0x3333_3333_3333_3333UL) | (l_逆 & 0x3333_3333_3333_3333UL) << 2;
            return Math.Min(l_順, l_逆 >> l_余り);
        }

        /// <summary>
        /// 溜めた k-mer をまとめて引き、当たったギャップの番号を足す
        /// </summary>
        /// <typeparam name="T">詰めた k-mer の型</typeparam>
        /// <param name="p_表">引く表</param>
        /// <param name="p_鍵群">引く k-mer</param>
        /// <param name="p_見つかった">足す先 (初めて当たったときに作る)</param>
        /// <param name="p_足した一覧">足し終えた一覧の値</param>
        /// <param name="p_足した一覧の数">足し終えた一覧の数</param>
        private void V_引いて足す<T>(ギャップkmer表<T> p_表, ReadOnlySpan<T> p_鍵群, ref HashSet<int>? p_見つかった, Span<int> p_足した一覧, ref int p_足した一覧の数) where T : unmanaged, IEquatable<T>
        {
            Span<int> l_値群 = stackalloc int[ギャップkmer表<T>.C_まとめて引く数];
            Span<bool> l_Is登録済み群 = stackalloc bool[ギャップkmer表<T>.C_まとめて引く数];
            p_表.V_引く(p_鍵群, l_値群, l_Is登録済み群);
            for (var l_番号 = 0; l_番号 < p_鍵群.Length; l_番号++)
            {
                if (!l_Is登録済み群[l_番号])
                {
                    continue;
                }

                p_見つかった ??= [];
                var l_値 = l_値群[l_番号];
                if (l_値 >= 0)
                {
                    _ = p_見つかった.Add(l_値);
                    continue;
                }

                // 同じ一覧をもう一度足しても変わらないので飛ばす
                if (p_足した一覧[..Math.Min(p_足した一覧の数, p_足した一覧.Length)].Contains(l_値))
                {
                    continue;
                }

                p_足した一覧[p_足した一覧の数++ % p_足した一覧.Length] = l_値;
                foreach (var l_g in this._複数の一覧[~l_値])
                {
                    _ = p_見つかった.Add(l_g);
                }
            }
        }

        /// <summary>
        /// 1 つのキーにギャップの番号を足す
        /// </summary>
        /// <typeparam name="T">詰めた k-mer の型</typeparam>
        /// <param name="p_表">足す表</param>
        /// <param name="p_鍵">キー</param>
        /// <param name="p_ギャップ番号">ギャップの番号</param>
        private void V_登録<T>(ギャップkmer表<T> p_表, T p_鍵, int p_ギャップ番号) where T : unmanaged, IEquatable<T>
        {
            if (!p_表.Is登録済み(p_鍵, out var l_値))
            {
                p_表.V_入れる(p_鍵, p_ギャップ番号);
                return;
            }

            if (l_値 >= 0)
            {
                if (l_値 != p_ギャップ番号)
                {
                    this._複数の一覧.Add([l_値, p_ギャップ番号]);
                    p_表.V_入れる(p_鍵, ~(this._複数の一覧.Count - 1));
                }

                return;
            }

            // 番号の小さい順に登録するので、同じギャップの 2 回目からは末尾を見るだけで済む (A だけが続く k-mer では一覧が千件を超える)
            var l_一覧 = this._複数の一覧[~l_値];
            if (l_一覧[^1] != p_ギャップ番号 && !l_一覧.Contains(p_ギャップ番号))
            {
                l_一覧.Add(p_ギャップ番号);
            }
        }

        /// <summary>
        /// 鍵を 128 bit にする (k &lt;= 64 はそのままの値、k &gt; 64 は 2 通りに混ぜた 64 bit の値の組)
        /// </summary>
        /// <param name="p_鍵"></param>
        /// <returns></returns>
        private static UInt128 Get_詰めた鍵(KmerKey p_鍵)
        {
            if (p_鍵.A_長さ <= 2 * C_1語のk長の上限)
            {
                return new UInt128(p_鍵.Get_語(0), p_鍵.Get_語(1));
            }

            var l_上位 = KmerKey.C_ハッシュの初期値;
            var l_下位 = KmerKey.C_ハッシュの乗数;
            for (var l_語 = 0; l_語 < (p_鍵.A_長さ + C_1語のk長の上限 - 1) / C_1語のk長の上限; l_語++)
            {
                l_上位 = ブルームフィルタ.Get_混合(l_上位 ^ p_鍵.Get_語(l_語));
                l_下位 = ブルームフィルタ.Get_混合(l_下位 + (p_鍵.Get_語(l_語) * KmerKey.C_ハッシュの初期値));
            }

            return new UInt128(l_上位, l_下位);
        }

        #endregion
    }
}
