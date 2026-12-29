namespace Tsumugi.Utilities
{
    /// <summary>
    /// 同じ種を持つ場所 (ReadMinimizerIndex の束) を、種から先に続くリードの配列の順に並べたもの<br/>
    /// 同じ塩基の連なりの種は何十万か所にもあり、問い合わせのたびに全部を照らすと遅い。並べておけば、続きの配列で始まる場所を二分探索で絞れる<br/>
    /// 順鎖は種の先頭から右へ、逆鎖は種の末尾から左へ相補を読んだ配列で並べる。リードの端で終わる配列は、それで始まる長い配列より前に置く
    /// </summary>
    internal sealed class 並べた束
    {
        #region 定数

        /// <summary>
        /// 1 語に詰める塩基の数
        /// </summary>
        private const int C_語あたりの塩基数 = 32;

        #endregion

        #region 内部変数

        /// <summary>
        /// 2 bit で詰めたリード (ReadMinimizerIndex のものを共有する)
        /// </summary>
        private readonly ulong[] _語;

        /// <summary>
        /// 区間の最後の文字の位置の印 (ReadMinimizerIndex のものを共有する)
        /// </summary>
        private readonly ulong[] _末尾印;

        /// <summary>
        /// 種から右へ読んだ配列の順の、種の開始位置
        /// </summary>
        private readonly long[] _順の並び;

        /// <summary>
        /// 種の末尾から左へ相補を読んだ配列の順の、種の開始位置
        /// </summary>
        private readonly long[] _逆の並び;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 束を 2 つの向きで並べる
        /// </summary>
        /// <param name="p_語">2 bit で詰めたリード</param>
        /// <param name="p_末尾印">区間の最後の文字の位置の印</param>
        /// <param name="p_場所群">束の項目の、種の開始位置 (中で並べ替える)</param>
        public 並べた束(ulong[] p_語, ulong[] p_末尾印, long[] p_場所群)
        {
            this._語 = p_語;
            this._末尾印 = p_末尾印;
            this._順の並び = p_場所群;
            this._逆の並び = [.. p_場所群];
            Parallel.Invoke(
                () => Array.Sort(this._順の並び, (a, b) => this.Get_比べた結果(a, b, false)),
                () => Array.Sort(this._逆の並び, (a, b) => this.Get_比べた結果(a, b, true)));
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 種から読んだ配列が、渡した配列で始まる場所を返す
        /// </summary>
        /// <param name="p_続き">種から先の配列を 2 bit で詰めたもの (種を含む)</param>
        /// <param name="p_長さ">p_続き の塩基数</param>
        /// <param name="p_Is逆鎖">種の末尾から左へ相補を読むか</param>
        /// <returns>種の開始位置の並び</returns>
        public ReadOnlySpan<long> Get_続きで始まる場所群(ReadOnlySpan<ulong> p_続き, int p_長さ, bool p_Is逆鎖)
        {
            var l_並び = p_Is逆鎖 ? this._逆の並び : this._順の並び;
            var l_始め = this.Get_境目(l_並び, 0, p_続き, p_長さ, p_Is逆鎖, 0);
            var l_終わり = this.Get_境目(l_並び, l_始め, p_続き, p_長さ, p_Is逆鎖, 1);
            return l_並び.AsSpan(l_始め, l_終わり - l_始め);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 渡した配列と比べた結果が p_下限 以上になる最初の番号を、二分探索で求める
        /// </summary>
        /// <param name="p_並び">並べた場所</param>
        /// <param name="p_始め">探し始める番号</param>
        /// <param name="p_続き">2 bit で詰めた配列</param>
        /// <param name="p_長さ">p_続き の塩基数</param>
        /// <param name="p_Is逆鎖">種の末尾から左へ相補を読むか</param>
        /// <param name="p_下限">比べた結果の下限 (0 なら p_続き で始まる最初、1 ならその終わりの次)</param>
        /// <returns>番号 (無ければ並びの長さ)</returns>
        private int Get_境目(long[] p_並び, int p_始め, ReadOnlySpan<ulong> p_続き, int p_長さ, bool p_Is逆鎖, int p_下限)
        {
            var (l_下, l_上) = (p_始め, p_並び.Length);
            while (l_下 < l_上)
            {
                var l_中 = l_下 + ((l_上 - l_下) / 2);
                if (this.Get_続きと比べた結果(p_並び[l_中], p_続き, p_長さ, p_Is逆鎖) < p_下限)
                {
                    l_下 = l_中 + 1;
                }
                else
                {
                    l_上 = l_中;
                }
            }

            return l_下;
        }

        /// <summary>
        /// 種から読んだ配列の先頭を、渡した配列と比べる
        /// </summary>
        /// <param name="p_場所">種の開始位置</param>
        /// <param name="p_続き">2 bit で詰めた配列</param>
        /// <param name="p_長さ">p_続き の塩基数</param>
        /// <param name="p_Is逆鎖">種の末尾から左へ相補を読むか</param>
        /// <returns>前なら負、p_続き で始まれば 0、後なら正 (p_続き より短く、そこまで同じなら前)</returns>
        private int Get_続きと比べた結果(long p_場所, ReadOnlySpan<ulong> p_続き, int p_長さ, bool p_Is逆鎖)
        {
            var l_ある長さ = Math.Min(p_長さ, this.Get_端までの長さ(p_場所, p_Is逆鎖));
            for (var l_番号 = 0; l_番号 * C_語あたりの塩基数 < l_ある長さ; l_番号++)
            {
                var l_マスク = Get_マスク(l_ある長さ - (l_番号 * C_語あたりの塩基数));
                var l_結果 = (this.Get_語(p_場所, l_番号, p_Is逆鎖) & l_マスク).CompareTo(p_続き[l_番号] & l_マスク);
                if (l_結果 != 0)
                {
                    return l_結果;
                }
            }

            return l_ある長さ < p_長さ ? -1 : 0;
        }

        /// <summary>
        /// 2 つの場所の、種から読んだ配列を比べる
        /// </summary>
        /// <param name="p_a">種の開始位置</param>
        /// <param name="p_b">種の開始位置</param>
        /// <param name="p_Is逆鎖">種の末尾から左へ相補を読むか</param>
        /// <returns>a が前なら負、同じなら位置の差の符号、後なら正</returns>
        private int Get_比べた結果(long p_a, long p_b, bool p_Is逆鎖)
        {
            var (l_aの長さ, l_bの長さ) = (this.Get_端までの長さ(p_a, p_Is逆鎖), this.Get_端までの長さ(p_b, p_Is逆鎖));
            var l_短い方 = Math.Min(l_aの長さ, l_bの長さ);
            for (var l_番号 = 0; l_番号 * C_語あたりの塩基数 < l_短い方; l_番号++)
            {
                var l_マスク = Get_マスク(l_短い方 - (l_番号 * C_語あたりの塩基数));
                var l_結果 = (this.Get_語(p_a, l_番号, p_Is逆鎖) & l_マスク).CompareTo(this.Get_語(p_b, l_番号, p_Is逆鎖) & l_マスク);
                if (l_結果 != 0)
                {
                    return l_結果;
                }
            }

            return l_aの長さ != l_bの長さ ? l_aの長さ.CompareTo(l_bの長さ) : p_a.CompareTo(p_b);
        }

        /// <summary>
        /// 語の上から p_塩基数 塩基だけを残すマスク
        /// </summary>
        /// <param name="p_塩基数">残す塩基の数 (1 以上)</param>
        /// <returns>マスク</returns>
        private static ulong Get_マスク(int p_塩基数)
        {
            return p_塩基数 >= C_語あたりの塩基数 ? ulong.MaxValue : ulong.MaxValue << (64 - (2 * p_塩基数));
        }

        /// <summary>
        /// 種から読んだ配列の、p_番号 番目の 32 塩基 (リードの端より先は不定)
        /// </summary>
        /// <param name="p_場所">種の開始位置</param>
        /// <param name="p_番号">32 塩基ごとの番号</param>
        /// <param name="p_Is逆鎖">種の末尾から左へ相補を読むか</param>
        /// <returns>詰めた 32 塩基</returns>
        private ulong Get_語(long p_場所, int p_番号, bool p_Is逆鎖)
        {
            return p_Is逆鎖
                ? TrustedKmerIndex.Get_逆相補_語(this.Get_32塩基(p_場所 + ReadMinimizerIndex.C_種長 - ((p_番号 + 1L) * C_語あたりの塩基数)))
                : this.Get_32塩基(p_場所 + ((long)p_番号 * C_語あたりの塩基数));
        }

        /// <summary>
        /// 位置から右へ 32 塩基 (詰めたリードの外は 0)
        /// </summary>
        /// <param name="p_位置">始まりの位置 (負でもよい)</param>
        /// <returns>詰めた 32 塩基</returns>
        private ulong Get_32塩基(long p_位置)
        {
            var l_語番号 = p_位置 >> 5;
            var l_ずれ = (int)(p_位置 & 31L) * 2;
            var l_左 = l_語番号 >= 0L && l_語番号 < this._語.LongLength ? this._語[l_語番号] : 0UL;
            if (l_ずれ == 0)
            {
                return l_左;
            }

            var l_右 = l_語番号 + 1L >= 0L && l_語番号 + 1L < this._語.LongLength ? this._語[l_語番号 + 1L] : 0UL;
            return (l_左 << l_ずれ) | (l_右 >> (64 - l_ずれ));
        }

        /// <summary>
        /// 種から読んで、リード (区間) の端までに読める塩基の数
        /// </summary>
        /// <param name="p_場所">種の開始位置</param>
        /// <param name="p_Is逆鎖">種の末尾から左へ読むか</param>
        /// <returns>塩基の数 (種を含む)</returns>
        private int Get_端までの長さ(long p_場所, bool p_Is逆鎖)
        {
            if (!p_Is逆鎖)
            {
                var l_語番号 = p_場所 / 64L;
                var l_印 = this._末尾印[l_語番号] & (ulong.MaxValue << (int)(p_場所 % 64L));
                while (l_印 == 0UL)
                {
                    l_印 = this._末尾印[++l_語番号];
                }

                return (int)((l_語番号 * 64L) + System.Numerics.BitOperations.TrailingZeroCount(l_印) - p_場所 + 1L);
            }

            var l_種の末尾 = p_場所 + ReadMinimizerIndex.C_種長 - 1L;
            if (p_場所 == 0L)
            {
                return (int)(l_種の末尾 + 1L);
            }

            var l_左の語番号 = (p_場所 - 1L) / 64L;
            var l_左の印 = this._末尾印[l_左の語番号] & (ulong.MaxValue >> (int)(63L - ((p_場所 - 1L) % 64L)));
            while (l_左の印 == 0UL && l_左の語番号 > 0L)
            {
                l_左の印 = this._末尾印[--l_左の語番号];
            }

            var l_前の末尾 = l_左の印 == 0UL ? -1L : (l_左の語番号 * 64L) + 63L - System.Numerics.BitOperations.LeadingZeroCount(l_左の印);
            return (int)(l_種の末尾 - l_前の末尾);
        }

        #endregion
    }
}
