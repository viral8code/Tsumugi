using System.Runtime.CompilerServices;

namespace Tsuzuri.Utilities
{
    /// <summary>
    /// 信頼できる k-mer の鍵だけを持つ開番地の表 (k は 64 以下。まとめて引くと、メモリの読み待ちを重ねられる)
    /// </summary>
    internal sealed class 信頼kmer表
    {
        #region 定数

        /// <summary>
        /// 1 度にまとめて引く数
        /// </summary>
        private const int C_まとめて引く数 = 64;

        /// <summary>
        /// 枠のうち、使う割合の上限
        /// </summary>
        private const double C_埋める割合 = 0.65D;

        #endregion

        #region 内部変数

        /// <summary>
        /// 枠 (0 は空き)
        /// </summary>
        private readonly UInt128[] _枠;

        /// <summary>
        /// 0 と書く k-mer (A だけの並び) が入っているか
        /// </summary>
        private bool _Hasゼロ;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// k-mer 群から表を作る
        /// </summary>
        /// <param name="p_パック値群">信頼できる k-mer の正規形 (重なりは無い)</param>
        /// <param name="p_件数">k-mer の数</param>
        public 信頼kmer表(IEnumerable<UInt128> p_パック値群, int p_件数)
        {
            this._枠 = new UInt128[(int)Math.Min(Array.MaxLength, (long)(p_件数 / C_埋める割合) + C_まとめて引く数)];
            var l_束 = new UInt128[C_まとめて引く数];
            var l_溜めた数 = 0;
            foreach (var l_鍵 in p_パック値群)
            {
                l_束[l_溜めた数++] = l_鍵;
                if (l_溜めた数 == l_束.Length)
                {
                    this.V_入れる(l_束);
                    l_溜めた数 = 0;
                }
            }

            this.V_入れる(l_束.AsSpan(0, l_溜めた数));
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// k-mer が入っているか
        /// </summary>
        /// <param name="p_鍵">正規形のパック値</param>
        /// <returns>入っていれば true</returns>
        public bool Haskmer(UInt128 p_鍵)
        {
            return this.Haskmer(p_鍵, this.Get_初めの番号(p_鍵));
        }

        /// <summary>
        /// k-mer をまとめて引く (初めの枠を先に読み、待ちを重ねてから答えを決める)
        /// </summary>
        /// <param name="p_鍵群">正規形のパック値</param>
        /// <param name="p_答え">入っているかの書き込み先</param>
        public void V_引く(ReadOnlySpan<UInt128> p_鍵群, Span<bool> p_答え)
        {
            Span<int> l_番号群 = stackalloc int[C_まとめて引く数];
            for (var l_始め = 0; l_始め < p_鍵群.Length; l_始め += C_まとめて引く数)
            {
                var l_鍵群 = p_鍵群.Slice(l_始め, Math.Min(C_まとめて引く数, p_鍵群.Length - l_始め));
                var l_書く先 = p_答え.Slice(l_始め, l_鍵群.Length);
                for (var l_位置 = 0; l_位置 < l_鍵群.Length; l_位置++)
                {
                    var l_番号 = this.Get_初めの番号(l_鍵群[l_位置]);
                    l_番号群[l_位置] = l_番号;
                    l_書く先[l_位置] = this._枠[l_番号] == l_鍵群[l_位置];
                }

                for (var l_位置 = 0; l_位置 < l_鍵群.Length; l_位置++)
                {
                    if (!l_書く先[l_位置] || l_鍵群[l_位置] == UInt128.Zero)
                    {
                        l_書く先[l_位置] = this.Haskmer(l_鍵群[l_位置], l_番号群[l_位置]);
                    }
                }
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 初めに見る枠の番号
        /// </summary>
        /// <param name="p_鍵">正規形のパック値</param>
        /// <returns>枠の番号</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private int Get_初めの番号(UInt128 p_鍵)
        {
            return (int)Math.BigMul(ブルームフィルタ.Get_ハッシュ(p_鍵), (ulong)this._枠.Length, out _);
        }

        /// <summary>
        /// 初めの枠から空きに当たるまで見て、k-mer が入っているかを返す
        /// </summary>
        /// <param name="p_鍵">正規形のパック値</param>
        /// <param name="p_番号">初めに見る枠の番号</param>
        /// <returns>入っていれば true</returns>
        private bool Haskmer(UInt128 p_鍵, int p_番号)
        {
            if (p_鍵 == UInt128.Zero)
            {
                return this._Hasゼロ;
            }

            var l_番号 = p_番号;
            while (this._枠[l_番号] != UInt128.Zero)
            {
                if (this._枠[l_番号] == p_鍵)
                {
                    return true;
                }

                l_番号 = l_番号 + 1 == this._枠.Length ? 0 : l_番号 + 1;
            }

            return false;
        }

        /// <summary>
        /// k-mer をまとめて入れる
        /// </summary>
        /// <param name="p_鍵群">正規形のパック値</param>
        private void V_入れる(ReadOnlySpan<UInt128> p_鍵群)
        {
            Span<int> l_番号群 = stackalloc int[C_まとめて引く数];
            UInt128 l_読んだ値 = 0;
            for (var l_位置 = 0; l_位置 < p_鍵群.Length; l_位置++)
            {
                l_番号群[l_位置] = this.Get_初めの番号(p_鍵群[l_位置]);
                l_読んだ値 |= this._枠[l_番号群[l_位置]];
            }

            // 読んだ値を使い、先に読む所が最適化で消えないようにする
            GC.KeepAlive(l_読んだ値 == UInt128.Zero ? this : this._枠);

            for (var l_位置 = 0; l_位置 < p_鍵群.Length; l_位置++)
            {
                if (p_鍵群[l_位置] == UInt128.Zero)
                {
                    this._Hasゼロ = true;
                    continue;
                }

                var l_番号 = l_番号群[l_位置];
                while (this._枠[l_番号] != UInt128.Zero)
                {
                    l_番号 = l_番号 + 1 == this._枠.Length ? 0 : l_番号 + 1;
                }

                this._枠[l_番号] = p_鍵群[l_位置];
            }
        }

        #endregion
    }
}
