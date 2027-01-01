namespace Tsuzuri.Models.Preprocessing
{
    /// <summary>
    /// 1 つの束の k-mer を数える、開番地法の表 (束ごとに空にして使い回す)
    /// </summary>
    /// <typeparam name="T">k-mer の鍵</typeparam>
    /// <param name="p_ハッシュを求める">数えるときに渡すのと同じハッシュを、鍵から求める処理 (広げるときに使う)</param>
    internal sealed class 束の表<T>(Func<T, ulong> p_ハッシュを求める)
        where T : unmanaged, IEquatable<T>
    {
        #region 定数

        /// <summary>
        /// 初めの大きさ (2 の冪)
        /// </summary>
        private const int C_初めの大きさ = 1 << 12;

        /// <summary>
        /// これだけ埋まったら広げる割合の分子 (分母は 8)
        /// </summary>
        private const int C_広げる割合 = 5;

        #endregion

        #region 内部変数

        /// <summary>
        /// 鍵と出現回数を並べた枠 (数えるときに読む場所を 1 か所にするため、別々の配列にしない)
        /// </summary>
        private 束の表の枠<T>[] _枠群 = new 束の表の枠<T>[C_初めの大きさ];

        /// <summary>
        /// 入れた鍵の数
        /// </summary>
        private int _件数;

        #endregion

        #region プロパティ

        /// <summary>
        /// 表の大きさ
        /// </summary>
        public int A_大きさ => this._枠群.Length;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 鍵を数える
        /// </summary>
        /// <param name="p_鍵"></param>
        /// <param name="p_ハッシュ">p_鍵 のハッシュ</param>
        /// <param name="p_回数">足す回数 (1 以上)</param>
        public void V_数える(T p_鍵, ulong p_ハッシュ, uint p_回数 = 1U)
        {
            var l_枠群 = this._枠群;
            var l_マスク = l_枠群.Length - 1;
            var l_場所 = (int)p_ハッシュ & l_マスク;
            while (true)
            {
                ref var l_枠 = ref l_枠群[l_場所];
                if (l_枠.A_回数 == 0U)
                {
                    l_枠.A_鍵 = p_鍵;
                    l_枠.A_回数 = p_回数;
                    break;
                }

                if (l_枠.A_鍵.Equals(p_鍵))
                {
                    l_枠.A_回数 += p_回数;
                    return;
                }

                l_場所 = (l_場所 + 1) & l_マスク;
            }

            if (++this._件数 * 8L > l_枠群.Length * (long)C_広げる割合)
            {
                this.V_広げる();
            }
        }

        /// <summary>
        /// 鍵をまとめて数える (初めに見る枠を先に読み、待ちを重ねてから数える。結果は 1 つずつ数えたときと同じ)
        /// </summary>
        /// <param name="p_鍵群"></param>
        /// <param name="p_ハッシュ群">鍵ごとのハッシュ</param>
        /// <param name="p_回数群">鍵ごとの足す回数 (1 以上)、空なら 1 ずつ</param>
        public void V_数える(ReadOnlySpan<T> p_鍵群, ReadOnlySpan<ulong> p_ハッシュ群, ReadOnlySpan<uint> p_回数群)
        {
            var l_枠群 = this._枠群;
            var l_マスク = l_枠群.Length - 1;
            var l_読んだ値 = 0U;
            foreach (var l_ハッシュ in p_ハッシュ群)
            {
                l_読んだ値 |= l_枠群[(int)l_ハッシュ & l_マスク].A_回数;
            }

            // 読んだ値を使い、先に読む所が最適化で消えないようにする
            GC.KeepAlive(l_読んだ値 == 0U ? this : l_枠群);
            for (var l_番号 = 0; l_番号 < p_鍵群.Length; l_番号++)
            {
                this.V_数える(p_鍵群[l_番号], p_ハッシュ群[l_番号], p_回数群.IsEmpty ? 1U : p_回数群[l_番号]);
            }
        }

        /// <summary>
        /// 場所の鍵と出現回数
        /// </summary>
        /// <param name="p_場所"></param>
        /// <returns>空きなら出現回数は 0</returns>
        public (T A_鍵, uint A_回数) Get_項目(int p_場所)
        {
            return (this._枠群[p_場所].A_鍵, this._枠群[p_場所].A_回数);
        }

        /// <summary>
        /// 空にする
        /// </summary>
        public void V_空にする()
        {
            Array.Clear(this._枠群);
            this._件数 = 0;
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 表を 2 倍に広げる
        /// </summary>
        private void V_広げる()
        {
            var l_元の枠群 = this._枠群;
            var l_枠群 = new 束の表の枠<T>[checked(l_元の枠群.Length * 2)];
            foreach (ref readonly var l_元の枠 in l_元の枠群.AsSpan())
            {
                if (l_元の枠.A_回数 == 0U)
                {
                    continue;
                }

                var l_場所 = (int)p_ハッシュを求める(l_元の枠.A_鍵) & (l_枠群.Length - 1);
                while (l_枠群[l_場所].A_回数 != 0U)
                {
                    l_場所 = (l_場所 + 1) & (l_枠群.Length - 1);
                }

                l_枠群[l_場所] = l_元の枠;
            }

            this._枠群 = l_枠群;
        }

        #endregion
    }
}
