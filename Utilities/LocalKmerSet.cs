using Tsuzuri.Models.Foundation;

namespace Tsuzuri.Utilities
{
    /// <summary>
    /// 局所アセンブリ用の、ディスクを使わないインメモリの k-mer 集合
    /// </summary>
    internal sealed class LocalKmerSet : IKmerLookup, IDisposable
    {
        #region 内部変数

        /// <summary>
        /// k 長
        /// </summary>
        private readonly int _k長;

        /// <summary>
        /// 信頼できる k-mer 集合 (k &lt;= 32)
        /// </summary>
        private readonly 詰めたkmerの集合<ulong>? _小;

        /// <summary>
        /// 信頼できる k-mer 集合 (33 &lt;= k &lt;= 64)
        /// </summary>
        private readonly 詰めたkmerの集合<UInt128>? _中;

        /// <summary>
        /// 信頼できる k-mer 集合 (65 &lt;= k &lt;= 128)
        /// </summary>
        private readonly HashSet<(UInt128 A_上位, UInt128 A_下位)>? _長;

        /// <summary>
        /// 信頼できる k-mer 集合 (k &gt; 128)
        /// </summary>
        private readonly HashSet<KmerKey>? _大;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// k 長に応じた表現で空の集合を用意する
        /// </summary>
        /// <param name="p_k長"></param>
        public LocalKmerSet(int p_k長)
        {
            this._k長 = p_k長;
            if (p_k長 <= 32)
            {
                this._小 = new 詰めたkmerの集合<ulong>();
            }
            else if (p_k長 <= 64)
            {
                this._中 = new 詰めたkmerの集合<UInt128>();
            }
            else if (p_k長 <= TrustedKmerIndex.C_パック値のk上限)
            {
                this._長 = [];
            }
            else
            {
                this._大 = [];
            }
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// k-mer を 1 件登録する
        /// </summary>
        /// <param name="p_kmer"></param>
        public void V_登録(ReadOnlySpan<byte> p_kmer)
        {
            if (this._小 is { } l_小)
            {
                l_小.V_追加(TrustedKmerIndex.Get_正規形_小(p_kmer));
            }
            else if (this._中 is { } l_中)
            {
                l_中.V_追加(TrustedKmerIndex.Get_正規形_中(p_kmer));
            }
            else
            {
                _ = this._長 is { } l_長 ? l_長.Add(TrustedKmerIndex.Get_正規形_長(p_kmer)) : this._大!.Add(KmerKey.Get_正規形(p_kmer));
            }
        }

        /// <summary>
        /// 配列の、曖昧塩基を含まない k-mer をすべて覚える
        /// </summary>
        /// <param name="p_配列">元の配列</param>
        public void V_登録_配列(string p_配列)
        {
            if (p_配列.Length < this._k長)
            {
                return;
            }

            if (this._小 is { } l_小)
            {
                var l_小さい窓 = new SmallRollingKmer(this._k長);
                foreach (var l_塩基 in p_配列)
                {
                    if (l_小さい窓.Is成功_追加(l_塩基, out var l_鍵))
                    {
                        l_小.V_追加(l_鍵);
                    }
                }

                return;
            }

            if (this._大 is { } l_大)
            {
                var l_大きい窓 = new WideRollingKmer(this._k長);
                foreach (var l_塩基 in p_配列)
                {
                    if (l_大きい窓.Is成功_追加(l_塩基, out var l_鍵) && !l_大.Contains(l_鍵))
                    {
                        _ = l_大.Add(l_鍵.Get_複製());
                    }
                }

                return;
            }

            var l_窓 = new RollingKmer(this._k長);
            foreach (var l_塩基 in p_配列)
            {
                if (!l_窓.Is成功_追加(l_塩基, out var l_鍵))
                {
                    continue;
                }

                if (this._中 is { } l_中)
                {
                    l_中.V_追加(l_鍵.A_下位);
                }
                else
                {
                    _ = this._長!.Add(l_鍵);
                }
            }
        }

        /// <summary>
        /// kmer (順鎖・逆鎖いずれの向きでもよい) が集合に含まれるかどうかを判定する
        /// </summary>
        /// <param name="p_kmer"></param>
        /// <returns></returns>
        public bool Haskmer(Span<byte> p_kmer)
        {
            return this._小 is { } l_小 ? l_小.Has鍵(TrustedKmerIndex.Get_正規形_小(p_kmer)) : this._中 is { } l_中 ? l_中.Has鍵(TrustedKmerIndex.Get_正規形_中(p_kmer)) : this._長 is { } l_長 ? l_長.Contains(TrustedKmerIndex.Get_正規形_長(p_kmer)) : this._大!.Contains(KmerKey.Get_正規形(p_kmer));
        }

        /// <summary>
        /// 正規形の右詰めパック値 (k &lt;= 128) が集合に含まれるかどうかを判定する
        /// </summary>
        /// <param name="p_上位">128 bit を超える側、k &lt;= 64 なら 0</param>
        /// <param name="p_下位"></param>
        /// <returns></returns>
        public bool Haskmer_正規形(UInt128 p_上位, UInt128 p_下位)
        {
            return this._小 is { } l_小 ? l_小.Has鍵((ulong)p_下位) : this._中 is { } l_中 ? l_中.Has鍵(p_下位) : this._長!.Contains((p_上位, p_下位));
        }

        /// <summary>
        /// 使い回す枠を返す (このあとは使えない)
        /// </summary>
        public void Dispose()
        {
            this._小?.Dispose();
            this._中?.Dispose();
        }

        #endregion
    }
}
