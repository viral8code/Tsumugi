using Tsuzuri.Utilities;

namespace Tsuzuri.Tests.Utility
{
    /// <summary>
    /// 信頼できる k-mer の鍵だけの表が、集合と同じ答えを返すことの検証
    /// </summary>
    public class 信頼kmer表Tests
    {
        #region 公開メソッド

        /// <summary>
        /// 1 つずつ引いても、まとめて引いても、入れた鍵だけが見つかる
        /// </summary>
        /// <param name="p_件数">入れる鍵の数</param>
        /// <param name="p_Hasゼロ">0 (A だけの並び) も入れるか</param>
        [Theory]
        [InlineData(0, false)]
        [InlineData(1, true)]
        [InlineData(64, false)]
        [InlineData(100_000, false)]
        [InlineData(100_000, true)]
        public void V_集合と同じ答えを返す(int p_件数, bool p_Hasゼロ)
        {
            var l_乱数 = new Random(p_件数 + (p_Hasゼロ ? 1 : 0));
            HashSet<UInt128> l_集合 = p_Hasゼロ ? [UInt128.Zero] : [];
            while (l_集合.Count < p_件数)
            {
                _ = l_集合.Add(new UInt128((ulong)l_乱数.NextInt64(), (ulong)l_乱数.NextInt64()));
            }

            var l_表 = new 信頼kmer表(l_集合, l_集合.Count);
            UInt128[] l_引く鍵 = [UInt128.Zero, .. l_集合, .. l_集合.Select(static x => x ^ UInt128.One), .. l_集合.Select(static x => x << 1)];
            l_乱数.Shuffle(l_引く鍵);
            var l_答え = new bool[l_引く鍵.Length];
            l_表.V_引く(l_引く鍵, l_答え);
            var l_正解 = l_引く鍵.Select(l_集合.Contains).ToArray();
            Assert.Equal(l_正解, l_答え);
            Assert.Equal(l_正解, l_引く鍵.Select(l_表.Haskmer));
        }

        #endregion
    }
}
