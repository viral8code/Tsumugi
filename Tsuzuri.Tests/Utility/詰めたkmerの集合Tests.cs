using Tsumugi.Commons;
using Tsumugi.Utilities;

namespace Tsumugi.Tests.Utility
{
    /// <summary>
    /// 詰めた k-mer の集合の検証
    /// </summary>
    public class 詰めたkmerの集合Tests
    {
        #region 公開メソッド

        /// <summary>
        /// 0 の鍵、広げる量、使い回した枠でも、HashSet と同じ答えになる
        /// </summary>
        [Fact]
        public void V_HashSetと同じ答えになる()
        {
            var l_乱数 = new Random(11);
            for (var l_回 = 0; l_回 < 4; l_回++)
            {
                HashSet<ulong> l_期待 = [];
                using var l_短い集合 = new 詰めたkmerの集合<ulong>();
                using var l_長い集合 = new 詰めたkmerの集合<UInt128>();
                Assert.False(l_短い集合.Has鍵(0UL));
                for (var l_番号 = 0; l_番号 < 30_000; l_番号++)
                {
                    var l_鍵 = (ulong)l_乱数.NextInt64(20_000);
                    _ = l_期待.Add(l_鍵);
                    l_短い集合.V_追加(l_鍵);
                    l_長い集合.V_追加((UInt128)l_鍵 << 40);
                }

                for (var l_鍵 = 0UL; l_鍵 < 25_000UL; l_鍵++)
                {
                    Assert.Equal(l_期待.Contains(l_鍵), l_短い集合.Has鍵(l_鍵));
                    Assert.Equal(l_期待.Contains(l_鍵), l_長い集合.Has鍵((UInt128)l_鍵 << 40));
                }
            }
        }

        /// <summary>
        /// 配列からの登録は、k-mer を 1 つずつ登録したときと同じ集合になる (N と短い配列を含む)
        /// </summary>
        /// <param name="p_k長">k 長</param>
        [Theory]
        [InlineData(21)]
        [InlineData(32)]
        [InlineData(33)]
        [InlineData(64)]
        [InlineData(65)]
        public void V_配列からの登録は1つずつの登録と同じになる(int p_k長)
        {
            var l_乱数 = new Random(p_k長);
            var l_文字 = string.Concat(Enumerable.Range(0, 400).Select(x => x is 150 or 151 ? 'N' : Consts.塩基文字[l_乱数.Next(4)])) + new string('A', 80);
            using var l_配列から = new LocalKmerSet(p_k長);
            using var l_1つずつ = new LocalKmerSet(p_k長);
            l_配列から.V_登録_配列(l_文字);
            l_配列から.V_登録_配列(l_文字[..(p_k長 - 1)]);
            for (var l_位置 = 0; l_位置 + p_k長 <= l_文字.Length; l_位置++)
            {
                var l_窓 = l_文字.Substring(l_位置, p_k長);
                if (!l_窓.Contains('N'))
                {
                    l_1つずつ.V_登録(Util.V_変換_塩基列(l_窓));
                }
            }

            for (var l_位置 = 0; l_位置 + p_k長 <= l_文字.Length; l_位置++)
            {
                var l_窓 = l_文字.Substring(l_位置, p_k長);
                if (l_窓.Contains('N'))
                {
                    continue;
                }

                Assert.True(l_配列から.Haskmer(Util.V_変換_塩基列(l_窓)));
                Assert.True(l_1つずつ.Haskmer(Util.V_変換_塩基列(Util.V_逆相補(l_窓))));
                var l_変えた窓 = (l_窓[0] == 'C' ? 'G' : 'C') + l_窓[1..];
                Assert.Equal(l_1つずつ.Haskmer(Util.V_変換_塩基列(l_変えた窓)), l_配列から.Haskmer(Util.V_変換_塩基列(l_変えた窓)));
            }
        }

        #endregion
    }
}
