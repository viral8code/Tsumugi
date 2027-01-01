using Tsumugi.Models.Preprocessing;
using Tsumugi.Utilities;

namespace Tsumugi.Tests.Core
{
    /// <summary>
    /// 束の k-mer を数える表の検証
    /// </summary>
    public sealed class 束の表Tests
    {
        #region 公開メソッド

        /// <summary>
        /// まとめて数えても、1 つずつ数えても、辞書で数えたときと同じ (表が広がる件数で、同じ鍵の繰り返しと 0 の鍵を含む)
        /// </summary>
        /// <param name="p_Is重み付き">足す回数を鍵ごとに変えるか</param>
        [Theory]
        [InlineData(false)]
        [InlineData(true)]
        public void V_数える_まとめても結果は同じ(bool p_Is重み付き)
        {
            const int l_1度の数 = 64;
            var l_乱数 = new Random(57);
            var l_まとめた表 = new 束の表<UInt128>(ブルームフィルタ.Get_ハッシュ);
            var l_1つずつの表 = new 束の表<UInt128>(ブルームフィルタ.Get_ハッシュ);
            for (var l_束 = 0; l_束 < 2; l_束++)
            {
                var l_正解 = new Dictionary<UInt128, uint>();
                for (var l_回 = 0; l_回 < 1_000; l_回++)
                {
                    var l_鍵群 = Enumerable.Range(0, l_回 % 10 == 0 ? 7 : l_1度の数).Select(_ => (UInt128)l_乱数.Next(20_000) << 70).ToArray();
                    var l_ハッシュ群 = l_鍵群.Select(ブルームフィルタ.Get_ハッシュ).ToArray();
                    var l_回数群 = l_鍵群.Select(_ => p_Is重み付き ? (uint)l_乱数.Next(1, 9) : 1U).ToArray();
                    l_まとめた表.V_数える(l_鍵群, l_ハッシュ群, p_Is重み付き ? l_回数群 : []);
                    for (var l_番号 = 0; l_番号 < l_鍵群.Length; l_番号++)
                    {
                        l_1つずつの表.V_数える(l_鍵群[l_番号], l_ハッシュ群[l_番号], l_回数群[l_番号]);
                        l_正解[l_鍵群[l_番号]] = l_正解.GetValueOrDefault(l_鍵群[l_番号]) + l_回数群[l_番号];
                    }
                }

                Assert.Equal(l_正解.OrderBy(static x => x.Key), Get_中身(l_まとめた表));
                Assert.Equal(l_正解.OrderBy(static x => x.Key), Get_中身(l_1つずつの表));
                l_まとめた表.V_空にする();
                l_1つずつの表.V_空にする();
                Assert.Empty(Get_中身(l_まとめた表));
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 表の中身を鍵の順に返す
        /// </summary>
        /// <param name="p_表"></param>
        /// <returns>鍵と出現回数</returns>
        private static List<KeyValuePair<UInt128, uint>> Get_中身(束の表<UInt128> p_表)
        {
            return [.. Enumerable.Range(0, p_表.A_大きさ).Select(p_表.Get_項目).Where(static x => x.A_回数 > 0U).Select(static x => KeyValuePair.Create(x.A_鍵, x.A_回数)).OrderBy(static x => x.Key)];
        }

        #endregion
    }
}
