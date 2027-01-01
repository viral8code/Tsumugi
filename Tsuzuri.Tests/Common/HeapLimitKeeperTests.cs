using Tsuzuri.Commons;

namespace Tsuzuri.Tests.Common
{
    /// <summary>
    /// GC のヒープの上限を自動で決める計算の検証
    /// </summary>
    public class HeapLimitKeeperTests
    {
        #region 定数

        /// <summary>
        /// 1 GiB のバイト数
        /// </summary>
        private const long C_1G = 1_024L * 1_024L * 1_024L;

        /// <summary>
        /// 上限を掛けないときに GC が使えるメモリとして渡す値
        /// </summary>
        private const long C_既定 = 28L * C_1G;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 10 億塩基は 1 GiB + 34 億バイトが 5 GiB に届かないので 5 GiB、50 億塩基は 1 GiB + 170 億バイト
        /// </summary>
        /// <param name="p_総塩基数">使うリードの総塩基数</param>
        /// <param name="p_上限">始めの上限 (バイト)</param>
        [Theory]
        [InlineData(1L, 5L * C_1G)]
        [InlineData(1_000_000_000L, 5L * C_1G)]
        [InlineData(5_000_000_000L, C_1G + 17_000_000_000L)]
        public void V_始めの上限をリードの量から決める(long p_総塩基数, long p_上限)
        {
            Assert.Equal(p_上限, HeapLimitKeeper.Get_始めの上限(p_総塩基数, C_既定));
        }

        /// <summary>
        /// 総塩基数が分からないとき、0 のとき、既定で使えるメモリ以上になるときは掛けない
        /// </summary>
        /// <param name="p_総塩基数">使うリードの総塩基数</param>
        /// <param name="p_既定GiB">既定で使えるメモリ (GiB)</param>
        [Theory]
        [InlineData(null, 28L)]
        [InlineData(0L, 28L)]
        [InlineData(1_000_000_000L, 5L)]
        [InlineData(10_000_000_000L, 28L)]
        public void V_掛けられないときは上限なし(long? p_総塩基数, long p_既定GiB)
        {
            Assert.Null(HeapLimitKeeper.Get_始めの上限(p_総塩基数, p_既定GiB * C_1G));
        }

        /// <summary>
        /// 上限 8 GiB なら、生きている量が 6 GiB (75%) までは変えない
        /// </summary>
        /// <param name="p_生きている量">生きている量 (バイト)</param>
        [Theory]
        [InlineData(0L)]
        [InlineData(6L * C_1G)]
        public void V_余裕があれば変えない(long p_生きている量)
        {
            Assert.Equal(8L * C_1G, HeapLimitKeeper.Get_次の上限(p_生きている量, 8L * C_1G, C_既定));
        }

        /// <summary>
        /// 生きている量 2 GiB は + 2 GiB の 4 GiB、10 GiB は 1.6 倍の 16 GiB、20 GiB は既定の 28 GiB で頭打ち
        /// </summary>
        /// <param name="p_生きている量GiB">生きている量 (GiB)</param>
        /// <param name="p_上限GiB">今の上限 (GiB)</param>
        /// <param name="p_次GiB">次の上限 (GiB)</param>
        [Theory]
        [InlineData(2L, 2L, 4L)]
        [InlineData(10L, 12L, 16L)]
        [InlineData(20L, 24L, 28L)]
        public void V_足りなくなる前に引き上げる(long p_生きている量GiB, long p_上限GiB, long p_次GiB)
        {
            Assert.Equal(p_次GiB * C_1G, HeapLimitKeeper.Get_次の上限(p_生きている量GiB * C_1G, p_上限GiB * C_1G, C_既定));
        }

        /// <summary>
        /// 今の上限が既定より大きくても、下げない
        /// </summary>
        [Fact]
        public void V_下げない()
        {
            Assert.Equal(30L * C_1G, HeapLimitKeeper.Get_次の上限(29L * C_1G, 30L * C_1G, C_既定));
        }

        #endregion
    }
}
