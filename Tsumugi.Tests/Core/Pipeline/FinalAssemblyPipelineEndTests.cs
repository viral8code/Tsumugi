using Tsumugi.Commons;
using Tsumugi.Cores.Pipeline;
using Tsumugi.Cores.Scaffolding;
using Tsumugi.Utilities;

namespace Tsumugi.Tests.Core
{
    /// <summary>
    /// 間引いて余ったリードで端に触れるものを選ぶ処理 (FinalAssemblyPipeline) の検証
    /// </summary>
    public class FinalAssemblyPipelineEndTests
    {
        #region 定数

        /// <summary>
        /// 配列の長さ
        /// </summary>
        private const int C_配列長 = 1000;

        /// <summary>
        /// 切り出すリードの長さ
        /// </summary>
        private const int C_リードの長さ = 40;

        /// <summary>
        /// 塩基
        /// </summary>
        private const string C_塩基 = Consts.塩基文字;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 先頭 300 bp と末尾 300 bp に触れるリードだけが残り、中央だけのリードは残らない
        /// </summary>
        [Fact]
        public void Get_端に触れるリード_先頭と末尾に触れるものだけ残る()
        {
            var l_配列 = Get_ランダムな塩基(new Random(7), C_配列長);
            var l_先頭リード = l_配列.Substring(100, C_リードの長さ);
            var l_末尾リード = Util.V_逆相補_曖昧塩基あり(l_配列.Substring(900, C_リードの長さ));
            var l_中央リード = l_配列.Substring(450, C_リードの長さ);

            var l_種集合 = FinalAssemblyPipeline.Get_端の種集合(new[] { l_配列 });
            var l_リード群 = new List<string> { l_先頭リード, l_中央リード, l_末尾リード };
            var l_結果 = FinalAssemblyPipeline.Get_端に触れるリード(l_種集合, [l_リード群], 1);

            var l_期待 = new List<string> { l_先頭リード, l_末尾リード };
            Assert.Equal(l_期待, l_結果);
        }

        /// <summary>
        /// 並列に選んでも、残るリードと順は、1 本ずつ調べたときと同じ
        /// </summary>
        /// <param name="p_スレッド数">スレッド数</param>
        [Theory]
        [InlineData(1)]
        [InlineData(3)]
        [InlineData(8)]
        public void Get_端に触れるリード_並列でも読み順のまま(int p_スレッド数)
        {
            var l_乱数 = new Random(11);
            var l_配列 = Get_ランダムな塩基(l_乱数, C_配列長);
            var l_種集合 = FinalAssemblyPipeline.Get_端の種集合(new[] { l_配列 });
            var l_リード群の列 = Enumerable.Range(0, 3).Select(x => Enumerable.Range(0, 2000 + x).Select(_ => l_配列.Substring(l_乱数.Next(C_配列長 - C_リードの長さ), C_リードの長さ)).ToList()).ToList();
            var l_期待 = l_リード群の列.SelectMany(static x => x).Where(x => LocalAssembler.Has種一致(x, l_種集合, 25)).ToList();

            var l_結果 = FinalAssemblyPipeline.Get_端に触れるリード(l_種集合, l_リード群の列, p_スレッド数);

            Assert.InRange(l_期待.Count, 1, l_リード群の列.Sum(static x => x.Count) - 1);
            Assert.Equal(l_期待, l_結果);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 指定した乱数で、A/C/G/T からなる塩基列を作る
        /// </summary>
        /// <param name="p_乱数">乱数</param>
        /// <param name="p_長さ">長さ</param>
        /// <returns>塩基列</returns>
        private static string Get_ランダムな塩基(Random p_乱数, int p_長さ)
        {
            var l_配列 = new char[p_長さ];
            for (var l_位置 = 0; l_位置 < p_長さ; l_位置++)
            {
                l_配列[l_位置] = C_塩基[p_乱数.Next(4)];
            }

            return new string(l_配列);
        }

        #endregion
    }
}
