using Tsuzuri.Commons;
using Tsuzuri.Cores.Scaffolding;
using Tsuzuri.Models.Scaffolding;

namespace Tsuzuri.Tests.Core
{
    /// <summary>
    /// 途中から別の配列が分かれる所で配列を切る処理 (ForkPairCutter) の検証
    /// </summary>
    public class ForkPairCutterTests : IDisposable
    {
        #region 定数

        /// <summary>
        /// 作業ディレクトリ名の接頭辞
        /// </summary>
        private const string C_接頭辞 = "tsuzuri_forkpaircutter_tests_";

        /// <summary>
        /// GUID 書式
        /// </summary>
        private const string C_GUID書式 = "N";

        /// <summary>
        /// リードの長さ
        /// </summary>
        private const int C_リード長 = 100;

        /// <summary>
        /// 断片の長さ
        /// </summary>
        private const int C_断片長 = 500;

        /// <summary>
        /// 手前の配列の長さ
        /// </summary>
        private const int C_手前の長さ = 1500;

        /// <summary>
        /// 共有の反復の長さ
        /// </summary>
        private const int C_反復長 = 200;

        #endregion

        #region 内部変数

        /// <summary>
        /// 作業ディレクトリ
        /// </summary>
        private readonly string _作業ディレクトリ = Path.Combine(Path.GetTempPath(), C_接頭辞 + Guid.NewGuid().ToString(C_GUID書式));

        #endregion

        #region コンストラクタ

        public ForkPairCutterTests()
        {
            _ = Directory.CreateDirectory(this._作業ディレクトリ);
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 後片付け
        /// </summary>
        public void Dispose()
        {
            Directory.Delete(this._作業ディレクトリ, recursive: true);
            GC.SuppressFinalize(this);
        }

        #endregion

        #region テストメソッド

        /// <summary>
        /// 本当は 手前 + 反復 + 続き と並ぶのに、手前 + 反復 + 別の所 の 1 本と、反復 + 続き の枝があるとき、手前のリードの相手が枝へ行くので、分かれ目で切る<br/>
        /// リードの並びが 手前 + 反復 + 別の所 のほうなら、相手はそのまま先へ行くので切らない
        /// </summary>
        /// <param name="p_Is誤結合">長いほうの配列が誤った並びか</param>
        [Theory]
        [InlineData(true)]
        [InlineData(false)]
        public void 枝へペアが行くときだけ分かれ目で切る(bool p_Is誤結合)
        {
            var l_手前 = V_生成(C_手前の長さ, 101);
            var l_反復 = V_生成(C_反復長, 102);
            var l_続き = V_生成(1500, 103);
            var l_別の所 = V_生成(1500, 104);
            var l_長い = l_手前 + l_反復 + l_別の所;
            var l_枝 = l_反復[50..] + l_続き;
            var l_実際 = l_手前 + l_反復 + (p_Is誤結合 ? l_続き : l_別の所);
            var l_ライブラリ = this.V_書き出し(l_実際);

            var l_結果 = ForkPairCutter.Get_切った配列群([("a", l_長い), ("b", l_枝)], [l_ライブラリ], [], out var l_切り所);

            Assert.Equal(p_Is誤結合 ? 1 : 0, l_切り所.Count);
            Assert.Equal(p_Is誤結合 ? [l_長い[..(C_手前の長さ + C_反復長)], l_長い[(C_手前の長さ + C_反復長)..], l_枝] : [l_長い, l_枝], l_結果.Select(x => x.A_配列));
        }

        /// <summary>
        /// 枝の先頭が別の配列の途中と一致してから分かれる所を、向きつきで返す
        /// </summary>
        [Fact]
        public void Get_枝分かれ群_共有の始めと長さを返す()
        {
            var l_長い = V_生成(800, 201) + V_生成(700, 202);
            var l_枝 = l_長い[700..800] + V_生成(400, 203);

            var l_結果 = ForkPairCutter.Get_枝分かれ群([l_長い, Util.V_逆相補(l_長い), l_枝, Util.V_逆相補(l_枝)]);

            var l_枝分かれ = Assert.Single(l_結果);
            Assert.Equal(new 配列の枝分かれ(0, 700, l_枝分かれ.A_共有長, 2), l_枝分かれ);
            Assert.InRange(l_枝分かれ.A_共有長, 100, 103);
        }

        /// <summary>
        /// 枝へ行くペアが 10 組以上で、そのまま先へ行くペアの 10 倍以上のときだけ切る
        /// </summary>
        /// <param name="p_進む">そのまま先へ行くペアの数</param>
        /// <param name="p_枝へ">枝へ行くペアの数</param>
        /// <param name="p_期待">切るか</param>
        [Theory]
        [InlineData(0, 10, true)]
        [InlineData(0, 9, false)]
        [InlineData(1, 10, true)]
        [InlineData(2, 19, false)]
        [InlineData(4, 13, false)]
        public void Is切る_枝へ行くペアが多いときだけ(int p_進む, int p_枝へ, bool p_期待)
        {
            Assert.Equal(p_期待, ForkPairCutter.Is切る(p_進む, p_枝へ));
        }

        /// <summary>
        /// 切った片ごとに、長さ不明のギャップの番号を 0 から振り直す
        /// </summary>
        [Fact]
        public void Get_分けた配列群_長さ不明の番号を片へ写し替える()
        {
            var l_配列 = "AAANNAAAAANNAAAAANAAA";
            var l_番号 = new Dictionary<string, HashSet<int>> { ["s"] = [0, 2] };

            var l_結果 = ForkPairCutter.Get_分けた配列群("s", l_配列, [8], l_番号);

            Assert.Equal([("s_1", l_配列[..8]), ("s_2", l_配列[8..])], l_結果);
            Assert.Equal([0], l_番号["s_1"]);
            Assert.Equal([1], l_番号["s_2"]);
            Assert.False(l_番号.ContainsKey("s"));
        }

        /// <summary>
        /// 近い切り所は 1 つにまとめる
        /// </summary>
        [Fact]
        public void Get_まとめた切り所_近いものを省く()
        {
            Assert.Equal([100, 1100, 3000], ForkPairCutter.Get_まとめた切り所([100, 500, 1099, 1100, 3000]));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 乱数の配列を作る
        /// </summary>
        /// <param name="p_長さ"></param>
        /// <param name="p_種"></param>
        /// <returns></returns>
        private static string V_生成(int p_長さ, int p_種)
        {
            var l_乱数 = new Random(p_種);
            return string.Create(p_長さ, l_乱数, static (l_領域, l_状態) =>
            {
                for (var l_位置 = 0; l_位置 < l_領域.Length; l_位置++)
                {
                    l_領域[l_位置] = "ACGT"[l_状態.Next(4)];
                }
            });
        }

        /// <summary>
        /// 配列全体から 7 塩基ごとに断片を取り、ペアの FASTQ に書き出す
        /// </summary>
        /// <param name="p_配列"></param>
        /// <returns></returns>
        private (string A_順リード, string A_逆リード) V_書き出し(string p_配列)
        {
            var l_順 = Path.Combine(this._作業ディレクトリ, "r1.fq");
            var l_逆 = Path.Combine(this._作業ディレクトリ, "r2.fq");
            using var l_書き込み順 = new StreamWriter(l_順);
            using var l_書き込み逆 = new StreamWriter(l_逆);
            var l_品質 = new string('I', C_リード長);
            for (var l_開始 = 0; l_開始 + C_断片長 <= p_配列.Length; l_開始 += 7)
            {
                l_書き込み順.Write($"@r{l_開始}\n{p_配列.Substring(l_開始, C_リード長)}\n+\n{l_品質}\n");
                l_書き込み逆.Write($"@r{l_開始}\n{Util.V_逆相補(p_配列.Substring(l_開始 + C_断片長 - C_リード長, C_リード長))}\n+\n{l_品質}\n");
            }

            return (l_順, l_逆);
        }

        #endregion
    }
}
