using System.Text;
using Tsuzuri.Commons;
using Tsuzuri.Cores.Scaffolding;
using Tsuzuri.Models.Scaffolding;

namespace Tsuzuri.Tests.Core
{
    /// <summary>
    /// 残った N の列を、同じ塩基の連なりを畳んだリードの道で埋める処理 (CompressedPathGapFiller・畳んだkmerグラフ) の検証
    /// </summary>
    public class CompressedPathGapFillerTests
    {
        #region 定数

        /// <summary>
        /// 項目 S
        /// </summary>
        private const string C_項目_S = "S";

        /// <summary>
        /// ゲノムの長さ
        /// </summary>
        private const int C_ゲノム長 = 2_000;

        /// <summary>
        /// ゲノムを作る乱数の種
        /// </summary>
        private const int C_ゲノムの種 = 11;

        /// <summary>
        /// 別の続きを作る乱数の種
        /// </summary>
        private const int C_別の続きの種 = 23;

        /// <summary>
        /// リードの長さ
        /// </summary>
        private const int C_リード長 = 150;

        /// <summary>
        /// リードを取る間隔
        /// </summary>
        private const int C_リードの間隔 = 3;

        /// <summary>
        /// 組の 2 本のリードの始まりの差
        /// </summary>
        private const int C_組の差 = 200;

        /// <summary>
        /// ゲノムに入れる A の連なりの始まり
        /// </summary>
        private const int C_連なりの始まり = 1_000;

        /// <summary>
        /// ゲノムに入れる A の連なりの長さ
        /// </summary>
        private const int C_連なりの長さ = 25;

        /// <summary>
        /// N の列に置き換える区間の始まり
        /// </summary>
        private const int C_隙間の始まり = 990;

        /// <summary>
        /// N の列に置き換える区間の終わり
        /// </summary>
        private const int C_隙間の終わり = 1_040;

        /// <summary>
        /// 長さ不明のギャップの N の数
        /// </summary>
        private const int C_Nの数 = 100;

        /// <summary>
        /// 対象にならない短い片の長さ
        /// </summary>
        private const int C_短い片の長さ = 40;

        /// <summary>
        /// 分かれを調べる k
        /// </summary>
        private const int C_分かれのk = 21;

        /// <summary>
        /// 2 つの続きが分かれる位置
        /// </summary>
        private const int C_分かれの位置 = 600;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 同じ塩基の連なりを 1 文字に畳み、長さを掛けると元に戻る
        /// </summary>
        [Fact]
        public void Get_畳んだ配列_展開すると元に戻る()
        {
            const string C_配列 = "AAACGGGGTACCNNT";
            var l_畳んだ = 畳んだkmerグラフ.Get_畳んだ配列(C_配列);
            Assert.Equal([3, 1, 4, 1, 1, 2, 2, 1], l_畳んだ.A_長さ);
            Assert.Equal(C_配列, 畳んだkmerグラフ.Get_展開した配列(l_畳んだ.A_塩基, l_畳んだ.A_長さ));
        }

        /// <summary>
        /// リードは A・C・G・T 以外で 2 つの区間に分かれる
        /// </summary>
        [Fact]
        public void V_追加_詰めたリード_Nで区間に分かれる()
        {
            List<byte[]> l_区間群 = [];
            畳んだkmerグラフ.V_追加_詰めたリード("AAACGNNTTG", l_区間群);
            Assert.Equal(2, l_区間群.Count);
            Assert.Equal(3, l_区間群[0].Length);
            Assert.Equal(2, l_区間群[1].Length);
        }

        /// <summary>
        /// A の連なりを含む隙間は、連なりを 1 塩基短く読んだリードが混じっていても、中央値の長さで元のゲノムに埋まる
        /// </summary>
        [Fact]
        public void Get_埋めた配列群_連なりを含む隙間_ゲノムに埋まる()
        {
            var l_ゲノム = Get_ゲノム();
            var l_結果 = CompressedPathGapFiller.Get_埋めた配列群([(C_項目_S, Get_隙間のある配列(l_ゲノム))], () => Get_組群(l_ゲノム, true), out var l_統計, out var l_埋めた番号);
            Assert.Equal(l_ゲノム, l_結果[0].A_配列);
            Assert.Equal(new 畳んだ道で埋めた統計(1, 1, 0, 0), l_統計);
            Assert.Equal([0], l_埋めた番号[C_項目_S]);
        }

        /// <summary>
        /// 当たるリードが無ければ、配列は変えず、道が無いと数える
        /// </summary>
        [Fact]
        public void Get_埋めた配列群_リードが無い_変えない()
        {
            var l_配列 = Get_隙間のある配列(Get_ゲノム());
            var l_結果 = CompressedPathGapFiller.Get_埋めた配列群([(C_項目_S, l_配列)], static () => [], out var l_統計, out var l_埋めた番号);
            Assert.Equal(l_配列, l_結果[0].A_配列);
            Assert.Equal(new 畳んだ道で埋めた統計(1, 0, 1, 0), l_統計);
            Assert.Empty(l_埋めた番号);
        }

        /// <summary>
        /// 片側の片が短い N の列は対象にせず、リードを読まない
        /// </summary>
        [Fact]
        public void Get_埋めた配列群_片が短い_対象にしない()
        {
            var l_ゲノム = Get_ゲノム();
            var l_配列 = string.Concat(l_ゲノム.AsSpan(0, C_短い片の長さ), new string(Consts.塩基コード.N, C_Nの数), l_ゲノム.AsSpan(C_隙間の終わり));
            var l_Is読んだ = false;
            var l_結果 = CompressedPathGapFiller.Get_埋めた配列群([(C_項目_S, l_配列)], () =>
            {
                l_Is読んだ = true;
                return [];
            }, out var l_統計, out _);
            Assert.False(l_Is読んだ);
            Assert.Equal(0, l_統計.A_対象数);
            Assert.Equal(l_配列, l_結果[0].A_配列);
        }

        /// <summary>
        /// 道から分かれて戻らない枝のリードが道より多ければ、分かれの比は 1 以上。枝が無ければ 0
        /// </summary>
        [Fact]
        public void Get_分かれの比_多い方の続きがある_1以上()
        {
            var l_ゲノム = Get_ゲノム();
            var l_別 = string.Concat(l_ゲノム.AsSpan(0, C_分かれの位置), Get_乱数の配列(C_ゲノム長 - C_分かれの位置, C_別の続きの種));
            var l_道 = 畳んだkmerグラフ.Get_畳んだ配列(l_ゲノム[..C_隙間の始まり]).A_塩基;
            List<byte[]> l_道だけ = [];
            foreach (var (l_順, _) in Get_組群(l_ゲノム, false))
            {
                畳んだkmerグラフ.V_追加_詰めたリード(l_順, l_道だけ);
            }

            List<byte[]> l_両方 = [.. l_道だけ];
            foreach (var (l_順, _) in Get_組群(l_別, false).Concat(Get_組群(l_別, false)))
            {
                畳んだkmerグラフ.V_追加_詰めたリード(l_順, l_両方);
            }

            Assert.Equal(0D, new 畳んだkmerグラフ(l_道だけ, C_分かれのk, []).Get_分かれの比(l_道));
            Assert.True(new 畳んだkmerグラフ(l_両方, C_分かれのk, []).Get_分かれの比(l_道) >= 1D);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 乱数の配列を作る
        /// </summary>
        /// <param name="p_長さ">長さ</param>
        /// <param name="p_種">乱数の種</param>
        /// <returns>配列</returns>
        private static string Get_乱数の配列(int p_長さ, int p_種)
        {
            var l_乱数 = new Random(p_種);
            var l_出力 = new StringBuilder(p_長さ);
            for (var l_位置 = 0; l_位置 < p_長さ; l_位置++)
            {
                _ = l_出力.Append(Consts.塩基文字[l_乱数.Next(Consts.塩基文字.Length)]);
            }

            return l_出力.ToString();
        }

        /// <summary>
        /// A の連なりを 1 つ入れた乱数のゲノムを作る
        /// </summary>
        /// <returns>ゲノム</returns>
        private static string Get_ゲノム()
        {
            var l_元 = Get_乱数の配列(C_ゲノム長, C_ゲノムの種);
            return string.Concat(l_元[..(C_連なりの始まり - 1)], "C", new string('A', C_連なりの長さ), "G", l_元[(C_連なりの始まり + C_連なりの長さ + 1)..]);
        }

        /// <summary>
        /// ゲノムの一部を N の列に置き換える
        /// </summary>
        /// <param name="p_ゲノム">ゲノム</param>
        /// <returns>隙間のある配列</returns>
        private static string Get_隙間のある配列(string p_ゲノム)
        {
            return string.Concat(p_ゲノム.AsSpan(0, C_隙間の始まり), new string(Consts.塩基コード.N, C_Nの数), p_ゲノム.AsSpan(C_隙間の終わり));
        }

        /// <summary>
        /// ゲノムから一定の間隔で組のリードを取る
        /// </summary>
        /// <param name="p_ゲノム">ゲノム</param>
        /// <param name="p_Is連なりを縮める">1 本おきに A の連なりを 1 塩基短くするか</param>
        /// <returns>組の一覧</returns>
        private static List<(string A_順リード, string A_逆リード)> Get_組群(string p_ゲノム, bool p_Is連なりを縮める)
        {
            var l_連なり = new string('A', C_連なりの長さ);
            List<(string A_順リード, string A_逆リード)> l_結果 = [];
            for (var l_始め = 0; l_始め + C_リード長 <= p_ゲノム.Length; l_始め += C_リードの間隔)
            {
                var l_順 = p_ゲノム.Substring(l_始め, C_リード長);
                if (p_Is連なりを縮める && l_結果.Count % 3 == 0)
                {
                    l_順 = l_順.Replace(l_連なり, l_連なり[1..], StringComparison.Ordinal);
                }

                var l_逆 = Util.V_逆相補_曖昧塩基あり(p_ゲノム.Substring(Math.Min(l_始め + C_組の差, p_ゲノム.Length - C_リード長), C_リード長));
                l_結果.Add((l_順, l_逆));
            }

            return l_結果;
        }

        #endregion
    }
}
