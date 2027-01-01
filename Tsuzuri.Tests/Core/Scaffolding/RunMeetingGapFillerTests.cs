using System.Text;
using Tsuzuri.Commons;
using Tsuzuri.Cores.Scaffolding;

namespace Tsuzuri.Tests.Core
{
    /// <summary>
    /// 残った N の列を、両側から伸ばして同じ塩基の連なりで合わせて閉じる処理 (RunMeetingGapFiller) の検証
    /// </summary>
    public class RunMeetingGapFillerTests
    {
        #region 定数

        /// <summary>
        /// 項目 S
        /// </summary>
        private const string C_項目_S = "S";

        /// <summary>
        /// 連なりの片側の配列の長さ
        /// </summary>
        private const int C_脇の長さ = 600;

        /// <summary>
        /// 左の配列を作る乱数の種
        /// </summary>
        private const int C_左の種 = 31;

        /// <summary>
        /// 右の配列を作る乱数の種
        /// </summary>
        private const int C_右の種 = 37;

        /// <summary>
        /// 崩れた続きを作る乱数の種
        /// </summary>
        private const int C_崩れの種 = 41;

        /// <summary>
        /// 連なりの長さ
        /// </summary>
        private const int C_連なりの長さ = 25;

        /// <summary>
        /// 片の末尾と連なりの間の長さ
        /// </summary>
        private const int C_片と連なりの間 = 40;

        /// <summary>
        /// リードの長さ
        /// </summary>
        private const int C_リード長 = 150;

        /// <summary>
        /// リードを取る間隔
        /// </summary>
        private const int C_リードの間隔 = 3;

        /// <summary>
        /// 長さ不明のギャップの N の数
        /// </summary>
        private const int C_Nの数 = 100;

        /// <summary>
        /// 対象にならない短い片の長さ
        /// </summary>
        private const int C_短い片の長さ = 40;

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 中央値の ±2 に入るリードが 3 本以上あり、全体の 6 割以上のときだけ、中央値を返す
        /// </summary>
        /// <param name="p_長さ群">リードごとの長さ</param>
        /// <param name="p_期待">期待する長さ</param>
        [Theory]
        [InlineData(new[] { 26, 24, 25, 25 }, 25)]
        [InlineData(new[] { 25, 25 }, null)]
        [InlineData(new[] { 20, 30, 20, 30 }, null)]
        [InlineData(new[] { 20, 24, 25, 25, 31 }, 25)]
        [InlineData(new[] { 25, 38, 38 }, null)]
        [InlineData(new int[0], null)]
        public void Get_連なりの長さ_手計算と一致(int[] p_長さ群, int? p_期待)
        {
            Assert.Equal(p_期待, RunMeetingGapFiller.Get_連なりの長さ(p_長さ群));
        }

        /// <summary>
        /// 連なりの後が崩れるリードが多くても、読み通すリードが 3 本あれば元のゲノムに戻る。逆向きのリードだけでも同じ
        /// </summary>
        /// <param name="p_Is逆向き">リードを全部逆向きにするか</param>
        [Theory]
        [InlineData(false)]
        [InlineData(true)]
        public void Get_閉じた配列群_連なりの後が崩れる_ゲノムに戻る(bool p_Is逆向き)
        {
            var l_連なり = new string('T', C_連なりの長さ);
            var l_ゲノム = Get_左() + l_連なり + Get_右();
            var l_結果 = RunMeetingGapFiller.Get_閉じた配列群([(C_項目_S, Get_隙間のある配列())], () => Get_組群(l_連なり, 3, p_Is逆向き), out var l_対象数, out var l_閉じた番号);
            Assert.Equal(1, l_対象数);
            Assert.Equal([0], l_閉じた番号[C_項目_S]);
            Assert.Equal(l_ゲノム, l_結果[0].A_配列);
        }

        /// <summary>
        /// 読み通すリードが 2 本しか無ければ、配列を変えない
        /// </summary>
        [Fact]
        public void Get_閉じた配列群_読み通すリードが足りない_変えない()
        {
            var l_配列 = Get_隙間のある配列();
            var l_結果 = RunMeetingGapFiller.Get_閉じた配列群([(C_項目_S, l_配列)], static () => Get_組群(new string('T', C_連なりの長さ), 2, false), out var l_対象数, out var l_閉じた番号);
            Assert.Equal(1, l_対象数);
            Assert.Empty(l_閉じた番号);
            Assert.Equal(l_配列, l_結果[0].A_配列);
        }

        /// <summary>
        /// 同じ塩基の連なりが 2 つ並んでいても、読み通すリードのある方だけで合わせる
        /// </summary>
        [Fact]
        public void Get_閉じた配列群_連なりが2つ_読み通すリードのある方で合わせる()
        {
            const string C_手前 = "TTTTTTTTTTTTTGGCACCGATACTCAGG";
            var l_連なり = new string('T', C_連なりの長さ);
            var l_ゲノム = Get_左() + C_手前 + l_連なり + Get_右();
            var l_結果 = RunMeetingGapFiller.Get_閉じた配列群([(C_項目_S, Get_隙間のある配列())], () => Get_組群(l_連なり, 3, false, C_手前), out _, out var l_閉じた番号);
            Assert.Equal([0], l_閉じた番号[C_項目_S]);
            Assert.Equal(l_ゲノム, l_結果[0].A_配列);
        }

        /// <summary>
        /// 両側が違う塩基の連なりに着くときは閉じない
        /// </summary>
        [Fact]
        public void Get_閉じた配列群_違う塩基の連なり_変えない()
        {
            var l_配列 = Get_隙間のある配列();
            var l_左のリード = Get_組群(new string('T', C_連なりの長さ), 0, false).Take(C_脇の長さ / C_リードの間隔);
            var l_右のリード = Get_組群(new string('A', C_連なりの長さ), 0, false).Skip(C_脇の長さ / C_リードの間隔);
            var l_結果 = RunMeetingGapFiller.Get_閉じた配列群([(C_項目_S, l_配列)], () => l_左のリード.Concat(l_右のリード), out _, out var l_閉じた番号);
            Assert.Empty(l_閉じた番号);
            Assert.Equal(l_配列, l_結果[0].A_配列);
        }

        /// <summary>
        /// 片が短い N の列は対象にせず、リードを読まない
        /// </summary>
        [Fact]
        public void Get_閉じた配列群_片が短い_対象にしない()
        {
            var l_配列 = string.Concat(Get_左().AsSpan(0, C_短い片の長さ), new string(Consts.塩基コード.N, C_Nの数), Get_右());
            var l_Is読んだ = false;
            var l_結果 = RunMeetingGapFiller.Get_閉じた配列群([(C_項目_S, l_配列)], () =>
            {
                l_Is読んだ = true;
                return [];
            }, out var l_対象数, out _);
            Assert.False(l_Is読んだ);
            Assert.Equal(0, l_対象数);
            Assert.Equal(l_配列, l_結果[0].A_配列);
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
        /// 連なりの左の配列 (末尾は連なりと違う塩基)
        /// </summary>
        /// <returns>配列</returns>
        private static string Get_左()
        {
            return Get_乱数の配列(C_脇の長さ - 1, C_左の種) + "C";
        }

        /// <summary>
        /// 連なりの右の配列 (先頭は連なりと違う塩基)
        /// </summary>
        /// <returns>配列</returns>
        private static string Get_右()
        {
            return "G" + Get_乱数の配列(C_脇の長さ - 1, C_右の種);
        }

        /// <summary>
        /// 連なりとその手前 40 bp を N の列に置き換えた配列
        /// </summary>
        /// <returns>配列</returns>
        private static string Get_隙間のある配列()
        {
            return string.Concat(Get_左().AsSpan(0, C_脇の長さ - C_片と連なりの間), new string(Consts.塩基コード.N, C_Nの数), Get_右());
        }

        /// <summary>
        /// ゲノムから一定の間隔で単一のリードを取る。連なりを読み終えたリードは、決めた本数のほかは続きが崩れる (連なりは 1 本ごとに長さも変わる)
        /// </summary>
        /// <param name="p_連なり">連なり</param>
        /// <param name="p_読み通す本数">崩れずに読み通すリードの本数</param>
        /// <param name="p_Is逆向き">リードを全部逆向きにするか (連なりの右から読む)</param>
        /// <param name="p_手前">左の配列と連なりの間に置く配列</param>
        /// <returns>リードの一覧 (右のリードは連なりを含まないものと、右から読むもの)</returns>
        private static List<(string A_順リード, string A_逆リード)> Get_組群(string p_連なり, int p_読み通す本数, bool p_Is逆向き, string p_手前 = "")
        {
            var l_左 = Get_左() + p_手前;
            var l_右 = Get_右();
            var l_順の側 = Get_片側のリード群(l_左, p_連なり, l_右, p_Is逆向き ? 0 : p_読み通す本数, C_崩れの種);
            var l_逆の側 = Get_片側のリード群(Util.V_逆相補_曖昧塩基あり(l_右), Util.V_逆相補_曖昧塩基あり(p_連なり), Util.V_逆相補_曖昧塩基あり(l_左), p_Is逆向き ? p_読み通す本数 : 0, C_崩れの種 + 1);
            return [.. l_順の側.Concat(l_逆の側).Select(static x => (x, string.Empty))];
        }

        /// <summary>
        /// 手前から連なりへ向かって読むリードを取る
        /// </summary>
        /// <param name="p_手前">連なりの手前の配列</param>
        /// <param name="p_連なり">連なり</param>
        /// <param name="p_続き">連なりの続きの配列</param>
        /// <param name="p_読み通す本数">崩れずに読み通すリードの本数</param>
        /// <param name="p_種">崩れた続きを作る乱数の種</param>
        /// <returns>リードの一覧</returns>
        private static List<string> Get_片側のリード群(string p_手前, string p_連なり, string p_続き, int p_読み通す本数, int p_種)
        {
            List<string> l_結果 = [];
            var l_読み通した = 0;
            for (var l_始め = 0; l_始め < p_手前.Length - C_リードの間隔; l_始め += C_リードの間隔)
            {
                var l_Is届く = l_始め + C_リード長 >= p_手前.Length + p_連なり.Length + C_リードの間隔 * C_リードの間隔 * 2;
                var l_Is読み通す = l_Is届く && l_読み通した < p_読み通す本数;
                l_読み通した += l_Is読み通す ? 1 : 0;
                var l_続き = l_Is読み通す ? p_続き : Get_乱数の配列(C_リード長, p_種 + l_始め);
                l_結果.Add(string.Concat(p_手前, p_連なり, l_続き).Substring(l_始め, C_リード長));
            }

            return l_結果;
        }

        #endregion
    }
}
