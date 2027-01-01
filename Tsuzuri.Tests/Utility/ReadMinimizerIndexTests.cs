using Tsuzuri.Commons;
using Tsuzuri.Utilities;

namespace Tsuzuri.Tests.Utility
{
    /// <summary>
    /// minimizer 索引の「出てくるか」が、リードとその逆相補を愚直に探した結果と一致することの検証
    /// </summary>
    public class ReadMinimizerIndexTests
    {
        #region 定数

        /// <summary>
        /// 表区切り
        /// </summary>
        private const string C_表区切り = "|";

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 書き始める位置は振り分け先の順、同じ振り分け先の中は束の順 (束を連ねて順を保って振り分けたのと同じ並び)
        /// </summary>
        [Fact]
        public void Get_書き始め_振り分け先の中は束の順()
        {
            var l_束0 = new long[ReadMinimizerIndex.C_振り分け先の数];
            var l_束1 = new long[ReadMinimizerIndex.C_振り分け先の数];
            (l_束0[0], l_束0[2]) = (2L, 1L);
            (l_束1[0], l_束1[1]) = (3L, 4L);

            var l_先頭 = ReadMinimizerIndex.Get_書き始め([l_束0, l_束1]);

            Assert.Equal([0L, 5L, 9L, 10L], l_先頭[..4]);
            Assert.Equal(10L, l_先頭[^1]);
            Assert.Equal([0L, 5L, 9L], l_束0[..3]);
            Assert.Equal([2L, 5L, 10L], l_束1[..3]);
        }

        /// <summary>
        /// ファイルに預けて戻した索引は、位置の持ち方によらず元と同じ答えを返し、預けている間の問い合わせは例外になる
        /// </summary>
        /// <param name="p_32bitの上限">位置を 32 bit で持つ塩基数の上限</param>
        [Theory]
        [InlineData(uint.MaxValue)]
        [InlineData(0L)]
        public void Is成功_預ける_戻すと同じ答えを返す(long p_32bitの上限)
        {
            var (l_リード群, l_調べる, _) = Get_照合データ(5, 0.02D, ReadMinimizerIndex.C_最短の問い合わせ長);
            var l_索引 = ReadMinimizerIndex.V_構築(() => l_リード群, p_32bitの上限: p_32bitの上限);
            var l_期待 = Get_答え(l_索引, l_調べる);
            var l_パス = Path.Combine(Path.GetTempPath(), $"Tsuzuri_park_{Guid.NewGuid():N}.bin");
            try
            {
                for (var l_回 = 0; l_回 < 2; l_回++)
                {
                    Assert.True(l_索引.Is成功_預ける(l_パス));
                    _ = Assert.ThrowsAny<Exception>(() => l_索引.Get_出現数(l_調べる[0], 1));
                    l_索引.V_戻す();
                    Assert.Equal(l_期待, Get_答え(l_索引, l_調べる));
                }

                l_索引.V_消す_預けた分();
                Assert.False(File.Exists(l_パス));
            }
            finally
            {
                File.Delete(l_パス);
            }
        }

        /// <summary>
        /// 書けない場所を渡したときは預けず、そのまま問い合わせられる
        /// </summary>
        [Fact]
        public void Is成功_預ける_書けなければ持ち続ける()
        {
            var (l_リード群, l_調べる, _) = Get_照合データ(6, 0.02D, ReadMinimizerIndex.C_最短の問い合わせ長);
            var l_索引 = ReadMinimizerIndex.V_構築(() => l_リード群);
            var l_期待 = Get_答え(l_索引, l_調べる);

            Assert.False(l_索引.Is成功_預ける(Path.Combine(Path.GetTempPath(), $"Tsuzuri_none_{Guid.NewGuid():N}", "x.bin")));

            Assert.Equal(l_期待, Get_答え(l_索引, l_調べる));
        }

        /// <summary>
        /// 愚直な照合と一致する
        /// </summary>
        /// <param name="p_種"></param>
        /// <param name="p_誤り率"></param>
        [Theory]
        [InlineData(1, 0.02D)]
        [InlineData(2, 0.0D)]
        [InlineData(3, 0.05D)]
        public void V_愚直な照合と一致する(int p_種, double p_誤り率)
        {
            var l_乱数 = new Random(p_種);
            var l_反復 = new string([..Enumerable.Range(0, 60).Select(_ => Consts.塩基文字[l_乱数.Next(4)])]);
            var l_ゲノム = string.Concat(Enumerable.Range(0, 20).Select(i => i % 7 == 3 ? l_反復 : new string([..Enumerable.Range(0, 100).Select(_ => Consts.塩基文字[l_乱数.Next(4)])])));
            var l_リード群 = new List<string>();
            for (var l_インデックス = 0; l_インデックス < 400; l_インデックス++)
            {
                var l_長さ = l_乱数.Next(20, 151);
                var l_開始 = l_乱数.Next(0, l_ゲノム.Length - l_長さ);
                var l_文字 = l_ゲノム.Substring(l_開始, l_長さ).ToCharArray();
                for (var l_文字の位置 = 0; l_文字の位置 < l_文字.Length; l_文字の位置++)
                {
                    if (l_乱数.NextDouble() < p_誤り率)
                    {
                        l_文字[l_文字の位置] = l_乱数.Next(10) == 0 ? 'N' : Consts.塩基文字[l_乱数.Next(4)];
                    }
                }

                var l_リード = new string(l_文字);
                l_リード群.Add(l_乱数.Next(2) == 0 ? l_リード : Get_逆相補(l_リード));
            }

            var l_索引 = ReadMinimizerIndex.V_構築(() => l_リード群);
            var l_全文 = string.Join(C_表区切り, l_リード群.SelectMany(static x => new[] { x, Get_逆相補(x) }));
            var l_調べる = new List<string>();
            for (var l_インデックス = 0; l_インデックス < 3_000; l_インデックス++)
            {
                var l_長さ = l_乱数.Next(ReadMinimizerIndex.C_最短の問い合わせ長, 90);
                var l_元 = l_インデックス % 3 == 0 ? l_ゲノム : l_リード群[l_乱数.Next(l_リード群.Count)];
                if (l_元.Length < l_長さ)
                {
                    continue;
                }

                var l_配列 = l_元.Substring(l_乱数.Next(0, l_元.Length - l_長さ + 1), l_長さ);
                if (!l_配列.Contains('N'))
                {
                    l_調べる.Add(l_インデックス % 2 == 0 ? l_配列 : Get_逆相補(l_配列));
                }
            }

            foreach (var l_配列 in l_調べる)
            {
                Assert.True(l_全文.Contains(l_配列, StringComparison.Ordinal) == l_索引.Has出現(l_配列), l_配列);
            }
        }

        /// <summary>
        /// 窓の種数 17 の索引 (直接作ったものと、既定の索引から窓違いで作ったもの) も、愚直な照合と一致する (31〜89 塩基の問い合わせ)
        /// </summary>
        /// <param name="p_種"></param>
        /// <param name="p_誤り率"></param>
        [Theory]
        [InlineData(1, 0.02D)]
        [InlineData(2, 0.0D)]
        [InlineData(3, 0.05D)]
        public void V_窓17の索引も愚直な照合と一致する(int p_種, double p_誤り率)
        {
            var (l_リード群, l_調べる, l_全文) = Get_照合データ(p_種, p_誤り率, ReadMinimizerIndex.C_短い問い合わせの最短長);
            var l_窓17 = ReadMinimizerIndex.V_構築(() => l_リード群, 17);
            var l_既定から = ReadMinimizerIndex.V_構築(() => l_リード群).Get_窓違い(17);
            foreach (var l_配列 in l_調べる)
            {
                var l_期待 = l_全文.Contains(l_配列, StringComparison.Ordinal);
                Assert.True(l_期待 == l_窓17.Has出現(l_配列), l_配列);
                Assert.True(l_期待 == l_既定から.Has出現(l_配列), l_配列);
            }
        }

        /// <summary>
        /// 位置を 40 bit で持つ索引 (32 bit の上限を 0 にして作る) と、そこから窓違いで作った索引は、32 bit の索引と同じ順の前後と同じ出現数を返す
        /// </summary>
        [Fact]
        public void V_構築_位置を40bitで持っても同じ答えを返す()
        {
            var (l_リード群, l_調べる, _) = Get_照合データ(2, 0.02D, ReadMinimizerIndex.C_最短の問い合わせ長);
            var l_索引32 = ReadMinimizerIndex.V_構築(() => l_リード群);
            var l_索引40 = ReadMinimizerIndex.V_構築(() => l_リード群, p_32bitの上限: 0L);
            var l_窓違い40 = l_索引40.Get_窓違い(17);
            var l_窓違い32 = l_索引32.Get_窓違い(17);
            foreach (var l_配列 in l_調べる)
            {
                Assert.Equal(l_索引32.Get_前後群(l_配列, 40, 100), l_索引40.Get_前後群(l_配列, 40, 100));
                Assert.Equal(l_窓違い32.Get_出現数(l_配列, 100), l_窓違い40.Get_出現数(l_配列, 100));
            }

            Assert.True(l_索引40.A_使用量 > l_索引32.A_使用量);
        }

        /// <summary>
        /// 区間が束の大きさを超える本数あり N で区切られていても、出現数はリードを総当たりで数えた数と一致する
        /// </summary>
        [Fact]
        public void V_構築_区間が複数の束にわたっても総当たりと一致する()
        {
            var l_乱数 = new Random(7);
            var l_ゲノム = new string([.. Enumerable.Range(0, 20_000).Select(_ => Consts.塩基文字[l_乱数.Next(4)])]);
            List<string> l_リード群 = [];
            for (var l_インデックス = 0; l_インデックス < 6_000; l_インデックス++)
            {
                var l_文字 = l_ゲノム.Substring(l_乱数.Next(0, l_ゲノム.Length - 100), 100).ToCharArray();
                l_文字[l_乱数.Next(0, l_文字.Length)] = 'N';
                l_リード群.Add(new string(l_文字));
            }

            var l_索引 = ReadMinimizerIndex.V_構築(() => l_リード群);
            for (var l_インデックス = 0; l_インデックス < 100; l_インデックス++)
            {
                var l_配列 = l_ゲノム.Substring(l_乱数.Next(0, l_ゲノム.Length - 45), 45);
                Assert.Equal(Get_総当たりの数(l_リード群, l_配列), l_索引.Get_出現数(l_配列, 1_000));
            }
        }

        /// <summary>
        /// 窓違いで作った窓 17 の索引と、窓 17 で直接作った索引は、同じ問い合わせに同じ出現数を返す
        /// </summary>
        [Fact]
        public void Get_窓違い17は窓17で直接作った索引と出現数が一致する()
        {
            var (l_リード群, l_調べる, _) = Get_照合データ(1, 0.02D, ReadMinimizerIndex.C_短い問い合わせの最短長);
            var l_窓17 = ReadMinimizerIndex.V_構築(() => l_リード群, 17);
            var l_既定から = ReadMinimizerIndex.V_構築(() => l_リード群).Get_窓違い(17);
            foreach (var l_配列 in l_調べる)
            {
                Assert.Equal(l_窓17.Get_出現数(l_配列, 100), l_既定から.Get_出現数(l_配列, 100));
            }
        }

        /// <summary>
        /// 窓 17 の索引は、最短の問い合わせ長 (31) に満たない 30 塩基の配列を拒む
        /// </summary>
        [Fact]
        public void V_窓17の索引は31塩基未満の配列を拒む()
        {
            var l_乱数 = new Random(4);
            var l_リード = new string([..Enumerable.Range(0, 100).Select(_ => Consts.塩基文字[l_乱数.Next(4)])]);
            var l_索引 = ReadMinimizerIndex.V_構築(() => [l_リード], 17);
            _ = Assert.Throws<ArgumentException>(() => l_索引.Get_出現数(l_リード.AsSpan(0, 30), 1));
        }

        /// <summary>
        /// 既定の窓の索引は、最短の問い合わせ長 (41) に満たない 31〜40 塩基の配列を、今までどおり拒む
        /// </summary>
        /// <param name="p_長さ">問い合わせの長さ</param>
        [Theory]
        [InlineData(31)]
        [InlineData(35)]
        [InlineData(40)]
        public void V_既定の窓の索引は41塩基未満の配列を拒む(int p_長さ)
        {
            var l_乱数 = new Random(6);
            var l_リード = new string([..Enumerable.Range(0, 100).Select(_ => Consts.塩基文字[l_乱数.Next(4)])]);
            var l_索引 = ReadMinimizerIndex.V_構築(() => [l_リード]);
            _ = Assert.Throws<ArgumentException>(() => l_索引.Get_出現数(l_リード.AsSpan(0, p_長さ), 1));
        }

        /// <summary>
        /// 錨の直前と直後を、リードが逆相補で入っていても錨の向きで返す
        /// </summary>
        [Fact]
        public void Get_前後群_錨の向きで前後を返す()
        {
            var l_乱数 = new Random(5);
            var l_ゲノム = new string([..Enumerable.Range(0, 300).Select(_ => Consts.塩基文字[l_乱数.Next(4)])]);
            var l_索引 = ReadMinimizerIndex.V_構築(() => [l_ゲノム.Substring(50, 150), Get_逆相補(l_ゲノム.Substring(80, 150))]);
            var l_錨 = l_ゲノム.Substring(120, ReadMinimizerIndex.C_最短の問い合わせ長);
            var l_錨の終わり = 120 + ReadMinimizerIndex.C_最短の問い合わせ長;
            var l_前後群 = l_索引.Get_前後群(l_錨, 200, 10).OrderBy(x => x.A_前.Length).ToList();
            Assert.Equal([(l_ゲノム[80..120], l_ゲノム[l_錨の終わり..230]), (l_ゲノム[50..120], l_ゲノム[l_錨の終わり..200])], l_前後群);
        }

        /// <summary>
        /// 多くのリードに出てくる配列も、同じ場所を二重に数えずに上限まで数える
        /// </summary>
        /// <param name="p_上限">数え上げの上限</param>
        /// <param name="p_期待">期待する出現数</param>
        [Theory]
        [InlineData(100_000, 20_000)]
        [InlineData(5_000, 5_000)]
        public void Get_出現数_多く出てくる配列も上限まで重ねずに数える(int p_上限, int p_期待)
        {
            var l_乱数 = new Random(9);
            var l_単位 = new string([..Enumerable.Range(0, 60).Select(_ => Consts.塩基文字[l_乱数.Next(4)])]);
            var l_索引 = ReadMinimizerIndex.V_構築(() => Enumerable.Repeat(l_単位, 20_000));
            Assert.Equal(p_期待, l_索引.Get_出現数(l_単位.AsSpan(5, ReadMinimizerIndex.C_最短の問い合わせ長), p_上限));
        }

        /// <summary>
        /// 全窓の判定は、窓ごとに「窓に N が無ければ Has 出現、あれば false」と一致する (窓 27 と窓 17 の索引、窓長 31〜60 のうち索引の最短以上)
        /// </summary>
        /// <param name="p_窓の種数">索引の窓の種数</param>
        [Theory]
        [InlineData(27)]
        [InlineData(17)]
        public void V_判定_出現_全窓は窓ごとのHas出現と一致する(int p_窓の種数)
        {
            var (l_リード群, l_調べる, _) = Get_照合データ(7, 0.02D, ReadMinimizerIndex.C_短い問い合わせの最短長);
            var l_索引 = ReadMinimizerIndex.V_構築(() => l_リード群, p_窓の種数);
            var l_乱数 = new Random(11);
            for (var l_インデックス = 0; l_インデックス < 60; l_インデックス++)
            {
                var l_長さ = l_乱数.Next(50, 401);
                var l_連結 = string.Concat(Enumerable.Range(0, 20).Select(_ => l_調べる[l_乱数.Next(l_調べる.Count)]));
                var l_文字 = l_連結.Substring(0, l_長さ).ToCharArray();
                for (var l_文字の位置 = 0; l_文字の位置 < l_文字.Length; l_文字の位置++)
                {
                    if (l_乱数.Next(40) == 0)
                    {
                        l_文字[l_文字の位置] = 'N';
                    }
                }

                var l_配列 = new string(l_文字);
                for (var l_窓 = Math.Max(31, l_索引.A_最短の問い合わせ長); l_窓 <= 60 && l_窓 <= l_配列.Length; l_窓++)
                {
                    var l_結果 = new bool[l_配列.Length - l_窓 + 1];
                    l_索引.V_判定_出現_全窓(l_配列.AsSpan(), l_窓, l_結果.AsSpan());
                    for (var l_結果の番号 = 0; l_結果の番号 < l_結果.Length; l_結果の番号++)
                    {
                        var l_窓の配列 = l_配列.AsSpan(l_結果の番号, l_窓);
                        var l_期待 = !l_窓の配列.Contains('N') && l_索引.Has出現(l_窓の配列);
                        Assert.True(l_期待 == l_結果[l_結果の番号], $"窓 {l_窓} の開始 {l_結果の番号}");
                    }
                }
            }
        }

        /// <summary>
        /// 窓に同じ種が並ぶ反復でも、出てくる数と、末尾の塩基ごとの数が総当たりの数と一致する
        /// </summary>
        /// <param name="p_窓の種数">索引の窓の種数</param>
        /// <param name="p_反復">繰り返す単位</param>
        [Theory]
        [InlineData(17, "G")]
        [InlineData(17, "AT")]
        [InlineData(17, "ACGT")]
        [InlineData(ReadMinimizerIndex.C_窓の種数, "G")]
        [InlineData(ReadMinimizerIndex.C_窓の種数, "AT")]
        [InlineData(ReadMinimizerIndex.C_窓の種数, "ACGT")]
        [InlineData(ReadMinimizerIndex.C_窓の種数, "ACG")]
        public void Get_出現数_同じ種が並ぶ配列も総当たりの数と一致する(int p_窓の種数, string p_反復)
        {
            var l_乱数 = new Random(11);
            string l_乱数列(int p_長さ) => new([.. Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[l_乱数.Next(4)])]);
            string l_反復列(int p_長さ) => string.Concat(Enumerable.Repeat(p_反復, (p_長さ / p_反復.Length) + 1))[..p_長さ];
            var l_リード群 = Enumerable.Range(0, 40).Select(_ => l_乱数列(l_乱数.Next(0, 40)) + l_反復列(l_乱数.Next(30, 100)) + l_乱数列(l_乱数.Next(0, 40))).Select(x => l_乱数.Next(2) == 0 ? x : Get_逆相補(x)).ToList();
            var l_索引 = ReadMinimizerIndex.V_構築(() => l_リード群, p_窓の種数);

            var l_最短 = l_索引.A_最短の問い合わせ長;
            var l_見つけた数 = 0;
            for (var l_回 = 0; l_回 < 300; l_回++)
            {
                var l_元 = l_回 % 3 == 0 ? l_反復列(120) : l_リード群[l_乱数.Next(l_リード群.Count)];
                var l_長さ = Math.Min(l_元.Length, l_乱数.Next(l_最短, l_最短 + 30));
                if (l_長さ < l_最短)
                {
                    continue;
                }

                var l_調べる = l_元.Substring(l_乱数.Next(0, l_元.Length - l_長さ + 1), l_長さ);
                var l_数 = Get_総当たりの数(l_リード群, l_調べる);
                var l_末尾ごと = new int[Consts.塩基文字.Length];
                l_索引.V_数える_末尾の塩基ごと(l_調べる, int.MaxValue, l_末尾ごと);

                Assert.Equal(l_数, l_索引.Get_出現数(l_調べる, int.MaxValue));
                Assert.Equal(Consts.塩基文字.Select(x => Get_総当たりの数(l_リード群, l_調べる[..^1] + x)), l_末尾ごと);
                l_見つけた数 += l_数;
            }

            Assert.True(l_見つけた数 > 0);
        }

        /// <summary>
        /// 最初の窓の種の束が C_窓を替える束の大きさ を超える問い合わせ (G が 45 続いたあとに 20 塩基) も、Get_出現数・Has出現 がリードを総当たりで数えた数と一致する<br/>
        /// リードは、末尾に G が 60〜110 続く 300 本 (G の 15-mer の束が 4,096 項目を超える) と、問い合わせを 0〜5 本ずつ両方の向きで含む 160 本
        /// </summary>
        [Fact]
        public void Get_出現数_最初の窓の束が大きくても総当たりの数と一致する()
        {
            var (l_リード群, l_問い合わせ群) = Get_G_の連なりのデータ(21);
            var l_索引 = ReadMinimizerIndex.V_構築(() => l_リード群);

            foreach (var l_配列 in l_問い合わせ群)
            {
                var l_数 = Get_総当たりの数(l_リード群, l_配列);
                Assert.True(Math.Min(l_数, 1_000) == l_索引.Get_出現数(l_配列, 1_000), l_配列);
                Assert.True((l_数 > 0) == l_索引.Has出現(l_配列), l_配列);
            }

            Assert.Contains(l_問い合わせ群, x => Get_総当たりの数(l_リード群, x) > 0);
            Assert.Contains(l_問い合わせ群, x => Get_総当たりの数(l_リード群, x) == 0);
        }

        /// <summary>
        /// 並べた束から場所を集めても、束を頭から照らしたときと、前後群は順も上限での切れ方も同じで、数は総当たりとも同じ<br/>
        /// リードは、反復が 45〜140 続き、前後に 0〜40 塩基の乱数が付く 300 本 (両方の向き。反復で始まるもの・終わるものを含む)
        /// </summary>
        /// <param name="p_反復">繰り返す単位</param>
        /// <param name="p_窓の種数">索引の窓の種数</param>
        /// <param name="p_Is40bit">位置を 40 bit で持つか</param>
        [Theory]
        [InlineData("A", ReadMinimizerIndex.C_窓の種数, false)]
        [InlineData("A", ReadMinimizerIndex.C_窓の種数, true)]
        [InlineData("T", 17, false)]
        [InlineData("AT", ReadMinimizerIndex.C_窓の種数, false)]
        [InlineData("ACG", 17, true)]
        [InlineData("ACGT", ReadMinimizerIndex.C_窓の種数, false)]
        public void Get_前後群_並べた束から集めても頭から照らした順と同じ(string p_反復, int p_窓の種数, bool p_Is40bit)
        {
            var l_乱数 = new Random(51);
            string Get_乱数の配列(int p_長さ) => new([.. Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[l_乱数.Next(4)])]);
            string Get_反復の配列(int p_長さ) => string.Concat(Enumerable.Repeat(p_反復, (p_長さ / p_反復.Length) + 1))[..p_長さ];
            var l_リード群 = Enumerable.Range(0, 300).Select(x => (x % 4 == 0 ? string.Empty : Get_乱数の配列(l_乱数.Next(0, 41))) + Get_反復の配列(l_乱数.Next(45, 141)) + (x % 5 == 0 ? string.Empty : Get_乱数の配列(l_乱数.Next(0, 41)))).Select(x => l_乱数.Next(2) == 0 ? x : Get_逆相補(x)).ToList();
            var l_照らす索引 = ReadMinimizerIndex.V_構築(() => l_リード群, p_窓の種数, p_Is40bit ? 0L : uint.MaxValue);
            var l_並べる索引 = ReadMinimizerIndex.V_構築(() => l_リード群, p_窓の種数, p_Is40bit ? 0L : uint.MaxValue);
            l_照らす索引.A_場所を集めるときに並べる束の大きさ = int.MaxValue;
            l_並べる索引.A_場所を集めるときに並べる束の大きさ = 0;
            var l_最短 = l_照らす索引.A_最短の問い合わせ長;
            List<string> l_問い合わせ群 = [Get_反復の配列(l_最短), Get_反復の配列(l_最短 + 20), Get_乱数の配列(l_最短)];
            for (var l_回 = 0; l_回 < 200; l_回++)
            {
                var l_リード = l_リード群[l_乱数.Next(l_リード群.Count)];
                var l_長さ = Math.Min(l_リード.Length, l_乱数.Next(l_最短, l_最短 + 40));
                var l_始め = (l_回 % 3) switch { 0 => 0, 1 => l_リード.Length - l_長さ, _ => l_乱数.Next(0, l_リード.Length - l_長さ + 1) };
                var l_配列 = l_リード.Substring(l_始め, l_長さ);
                l_問い合わせ群.Add(l_回 % 2 == 0 ? l_配列 : Get_逆相補(l_配列));
            }

            var l_複数ある = 0;
            foreach (var l_配列 in l_問い合わせ群)
            {
                var l_総当たり = Get_総当たりの数(l_リード群, l_配列);
                l_複数ある += l_総当たり > 1 ? 1 : 0;
                foreach (var l_上限 in new[] { 1, 3, 64, int.MaxValue })
                {
                    Assert.Equal(l_照らす索引.Get_前後群(l_配列, 151, l_上限), l_並べる索引.Get_前後群(l_配列, 151, l_上限));
                    Assert.Equal(Math.Min(l_総当たり, l_上限), l_並べる索引.Get_出現数(l_配列, l_上限));
                }
            }

            Assert.True(l_複数ある > 10);
            Assert.Equal(0, l_照らす索引.A_並べた束の数);
            Assert.True(l_並べる索引.A_並べた束の数 > 0);
        }

        /// <summary>
        /// 種の束が C_並べる束の大きさ を超える反復の問い合わせも、末尾の塩基ごとの数が、リードを総当たりで数えた数と一致する<br/>
        /// リードは、反復が 60〜140 続き、前後に 0〜40 塩基の乱数が付く 300 本 (両方の向き。反復で始まるもの・終わるものを含む)。位置を 40 bit で持つ索引と、預けて読み戻した索引でも比べる
        /// </summary>
        /// <param name="p_反復">繰り返す単位</param>
        /// <param name="p_窓の種数">索引の窓の種数</param>
        /// <param name="p_Is40bit">位置を 40 bit で持つか</param>
        [Theory]
        [InlineData("A", ReadMinimizerIndex.C_窓の種数, false)]
        [InlineData("A", ReadMinimizerIndex.C_窓の種数, true)]
        [InlineData("T", 17, false)]
        [InlineData("AT", ReadMinimizerIndex.C_窓の種数, false)]
        [InlineData("ACG", 17, true)]
        [InlineData("ACGT", ReadMinimizerIndex.C_窓の種数, false)]
        public void V_数える_末尾の塩基ごと_束が大きくても総当たりの数と一致する(string p_反復, int p_窓の種数, bool p_Is40bit)
        {
            var l_乱数 = new Random(31);
            string Get_乱数の配列(int p_長さ) => new([.. Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[l_乱数.Next(4)])]);
            string Get_反復の配列(int p_長さ) => string.Concat(Enumerable.Repeat(p_反復, (p_長さ / p_反復.Length) + 1))[..p_長さ];
            var l_リード群 = Enumerable.Range(0, 300).Select(x => (x % 4 == 0 ? string.Empty : Get_乱数の配列(l_乱数.Next(0, 41))) + Get_反復の配列(l_乱数.Next(60, 141)) + (x % 5 == 0 ? string.Empty : Get_乱数の配列(l_乱数.Next(0, 41)))).Select(x => l_乱数.Next(2) == 0 ? x : Get_逆相補(x)).ToList();
            var l_索引 = ReadMinimizerIndex.V_構築(() => l_リード群, p_窓の種数, p_Is40bit ? 0L : uint.MaxValue);
            var l_最短 = l_索引.A_最短の問い合わせ長;
            List<string> l_問い合わせ群 = [Get_反復の配列(l_最短), Get_反復の配列(l_最短 + 20)];
            for (var l_回 = 0; l_回 < 120; l_回++)
            {
                var l_リード = l_リード群[l_乱数.Next(l_リード群.Count)];
                var l_長さ = Math.Min(l_リード.Length, l_乱数.Next(l_最短, l_最短 + 40));
                var l_始め = (l_回 % 3) switch { 0 => 0, 1 => l_リード.Length - l_長さ, _ => l_乱数.Next(0, l_リード.Length - l_長さ + 1) };
                var l_配列 = l_リード.Substring(l_始め, l_長さ);
                l_問い合わせ群.Add(l_回 % 2 == 0 ? l_配列 : Get_逆相補(l_配列));
            }

            var l_期待群 = l_問い合わせ群.Select(x => Consts.塩基文字.Select(y => Get_総当たりの数(l_リード群, x[..^1] + y)).ToArray()).ToList();
            void Assert_一致()
            {
                for (var l_番号 = 0; l_番号 < l_問い合わせ群.Count; l_番号++)
                {
                    foreach (var l_上限 in new[] { 2, int.MaxValue })
                    {
                        var l_数 = new int[Consts.塩基文字.Length];
                        l_索引.V_数える_末尾の塩基ごと(l_問い合わせ群[l_番号], l_上限, l_数);
                        Assert.Equal(l_期待群[l_番号].Select(x => Math.Min(x, l_上限)), l_数);
                    }
                }
            }

            Assert_一致();
            Assert.Contains(l_期待群, x => x.Max() > 100);
            Assert.True(l_索引.A_並べた束の数 > 0);
            var l_パス = Path.GetTempFileName();
            try
            {
                Assert.True(l_索引.Is成功_預ける(l_パス));
                Assert.Equal(0, l_索引.A_並べた束の数);
                l_索引.V_戻す();
                Assert_一致();
            }
            finally
            {
                File.Delete(l_パス);
            }
        }

        /// <summary>
        /// 最初の窓の種の束が大きい窓を含む配列でも、全窓の判定がリードを総当たりで探した結果と一致する (問い合わせ 6 つをつないだ配列、窓長 41・52・70)
        /// </summary>
        [Fact]
        public void V_判定_出現_全窓_最初の窓の束が大きくても総当たりと一致する()
        {
            var (l_リード群, l_問い合わせ群) = Get_G_の連なりのデータ(22);
            var l_索引 = ReadMinimizerIndex.V_構築(() => l_リード群);
            var l_配列 = string.Concat(l_問い合わせ群.Take(6));
            foreach (var l_窓 in new[] { 41, 52, 70 })
            {
                var l_結果 = new bool[l_配列.Length - l_窓 + 1];
                l_索引.V_判定_出現_全窓(l_配列.AsSpan(), l_窓, l_結果.AsSpan());
                for (var l_結果の番号 = 0; l_結果の番号 < l_結果.Length; l_結果の番号++)
                {
                    Assert.True((Get_総当たりの数(l_リード群, l_配列.Substring(l_結果の番号, l_窓)) > 0) == l_結果[l_結果の番号], $"窓 {l_窓} の開始 {l_結果の番号}");
                }
            }
        }

        /// <summary>
        /// 末尾の塩基を替えた 4 本をまとめて数えた結果は、1 本ずつ Get_出現数 で数えた結果と一致する (窓 17 と 27、最短の問い合わせ長ちょうどとそれより長い配列、上限 1・2・1,000)
        /// </summary>
        /// <param name="p_種">乱数の種</param>
        /// <param name="p_誤り率">リードに入れる誤りの率</param>
        /// <param name="p_窓の種数">索引の窓の種数</param>
        [Theory]
        [InlineData(1, 0.02D, 17)]
        [InlineData(2, 0.0D, 17)]
        [InlineData(3, 0.05D, 27)]
        [InlineData(4, 0.0D, 27)]
        public void V_数える_末尾の塩基ごと_1本ずつ数えた結果と一致する(int p_種, double p_誤り率, int p_窓の種数)
        {
            var l_最短 = ReadMinimizerIndex.C_種長 + p_窓の種数 - 1;
            var (l_リード群, l_調べる, _) = Get_照合データ(p_種, p_誤り率, l_最短);
            var l_索引 = ReadMinimizerIndex.V_構築(() => l_リード群, p_窓の種数);
            var l_短い配列群 = l_調べる.Select(x => x[..l_最短]);

            var l_見つかった数 = 0;
            foreach (var l_配列 in l_調べる.Concat(l_短い配列群))
            {
                foreach (var l_上限 in new[] { 1, 2, 1_000 })
                {
                    l_見つかった数 += Assert_末尾の塩基ごと(l_索引, l_配列, l_上限);
                }
            }

            Assert.True(l_見つかった数 > 0);
        }

        /// <summary>
        /// 最初の窓の種の束が大きい配列でも、末尾の塩基を替えた 4 本をまとめて数えた結果は 1 本ずつ数えた結果と一致する
        /// </summary>
        /// <param name="p_窓の種数">索引の窓の種数</param>
        [Theory]
        [InlineData(17)]
        [InlineData(27)]
        public void V_数える_末尾の塩基ごと_束が大きくても1本ずつ数えた結果と一致する(int p_窓の種数)
        {
            var (l_リード群, l_問い合わせ群) = Get_G_の連なりのデータ(23);
            var l_索引 = ReadMinimizerIndex.V_構築(() => l_リード群, p_窓の種数);
            var l_最短 = l_索引.A_最短の問い合わせ長;

            var l_見つかった数 = 0;
            foreach (var l_配列 in l_問い合わせ群)
            {
                foreach (var l_長さ in new[] { l_最短, l_最短 + 1, 52, l_配列.Length })
                {
                    l_見つかった数 += Assert_末尾の塩基ごと(l_索引, l_配列[..l_長さ], 1_000);
                    l_見つかった数 += Assert_末尾の塩基ごと(l_索引, l_配列[^l_長さ..], 2);
                }
            }

            Assert.True(l_見つかった数 > 0);
        }

        /// <summary>
        /// 全窓の判定は、窓長が索引の最短の問い合わせ長に満たない場合と、結果の長さが合わない場合に ArgumentException を投げる
        /// </summary>
        [Fact]
        public void V_判定_出現_全窓は窓の短さと結果の長さの違いを拒む()
        {
            var l_乱数 = new Random(12);
            var l_配列 = new string([..Enumerable.Range(0, 100).Select(_ => Consts.塩基文字[l_乱数.Next(4)])]);
            var l_索引 = ReadMinimizerIndex.V_構築(() => [l_配列], 17);
            Assert.Throws<ArgumentException>(() => l_索引.V_判定_出現_全窓(l_配列.AsSpan(), 30, new bool[71]));
            Assert.Throws<ArgumentException>(() => l_索引.V_判定_出現_全窓(l_配列.AsSpan(), 41, new bool[10]));
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// まとめて数えた 4 本の数が、1 本ずつ数えた数と一致することを確かめる
        /// </summary>
        /// <param name="p_索引">索引</param>
        /// <param name="p_配列">配列 (末尾の塩基は替えて調べる)</param>
        /// <param name="p_上限">数える上限</param>
        /// <returns>4 本の数の和</returns>
        private static int Assert_末尾の塩基ごと(ReadMinimizerIndex p_索引, string p_配列, int p_上限)
        {
            var l_数 = new int[Consts.塩基文字.Length];
            p_索引.V_数える_末尾の塩基ごと(p_配列, p_上限, l_数);
            for (var l_塩基の番号 = 0; l_塩基の番号 < Consts.塩基文字.Length; l_塩基の番号++)
            {
                var l_替えた配列 = p_配列[..^1] + Consts.塩基文字[l_塩基の番号];
                var l_期待 = p_索引.Get_出現数(l_替えた配列, p_上限);
                Assert.True(l_期待 == l_数[l_塩基の番号], $"{l_替えた配列} 上限 {p_上限}: {l_期待} != {l_数[l_塩基の番号]}");
            }

            return l_数.Sum();
        }

        /// <summary>
        /// 逆相補
        /// </summary>
        /// <param name="p_配列"></param>
        /// <returns></returns>
        private static string Get_逆相補(string p_配列)
        {
            return new string([..p_配列.Reverse().Select(static x => x switch
            {
                'A' => 'T',
                'C' => 'G',
                'G' => 'C',
                'T' => 'A',
                _ => 'N'
            })]);
        }

        /// <summary>
        /// G の連なりのリードと、G が 45 続いたあとに 20 塩基が続く問い合わせを作る<br/>
        /// リードは、乱数の 30〜60 塩基のあとに G が 60〜110 続く 300 本 (半分は逆相補) と、乱数の 20 塩基 + 問い合わせ + 乱数の 30 塩基を、問い合わせごとに 0〜5 本 (向きは交互)。<br/>
        /// 問い合わせは 32 個 (半分は逆相補の向きで問い合わせる)
        /// </summary>
        /// <param name="p_種">乱数の種</param>
        /// <returns>(リード群, 問い合わせ群)</returns>
        private static (List<string> A_リード群, List<string> A_問い合わせ群) Get_G_の連なりのデータ(int p_種)
        {
            var l_乱数 = new Random(p_種);
            string Get_乱数の配列(int p_長さ) => new([.. Enumerable.Range(0, p_長さ).Select(_ => Consts.塩基文字[l_乱数.Next(4)])]);
            var l_リード群 = new List<string>();
            for (var l_インデックス = 0; l_インデックス < 300; l_インデックス++)
            {
                var l_リード = Get_乱数の配列(l_乱数.Next(30, 61)) + new string(Consts.塩基コード.G, l_乱数.Next(60, 111));
                l_リード群.Add(l_インデックス % 2 == 0 ? l_リード : Get_逆相補(l_リード));
            }

            var l_問い合わせ群 = new List<string>();
            for (var l_インデックス = 0; l_インデックス < 32; l_インデックス++)
            {
                var l_配列 = new string(Consts.塩基コード.G, 45) + Get_乱数の配列(20);
                for (var l_内側のインデックス = 0; l_内側のインデックス < l_インデックス % 6; l_内側のインデックス++)
                {
                    var l_リード = Get_乱数の配列(20) + l_配列 + Get_乱数の配列(30);
                    l_リード群.Add(l_内側のインデックス % 2 == 0 ? l_リード : Get_逆相補(l_リード));
                }

                l_問い合わせ群.Add(l_インデックス % 2 == 0 ? l_配列 : Get_逆相補(l_配列));
            }

            return (l_リード群, l_問い合わせ群);
        }

        /// <summary>
        /// リードの中に、配列か逆相補が出てくる場所の数を総当たりで数える (重なりも別に数える)
        /// </summary>
        /// <param name="p_リード群">リード群</param>
        /// <param name="p_配列">配列</param>
        /// <returns>出てくる場所の数</returns>
        private static int Get_総当たりの数(List<string> p_リード群, string p_配列)
        {
            var l_逆 = Get_逆相補(p_配列);
            var l_数 = 0;
            foreach (var l_リード in p_リード群)
            {
                for (var l_配列の位置 = 0; l_配列の位置 + p_配列.Length <= l_リード.Length; l_配列の位置++)
                {
                    l_数 += (l_リード.AsSpan(l_配列の位置, p_配列.Length).SequenceEqual(p_配列) ? 1 : 0) + (l_リード.AsSpan(l_配列の位置, p_配列.Length).SequenceEqual(l_逆) ? 1 : 0);
                }
            }

            return l_数;
        }

        /// <summary>
        /// 索引に、出てくる数と前後の塩基と全窓の判定を問い合わせた結果を 1 つの文字列にする
        /// </summary>
        /// <param name="p_索引">索引</param>
        /// <param name="p_調べる">問い合わせる配列群</param>
        /// <returns>答えを並べた文字列</returns>
        private static string Get_答え(ReadMinimizerIndex p_索引, List<string> p_調べる)
        {
            return string.Join('\n', p_調べる.Select(x =>
            {
                var l_判定 = new bool[x.Length - ReadMinimizerIndex.C_最短の問い合わせ長 + 1];
                p_索引.V_判定_出現_全窓(x, ReadMinimizerIndex.C_最短の問い合わせ長, l_判定);
                return $"{p_索引.Get_出現数(x, 100)} {string.Join(',', p_索引.Get_前後群(x, 30, 20))} {string.Concat(l_判定.Select(static y => y ? '1' : '0'))}";
            }));
        }

        /// <summary>
        /// 愚直な照合と比べるための、リード群・問い合わせ群・全文を作る
        /// </summary>
        /// <param name="p_種">乱数の種</param>
        /// <param name="p_誤り率">リードに入れる誤りの率</param>
        /// <param name="p_最短">問い合わせの最短長</param>
        /// <returns>(リード群, 問い合わせ群, リードとその逆相補をつないだ全文)</returns>
        private static (List<string> A_リード群, List<string> A_調べる, string A_全文) Get_照合データ(int p_種, double p_誤り率, int p_最短)
        {
            var l_乱数 = new Random(p_種);
            var l_反復 = new string([..Enumerable.Range(0, 60).Select(_ => Consts.塩基文字[l_乱数.Next(4)])]);
            var l_ゲノム = string.Concat(Enumerable.Range(0, 20).Select(i => i % 7 == 3 ? l_反復 : new string([..Enumerable.Range(0, 100).Select(_ => Consts.塩基文字[l_乱数.Next(4)])])));
            var l_リード群 = new List<string>();
            for (var l_インデックス = 0; l_インデックス < 400; l_インデックス++)
            {
                var l_長さ = l_乱数.Next(20, 151);
                var l_開始 = l_乱数.Next(0, l_ゲノム.Length - l_長さ);
                var l_文字 = l_ゲノム.Substring(l_開始, l_長さ).ToCharArray();
                for (var l_文字の位置 = 0; l_文字の位置 < l_文字.Length; l_文字の位置++)
                {
                    if (l_乱数.NextDouble() < p_誤り率)
                    {
                        l_文字[l_文字の位置] = l_乱数.Next(10) == 0 ? 'N' : Consts.塩基文字[l_乱数.Next(4)];
                    }
                }

                var l_リード = new string(l_文字);
                l_リード群.Add(l_乱数.Next(2) == 0 ? l_リード : Get_逆相補(l_リード));
            }

            var l_全文 = string.Join(C_表区切り, l_リード群.SelectMany(static x => new[] { x, Get_逆相補(x) }));
            var l_調べる = new List<string>();
            for (var l_インデックス = 0; l_インデックス < 3_000; l_インデックス++)
            {
                var l_長さ = l_乱数.Next(p_最短, 90);
                var l_元 = l_インデックス % 3 == 0 ? l_ゲノム : l_リード群[l_乱数.Next(l_リード群.Count)];
                if (l_元.Length < l_長さ)
                {
                    continue;
                }

                var l_配列 = l_元.Substring(l_乱数.Next(0, l_元.Length - l_長さ + 1), l_長さ);
                if (!l_配列.Contains('N'))
                {
                    l_調べる.Add(l_インデックス % 2 == 0 ? l_配列 : Get_逆相補(l_配列));
                }
            }

            return (l_リード群, l_調べる, l_全文);
        }

        #endregion
    }
}
