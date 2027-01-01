using System.Security.Cryptography;
using Tsumugi.Cores.Pipeline;
using Tsumugi.IO;
using Tsumugi.Utilities;

namespace Tsumugi.Tests.Utility
{
    /// <summary>
    /// 書きながら取ったハッシュの控えの検証
    /// </summary>
    public sealed class ファイルのハッシュ控えTests : IDisposable
    {
        #region 内部変数

        /// <summary>
        /// 作業用ディレクトリ
        /// </summary>
        private readonly string _作業ディレクトリ = Path.Combine(Path.GetTempPath(), "tsumugi_file_hash_tests_" + Guid.NewGuid().ToString("N"));

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 検証用の作業ディレクトリを用意する
        /// </summary>
        public ファイルのハッシュ控えTests()
        {
            _ = Directory.CreateDirectory(this._作業ディレクトリ);
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// FASTQ を書くと、閉じたあとの中身を読んで求めた値と同じハッシュが控えに入る
        /// </summary>
        /// <param name="p_Is圧縮">gzip で書くか</param>
        [Theory]
        [InlineData(false)]
        [InlineData(true)]
        public void V_書きながら取った値は読んで求めた値と同じ(bool p_Is圧縮)
        {
            var l_パス = this.V_書く("reads.fq", p_Is圧縮);
            var l_読んだ値 = Convert.ToHexString(SHA256.HashData(File.ReadAllBytes(l_パス)));
            Assert.Equal(l_読んだ値, ファイルのハッシュ控え.Get_ハッシュ(l_パス));
            Assert.Equal(l_読んだ値, StageCheckpoint.Get_ハッシュ(l_パス));
        }

        /// <summary>
        /// 書いたあとに中身が変わったファイルは、控えを使わずに今の中身から求める
        /// </summary>
        [Fact]
        public void V_中身が変わったら控えを使わない()
        {
            var l_パス = this.V_書く("reads.fq", false);
            File.AppendAllText(l_パス, "x");
            Assert.Null(ファイルのハッシュ控え.Get_ハッシュ(l_パス));
            Assert.Equal(Convert.ToHexString(SHA256.HashData(File.ReadAllBytes(l_パス))), StageCheckpoint.Get_ハッシュ(l_パス));
        }

        /// <summary>
        /// 読んで求めた値は、更新されたばかりのファイルなら控えず、同じ長さと時刻で書き直されても今の中身から求める
        /// </summary>
        [Fact]
        public void V_更新されたばかりなら読んだ値を控えない()
        {
            var l_パス = Path.Combine(this._作業ディレクトリ, "small.txt");
            File.WriteAllText(l_パス, "AAAA");
            var l_更新時刻 = File.GetLastWriteTimeUtc(l_パス);
            var l_前 = StageCheckpoint.Get_ハッシュ(l_パス);
            File.WriteAllText(l_パス, "AAAT");
            File.SetLastWriteTimeUtc(l_パス, l_更新時刻);
            Assert.NotEqual(l_前, StageCheckpoint.Get_ハッシュ(l_パス));
        }

        /// <summary>
        /// 更新から時間の経ったファイルは、読んで求めた値を控える
        /// </summary>
        [Fact]
        public void V_更新から時間が経っていれば読んだ値を控える()
        {
            var l_パス = Path.Combine(this._作業ディレクトリ, "old.txt");
            File.WriteAllText(l_パス, "AAAA");
            File.SetLastWriteTimeUtc(l_パス, DateTime.UtcNow.AddMinutes(-1D));
            Assert.Equal(StageCheckpoint.Get_ハッシュ(l_パス), ファイルのハッシュ控え.Get_ハッシュ(l_パス));
        }

        /// <summary>
        /// 再開の照合は、長さと更新の時刻が同じで控えが使える形でも、中身の違いを見つける
        /// </summary>
        [Fact]
        public void V_再開の照合は控えを使わない()
        {
            var l_パス = this.V_書く("reads.fq", false);
            StageCheckpoint.V_保存("sig", l_パス, null);
            Assert.True(StageCheckpoint.Is再利用可能("sig", l_パス, null));
            var l_更新時刻 = File.GetLastWriteTimeUtc(l_パス);
            var l_中身 = File.ReadAllBytes(l_パス);
            l_中身[^3] ^= 1;
            File.WriteAllBytes(l_パス, l_中身);
            File.SetLastWriteTimeUtc(l_パス, l_更新時刻);
            Assert.NotNull(ファイルのハッシュ控え.Get_ハッシュ(l_パス));
            Assert.False(StageCheckpoint.Is再利用可能("sig", l_パス, null));
        }

        /// <summary>
        /// 名前を変えたファイルの控えは、新しい名前で引ける
        /// </summary>
        [Fact]
        public void V_名前を変えたら控えも移す()
        {
            var l_元 = this.V_書く("reads.fq.tmp", true);
            var l_先 = Path.Combine(this._作業ディレクトリ, "reads.fq.gz");
            var l_値 = ファイルのハッシュ控え.Get_ハッシュ(l_元);
            File.Move(l_元, l_先);
            ファイルのハッシュ控え.V_移す(l_元, l_先);
            Assert.NotNull(l_値);
            Assert.Equal(l_値, ファイルのハッシュ控え.Get_ハッシュ(l_先));
            Assert.Null(ファイルのハッシュ控え.Get_ハッシュ(l_元));
        }

        /// <summary>
        /// 作業ディレクトリを片付ける
        /// </summary>
        public void Dispose()
        {
            Directory.Delete(this._作業ディレクトリ, recursive: true);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// バッファより長い FASTQ を書く
        /// </summary>
        /// <param name="p_名前">ファイル名</param>
        /// <param name="p_Is圧縮">gzip で書くか</param>
        /// <returns>書いたファイルのパス</returns>
        private string V_書く(string p_名前, bool p_Is圧縮)
        {
            var l_パス = Path.Combine(this._作業ディレクトリ, p_名前);
            using var l_書き込み = new FastqWriter(l_パス, p_Is圧縮);
            for (var l_番号 = 0; l_番号 < 20_000; l_番号++)
            {
                l_書き込み.V_書き込み($"@r{l_番号}", "ACGTACGTACGTACGTACGTACGTACGTACGT", "IIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII");
            }

            return l_パス;
        }

        #endregion
    }
}
