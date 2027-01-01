using System.Collections.Concurrent;
using System.Security.Cryptography;

namespace Tsuzuri.Utilities
{
    /// <summary>
    /// この実行の間に求めたファイルの SHA-256 を、長さと更新の時刻と一緒に控える<br/>
    /// 数 GB の中間リードを、書いた直後や終わりに読み直さずに済ませるために使う
    /// </summary>
    internal static class ファイルのハッシュ控え
    {
        #region 定数

        /// <summary>
        /// 更新からこの時間が経っていないファイルは、読んで求めた値を控えない (同じ長さで直後に書き直されると、時刻の刻みが同じで見分けられないため)
        /// </summary>
        private static readonly TimeSpan C_控えるまでの時間 = TimeSpan.FromSeconds(2D);

        #endregion

        #region 内部変数

        /// <summary>
        /// パスごとの控え
        /// </summary>
        private static readonly ConcurrentDictionary<string, (string A_ハッシュ, long A_長さ, DateTime A_更新時刻)> _控え = new(OperatingSystem.IsWindows() ? StringComparer.OrdinalIgnoreCase : StringComparer.Ordinal);

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 閉じたファイルのハッシュを控える (ファイルが無ければ何もしない)
        /// </summary>
        /// <param name="p_パス">ファイル</param>
        /// <param name="p_ハッシュ">中身の SHA-256 値 (16 進)</param>
        public static void V_控える(string p_パス, string p_ハッシュ)
        {
            var l_情報 = new FileInfo(p_パス);
            if (l_情報.Exists)
            {
                _控え[l_情報.FullName] = (p_ハッシュ, l_情報.Length, l_情報.LastWriteTimeUtc);
            }
        }

        /// <summary>
        /// ファイルを読んでハッシュを求め、読む前に落ち着いていて、読む間に変わらなかったファイルなら控える
        /// </summary>
        /// <param name="p_パス">ファイル</param>
        /// <param name="p_読む">中身を読んで SHA-256 値 (16 進) を返す処理</param>
        /// <returns>求めた値</returns>
        public static string Get_読んで控えたハッシュ(string p_パス, Func<string> p_読む)
        {
            var l_情報 = new FileInfo(p_パス);
            var l_Is落ち着いている = l_情報.Exists && DateTime.UtcNow - l_情報.LastWriteTimeUtc > C_控えるまでの時間;
            var l_ハッシュ = p_読む();
            if (l_Is落ち着いている)
            {
                _控え[l_情報.FullName] = (l_ハッシュ, l_情報.Length, l_情報.LastWriteTimeUtc);
            }

            return l_ハッシュ;
        }

        /// <summary>
        /// 控えたハッシュを返す
        /// </summary>
        /// <param name="p_パス">ファイル</param>
        /// <returns>控えたときから長さと更新の時刻が変わっていなければその値、控えが無いか変わっていれば null</returns>
        public static string? Get_ハッシュ(string p_パス)
        {
            var l_情報 = new FileInfo(p_パス);
            return _控え.TryGetValue(l_情報.FullName, out var l_控え) && l_情報.Exists && l_情報.Length == l_控え.A_長さ && l_情報.LastWriteTimeUtc == l_控え.A_更新時刻 ? l_控え.A_ハッシュ : null;
        }

        /// <summary>
        /// 名前を変えたファイルの控えを、新しい名前へ移す
        /// </summary>
        /// <param name="p_元">前のパス</param>
        /// <param name="p_先">新しいパス</param>
        public static void V_移す(string p_元, string p_先)
        {
            V_消す(p_先);
            if (_控え.TryRemove(Path.GetFullPath(p_元), out var l_控え))
            {
                _控え[Path.GetFullPath(p_先)] = l_控え;
            }
        }

        /// <summary>
        /// 控えを消す
        /// </summary>
        /// <param name="p_パス">ファイル</param>
        public static void V_消す(string p_パス)
        {
            _ = _控え.TryRemove(Path.GetFullPath(p_パス), out _);
        }

        /// <summary>
        /// 書きながらハッシュを取り、閉じたときに控えるストリームで包む
        /// </summary>
        /// <param name="p_中身">ファイルに書くストリーム</param>
        /// <param name="p_パス">書き込み先</param>
        /// <returns>包んだストリーム</returns>
        public static Stream Get_控えるストリーム(Stream p_中身, string p_パス)
        {
            return new ハッシュを取る書込ストリーム(p_中身, x => V_控える(p_パス, x));
        }

        #endregion
    }
}
