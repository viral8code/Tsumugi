using System.Runtime.InteropServices;

namespace Tsumugi.Utilities
{
    /// <summary>
    /// 40 bit の位置を 5 バイトで持つ値
    /// </summary>
    [StructLayout(LayoutKind.Sequential, Pack = 1)]
    internal readonly struct 詰めた位置
    {
        #region 定数

        /// <summary>
        /// 1 つの値が使うバイト数
        /// </summary>
        public const int C_バイト数 = 5;

        #endregion

        #region 内部変数

        /// <summary>
        /// 下位 32 bit
        /// </summary>
        private readonly uint _下位;

        /// <summary>
        /// 上位 8 bit
        /// </summary>
        private readonly byte _上位;

        #endregion

        #region プロパティ

        /// <summary>
        /// 位置
        /// </summary>
        public long A_値 => ((long)this._上位 << 32) | this._下位;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 位置を詰める
        /// </summary>
        /// <param name="p_値">0 以上 2 の 40 乗未満の位置</param>
        public 詰めた位置(long p_値)
        {
            this._下位 = (uint)p_値;
            this._上位 = (byte)(p_値 >> 32);
        }

        #endregion
    }
}
