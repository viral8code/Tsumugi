using System.Runtime.InteropServices;

namespace Tsumugi.Models.Preprocessing
{
    /// <summary>
    /// 束の表の 1 枠 (詰めて並べ、1 枠が 2 つのキャッシュの行にまたがることを減らす)
    /// </summary>
    /// <typeparam name="T">k-mer の鍵</typeparam>
    [StructLayout(LayoutKind.Sequential, Pack = 4)]
    internal struct 束の表の枠<T>
        where T : unmanaged
    {
        /// <summary>
        /// 鍵
        /// </summary>
        public T A_鍵;

        /// <summary>
        /// 出現回数、0 は空き
        /// </summary>
        public uint A_回数;
    }
}
