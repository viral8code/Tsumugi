using System.Buffers;
using System.Runtime.CompilerServices;

namespace Tsumugi.Utilities
{
    /// <summary>
    /// 詰めた k-mer の鍵だけを持つ開番地の集合 (枠は使い回すので、使い終えたら Dispose で返す)
    /// </summary>
    /// <typeparam name="T">詰めた k-mer の型 (ulong か UInt128)</typeparam>
    internal sealed class 詰めたkmerの集合<T> : IDisposable where T : unmanaged, IEquatable<T>
    {
        #region 定数

        /// <summary>
        /// 初めの枠の数 (2 のべき乗)
        /// </summary>
        private const int C_初めの枠の数 = 4_096;

        #endregion

        #region 内部変数

        /// <summary>
        /// 枠 (0 は空き。借りた配列なので、使うのは先頭の枠の数だけ)
        /// </summary>
        private T[] _枠;

        /// <summary>
        /// 枠の番号に使う桁 (枠の数 - 1)
        /// </summary>
        private int _マスク = C_初めの枠の数 - 1;

        /// <summary>
        /// 0 と書く k-mer (A だけの並び) が入っているか
        /// </summary>
        private bool _Hasゼロ;

        /// <summary>
        /// 0 のほかに入れた鍵の数
        /// </summary>
        private int _鍵の数;

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 空の集合を作る
        /// </summary>
        public 詰めたkmerの集合()
        {
            this._枠 = Get_空の枠(C_初めの枠の数);
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 鍵を入れる (もうあれば何もしない)
        /// </summary>
        /// <param name="p_鍵">鍵</param>
        public void V_追加(T p_鍵)
        {
            if (p_鍵.Equals(default))
            {
                this._Hasゼロ = true;
                return;
            }

            var l_番号 = this.Get_枠の番号(p_鍵);
            if (!this._枠[l_番号].Equals(default))
            {
                return;
            }

            this._枠[l_番号] = p_鍵;
            if (++this._鍵の数 * 10L > (this._マスク + 1L) * 6L)
            {
                this.V_広げる();
            }
        }

        /// <summary>
        /// 鍵が入っているか
        /// </summary>
        /// <param name="p_鍵">鍵</param>
        /// <returns>入っていれば true</returns>
        public bool Has鍵(T p_鍵)
        {
            return p_鍵.Equals(default) ? this._Hasゼロ : !this._枠[this.Get_枠の番号(p_鍵)].Equals(default);
        }

        /// <summary>
        /// 枠を返す (このあとは使えない)
        /// </summary>
        public void Dispose()
        {
            var l_枠 = this._枠;
            this._枠 = [];
            if (l_枠.Length > 0)
            {
                ArrayPool<T>.Shared.Return(l_枠);
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 空の枠を借りる
        /// </summary>
        /// <param name="p_数">枠の数</param>
        /// <returns>先頭の枠の数ぶんが 0 の配列</returns>
        private static T[] Get_空の枠(int p_数)
        {
            var l_枠 = ArrayPool<T>.Shared.Rent(p_数);
            l_枠.AsSpan(0, p_数).Clear();
            return l_枠;
        }

        /// <summary>
        /// 鍵のある枠か、入れるなら使う空きの枠の番号
        /// </summary>
        /// <param name="p_鍵">鍵 (0 以外)</param>
        /// <returns>枠の番号</returns>
        [MethodImpl(MethodImplOptions.AggressiveInlining)]
        private int Get_枠の番号(T p_鍵)
        {
            var l_ハッシュ = typeof(T) == typeof(ulong) ? ブルームフィルタ.Get_混合(Unsafe.As<T, ulong>(ref p_鍵)) : ブルームフィルタ.Get_ハッシュ(Unsafe.As<T, UInt128>(ref p_鍵));
            var l_番号 = (int)l_ハッシュ & this._マスク;
            while (!this._枠[l_番号].Equals(default) && !this._枠[l_番号].Equals(p_鍵))
            {
                l_番号 = (l_番号 + 1) & this._マスク;
            }

            return l_番号;
        }

        /// <summary>
        /// 枠を倍にして入れ直す
        /// </summary>
        private void V_広げる()
        {
            var l_前の枠 = this._枠;
            var l_前の数 = this._マスク + 1;
            this._枠 = Get_空の枠(checked(l_前の数 * 2));
            this._マスク = (l_前の数 * 2) - 1;
            foreach (var l_鍵 in l_前の枠.AsSpan(0, l_前の数))
            {
                if (!l_鍵.Equals(default))
                {
                    this._枠[this.Get_枠の番号(l_鍵)] = l_鍵;
                }
            }

            ArrayPool<T>.Shared.Return(l_前の枠);
        }

        #endregion
    }
}
