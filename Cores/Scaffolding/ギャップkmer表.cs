using Tsumugi.Utilities;

namespace Tsumugi.Cores.Scaffolding
{
    /// <summary>
    /// k-mer から番号を引く開番地の表 (まとめて引くと、メモリの読み待ちを重ねられる)
    /// </summary>
    /// <typeparam name="T">詰めた k-mer の型 (ulong か UInt128)</typeparam>
    internal sealed class ギャップkmer表<T> where T : unmanaged, IEquatable<T>
    {
        #region 定数

        /// <summary>
        /// 初めの枠の数 (2 のべき乗)
        /// </summary>
        private const int C_初めの枠の数 = 1_024;

        /// <summary>
        /// 1 度にまとめて引く数の上限
        /// </summary>
        public const int C_まとめて引く数 = 64;

        #endregion

        #region 内部変数

        /// <summary>
        /// 枠 (値が 0 なら空き、正は番号 + 1、負はそのまま)
        /// </summary>
        private (T A_鍵, int A_値)[] _枠 = new (T A_鍵, int A_値)[C_初めの枠の数];

        #endregion

        #region プロパティ

        /// <summary>
        /// 入れた鍵の数
        /// </summary>
        public int A_鍵の数 { get; private set; }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 鍵の値を返す
        /// </summary>
        /// <param name="p_鍵">鍵</param>
        /// <param name="p_値">値</param>
        /// <returns>入っていれば真</returns>
        public bool Is登録済み(T p_鍵, out int p_値)
        {
            var l_中の値 = this._枠[this.Get_枠の番号(p_鍵)].A_値;
            p_値 = l_中の値 > 0 ? l_中の値 - 1 : l_中の値;
            return l_中の値 != 0;
        }

        /// <summary>
        /// 鍵に値を入れる (もうあれば置き換える)
        /// </summary>
        /// <param name="p_鍵">鍵</param>
        /// <param name="p_値">値</param>
        public void V_入れる(T p_鍵, int p_値)
        {
            var l_番号 = this.Get_枠の番号(p_鍵);
            if (this._枠[l_番号].A_値 == 0)
            {
                if ((this.A_鍵の数 + 1) * 10L > this._枠.Length * 7L)
                {
                    this.V_広げる();
                    l_番号 = this.Get_枠の番号(p_鍵);
                }

                this.A_鍵の数++;
            }

            this._枠[l_番号] = (p_鍵, p_値 >= 0 ? p_値 + 1 : p_値);
        }

        /// <summary>
        /// 鍵をまとめて引く (初めの枠を先に全部読み、待ちを重ねてから答えを決める)
        /// </summary>
        /// <param name="p_鍵群">引く鍵 (C_まとめて引く数 以下)</param>
        /// <param name="p_値群">値の書き込み先</param>
        /// <param name="p_Is登録済み群">入っているかの書き込み先</param>
        public void V_引く(ReadOnlySpan<T> p_鍵群, Span<int> p_値群, Span<bool> p_Is登録済み群)
        {
            Span<(T A_鍵, int A_値)> l_初めの枠群 = stackalloc (T A_鍵, int A_値)[C_まとめて引く数];
            for (var l_番号 = 0; l_番号 < p_鍵群.Length; l_番号++)
            {
                l_初めの枠群[l_番号] = this._枠[this.Get_初めの番号(p_鍵群[l_番号])];
            }

            for (var l_番号 = 0; l_番号 < p_鍵群.Length; l_番号++)
            {
                var (l_鍵, l_中の値) = l_初めの枠群[l_番号];
                if (l_中の値 != 0 && !l_鍵.Equals(p_鍵群[l_番号]))
                {
                    p_Is登録済み群[l_番号] = this.Is登録済み(p_鍵群[l_番号], out p_値群[l_番号]);
                    continue;
                }

                p_値群[l_番号] = l_中の値 > 0 ? l_中の値 - 1 : l_中の値;
                p_Is登録済み群[l_番号] = l_中の値 != 0;
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 鍵のハッシュから、初めに見る枠の番号を決める
        /// </summary>
        /// <param name="p_鍵">鍵</param>
        /// <returns>枠の番号</returns>
        private int Get_初めの番号(T p_鍵)
        {
            var l_ハッシュ = p_鍵 is UInt128 l_長い鍵 ? ブルームフィルタ.Get_ハッシュ(l_長い鍵) : ブルームフィルタ.Get_混合((ulong)(object)p_鍵);
            return (int)(l_ハッシュ & (ulong)(this._枠.Length - 1));
        }

        /// <summary>
        /// 鍵のある枠か、入れるなら使う空きの枠の番号
        /// </summary>
        /// <param name="p_鍵">鍵</param>
        /// <returns>枠の番号</returns>
        private int Get_枠の番号(T p_鍵)
        {
            var l_番号 = this.Get_初めの番号(p_鍵);
            while (this._枠[l_番号].A_値 != 0 && !this._枠[l_番号].A_鍵.Equals(p_鍵))
            {
                l_番号 = (l_番号 + 1) & (this._枠.Length - 1);
            }

            return l_番号;
        }

        /// <summary>
        /// 枠を倍にして入れ直す
        /// </summary>
        private void V_広げる()
        {
            var l_前の枠 = this._枠;
            this._枠 = new (T A_鍵, int A_値)[l_前の枠.Length * 2];
            foreach (var l_項目 in l_前の枠)
            {
                if (l_項目.A_値 != 0)
                {
                    this._枠[this.Get_枠の番号(l_項目.A_鍵)] = l_項目;
                }
            }
        }

        #endregion
    }
}
