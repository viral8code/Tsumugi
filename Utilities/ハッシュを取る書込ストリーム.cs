using System.Security.Cryptography;

namespace Tsuzuri.Utilities
{
    /// <summary>
    /// 頭から順に書いたバイトの SHA-256 を取りながら、中のストリームへ書く
    /// </summary>
    /// <param name="p_中身">包むストリーム</param>
    /// <param name="p_確定">中のストリームを閉じたあとに、SHA-256 値 (16 進) を渡す先</param>
    internal sealed class ハッシュを取る書込ストリーム(Stream p_中身, Action<string> p_確定) : Stream
    {
        #region 内部変数

        /// <summary>
        /// ここまでに書いた分のハッシュ
        /// </summary>
        private readonly IncrementalHash _ハッシュ = IncrementalHash.CreateHash(HashAlgorithmName.SHA256);

        /// <summary>
        /// ここまでに書いた量
        /// </summary>
        private long _位置;

        /// <summary>
        /// 書き込みに失敗したか (真なら、閉じてもハッシュを渡さない)
        /// </summary>
        private bool _Is失敗;

        /// <summary>
        /// 閉じたか
        /// </summary>
        private bool _Is確定済み;

        #endregion

        #region 継承メソッド

        /// <summary>
        /// (オーバーライド) 読み込み可能かを返す
        /// </summary>
        public override bool CanRead => false;

        /// <summary>
        /// (オーバーライド) 位置を移動できるかを返す
        /// </summary>
        public override bool CanSeek => false;

        /// <summary>
        /// (オーバーライド) 書き込み可能かを返す
        /// </summary>
        public override bool CanWrite => !this._Is確定済み;

        /// <summary>
        /// (オーバーライド) ここまでに書いた量を返す
        /// </summary>
        public override long Length => this._位置;

        /// <summary>
        /// (オーバーライド) 現在位置を返す
        /// </summary>
        public override long Position { get => this._位置; set => throw new NotSupportedException(); }

        /// <summary>
        /// (オーバーライド) 読み込みはできない
        /// </summary>
        /// <param name="p_バッファ"></param>
        /// <param name="p_開始"></param>
        /// <param name="p_長さ"></param>
        /// <returns></returns>
        public override int Read(byte[] p_バッファ, int p_開始, int p_長さ)
        {
            throw new NotSupportedException();
        }

        /// <summary>
        /// (オーバーライド) バッファを書き込む
        /// </summary>
        /// <param name="p_バッファ"></param>
        /// <param name="p_開始"></param>
        /// <param name="p_長さ"></param>
        public override void Write(byte[] p_バッファ, int p_開始, int p_長さ)
        {
            this.Write(p_バッファ.AsSpan(p_開始, p_長さ));
        }

        /// <summary>
        /// (オーバーライド) バッファを書き込む
        /// </summary>
        /// <param name="p_バッファ"></param>
        public override void Write(ReadOnlySpan<byte> p_バッファ)
        {
            try
            {
                p_中身.Write(p_バッファ);
            }
            catch
            {
                this._Is失敗 = true;
                throw;
            }

            this._ハッシュ.AppendData(p_バッファ);
            this._位置 += p_バッファ.Length;
        }

        /// <summary>
        /// (オーバーライド) 書き込み内容を確定する
        /// </summary>
        public override void Flush()
        {
            p_中身.Flush();
        }

        /// <summary>
        /// (オーバーライド) 位置の移動はできない
        /// </summary>
        /// <param name="p_位置"></param>
        /// <param name="p_起点"></param>
        /// <returns></returns>
        public override long Seek(long p_位置, SeekOrigin p_起点)
        {
            throw new NotSupportedException();
        }

        /// <summary>
        /// (オーバーライド) 長さの変更はできない
        /// </summary>
        /// <param name="p_長さ"></param>
        public override void SetLength(long p_長さ)
        {
            throw new NotSupportedException();
        }

        /// <summary>
        /// (オーバーライド) 中のストリームを閉じてから、ハッシュを渡す
        /// </summary>
        /// <param name="p_Is明示">Dispose から呼ばれたか</param>
        protected override void Dispose(bool p_Is明示)
        {
            if (p_Is明示 && !this._Is確定済み)
            {
                this._Is確定済み = true;
                using (this._ハッシュ)
                {
                    p_中身.Dispose();
                    if (!this._Is失敗)
                    {
                        p_確定(Convert.ToHexString(this._ハッシュ.GetHashAndReset()));
                    }
                }
            }

            base.Dispose(p_Is明示);
        }

        #endregion
    }
}
