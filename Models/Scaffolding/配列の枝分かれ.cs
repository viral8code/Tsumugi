namespace Tsumugi.Models.Scaffolding
{
    /// <summary>
    /// 別の配列 (枝) の先頭が、ある配列の途中と共有してから分かれる所<br/>
    /// 向きは、枝の先頭が順向きに読める向きでそろえる
    /// </summary>
    /// <param name="A_配列">途中を共有される配列の、向きつきの番号 (配列の番号 × 2 + 逆向きなら 1)</param>
    /// <param name="A_始め">共有が始まる位置</param>
    /// <param name="A_共有長">共有の長さ</param>
    /// <param name="A_枝">枝の配列の、向きつきの番号</param>
    internal sealed record 配列の枝分かれ(int A_配列, int A_始め, int A_共有長, int A_枝)
    {
        #region プロパティ

        /// <summary>
        /// 分かれる位置 (共有の次の塩基の位置)
        /// </summary>
        public int A_分かれ目 => this.A_始め + this.A_共有長;

        #endregion
    }
}
