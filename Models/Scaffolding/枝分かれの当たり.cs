namespace Tsumugi.Models.Scaffolding
{
    /// <summary>
    /// 枝分かれの周りの k-mer が、どの枝分かれのどこにあるか
    /// </summary>
    /// <param name="A_枝分かれ">枝分かれの番号</param>
    /// <param name="A_Is枝">枝の配列の上にあれば真、途中を共有される配列の上にあれば偽</param>
    /// <param name="A_位置">k-mer の左端の位置 (向きつきの配列の上)</param>
    /// <param name="A_Is逆">k-mer がその向きの逆鎖なら真</param>
    internal readonly record struct 枝分かれの当たり(int A_枝分かれ, bool A_Is枝, int A_位置, bool A_Is逆);
}
