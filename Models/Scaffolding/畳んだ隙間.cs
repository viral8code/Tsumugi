namespace Tsumugi.Models.Scaffolding
{
    /// <summary>
    /// 連なりを畳んだ k-mer の道で埋める対象の N の列と両側の片
    /// </summary>
    /// <param name="A_配列番号">配列の番号</param>
    /// <param name="A_列番号">配列の中の N の列の番号 (0 始まり)</param>
    /// <param name="A_始め">N の列の始め</param>
    /// <param name="A_終わり">N の列の終わり (含まない)</param>
    /// <param name="A_左の片">N の列の手前の配列</param>
    /// <param name="A_右の片">N の列の後ろの配列</param>
    internal readonly record struct 畳んだ隙間(int A_配列番号, int A_列番号, int A_始め, int A_終わり, string A_左の片, string A_右の片);
}
