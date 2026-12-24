namespace Tsumugi.Models.Scaffolding
{
    /// <summary>
    /// 残った N の列を、連なりを畳んだ k-mer の道で埋めた結果の統計 (CompressedPathGapFiller)、数はどれも N の列の数
    /// </summary>
    /// <param name="A_対象数">両側の片が十分に長い N の列の数</param>
    /// <param name="A_埋めた数">道で埋めた数</param>
    /// <param name="A_道が無い数">どの k と条件でも道が 1 本に決まらなかった数</param>
    /// <param name="A_分かれで見送った数">道の途中に強い分かれがあって見送った数</param>
    internal readonly record struct 畳んだ道で埋めた統計(int A_対象数, int A_埋めた数, int A_道が無い数, int A_分かれで見送った数);
}
