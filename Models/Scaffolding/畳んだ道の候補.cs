namespace Tsuzuri.Models.Scaffolding
{
    /// <summary>
    /// 1 つの N の列を埋める候補 (CompressedPathGapFiller・RunMeetingGapFiller)<br/>
    /// 左の片の先頭 A_頭の長さ と右の片の末尾 A_尾の長さ を残し、間を A_中 に置き換える
    /// </summary>
    /// <param name="A_k長">道を見つけた k (RunMeetingGapFiller では連なりの長さ)</param>
    /// <param name="A_頭の長さ">左の片の先頭から残す長さ</param>
    /// <param name="A_中">間に置く配列</param>
    /// <param name="A_尾の長さ">右の片の末尾から残す長さ</param>
    /// <param name="A_全体">残した左の片・A_中・残した右の片を繋いだ配列</param>
    internal readonly record struct 畳んだ道の候補(int A_k長, int A_頭の長さ, string A_中, int A_尾の長さ, string A_全体);
}
