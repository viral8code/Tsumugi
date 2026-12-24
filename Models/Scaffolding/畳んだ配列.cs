namespace Tsumugi.Models.Scaffolding
{
    /// <summary>
    /// 同じ塩基の連なりを 1 文字に畳んだ配列
    /// </summary>
    /// <param name="A_塩基">連なりごとの塩基の番号 (A・C・G・T は 0〜3、ほかは 4)</param>
    /// <param name="A_長さ">連なりごとの長さ</param>
    internal readonly record struct 畳んだ配列(byte[] A_塩基, int[] A_長さ);
}
