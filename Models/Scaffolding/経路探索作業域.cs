namespace Tsumugi.Models.Scaffolding
{
    /// <summary>
    /// パック値で状態を持つ経路探索の作業領域を、スレッドごとに使い回して持つ
    /// </summary>
    internal sealed class 経路探索作業域
    {
        #region 定数

        /// <summary>
        /// 使い回さずに作り直す状態数 (節点と印だけなので、上限の 20 万でも 2 MB ほど)
        /// </summary>
        public const int C_作り直す状態数 = 262_144;

        /// <summary>
        /// 1 つの深さの状態を、使い回す広さの上限
        /// </summary>
        private const int C_使い回す層の広さ = 8_192;

        #endregion

        #region プロパティ

        /// <summary>
        /// 状態ごとの親と、親から伸ばした 1 塩基
        /// </summary>
        public List<(int A_親, byte A_塩基)> A_節点 { get; } = new(1_024);

        /// <summary>
        /// 次の深さの状態を、順鎖のパック値から引く (深さが進むたびに空ける)
        /// </summary>
        public Dictionary<(UInt128, UInt128), int> A_到達済み { get; } = new(1_024);

        /// <summary>
        /// 状態ごとの、別経路からも到達されたかの印
        /// </summary>
        public List<bool> A_多重到達 { get; } = new(1_024);

        /// <summary>
        /// 展開を待つ状態 (番号、継ぎ足した塩基数、順鎖・逆鎖のパック値)
        /// </summary>
        public Queue<(int A_番号, int A_深さ, UInt128 A_順上, UInt128 A_順下, UInt128 A_逆上, UInt128 A_逆下)> A_キュー { get; } = new();

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 次の探索に備えて空にする
        /// </summary>
        public void V_初期化()
        {
            this.A_節点.Clear();
            this.A_到達済み.Clear();
            this.A_多重到達.Clear();
            this.A_キュー.Clear();
            if (this.A_到達済み.EnsureCapacity(0) > C_使い回す層の広さ)
            {
                // 広い辞書は、深さごとに空けるのが高くつく
                this.A_到達済み.TrimExcess(1_024);
            }

            if (this.A_キュー.EnsureCapacity(0) > C_使い回す層の広さ)
            {
                this.A_キュー.TrimExcess(1_024);
            }
        }

        #endregion
    }
}
