using Tsumugi.Models.Foundation;

namespace Tsumugi.Commons
{
    /// <summary>
    /// -maxmem を指定しない実行で GC のヒープに上限を掛け、使い終わったメモリを早めに回収させる<br/>
    /// GC のたびに生きている量を見て、足りなくなる前に上限を引き上げる。下げることはない
    /// </summary>
    internal static class HeapLimitKeeper
    {
        #region 定数

        /// <summary>
        /// 始めの上限の下限 (バイト)
        /// </summary>
        internal const long C_始めの上限の下限 = 5L * C_1GiB;

        /// <summary>
        /// 始めの上限のうち、リードの量に依らない分 (バイト)
        /// </summary>
        internal const long C_始めの上限の土台 = C_1GiB;

        /// <summary>
        /// 始めの上限で、使うリード 1 塩基あたりに見込む量 (バイト)
        /// </summary>
        internal const double C_塩基あたりの量 = 3.4;

        /// <summary>
        /// 生きている量が上限のこの割合を超えたら引き上げる
        /// </summary>
        internal const double C_引き上げる割合 = 0.75;

        /// <summary>
        /// 引き上げ先を、生きている量の何倍にするか
        /// </summary>
        internal const double C_引き上げの倍率 = 1.6;

        /// <summary>
        /// 引き上げ先で、生きている量の上に少なくとも残す余裕 (バイト)
        /// </summary>
        internal const long C_引き上げの余裕 = 2L * C_1GiB;

        /// <summary>
        /// 1 GiB のバイト数
        /// </summary>
        private const long C_1GiB = 1_024L * 1_024L * 1_024L;

        /// <summary>
        /// 生きているものを全部たどる GC の世代
        /// </summary>
        private const int C_全体を見る世代 = 2;

        #endregion

        #region 内部変数

        /// <summary>
        /// 上限の読み書きを 1 つずつにする鍵
        /// </summary>
        private static readonly Lock _鍵 = new();

        /// <summary>
        /// 今の上限 (バイト)。見張っていないときは null
        /// </summary>
        private static long? _上限;

        /// <summary>
        /// 上限を掛ける前に GC が使えたメモリ (バイト)
        /// </summary>
        private static long _既定の上限;

        #endregion

        #region プロパティ

        /// <summary>
        /// 自動で掛けている上限 (バイト)。掛けていないときは null
        /// </summary>
        public static long? A_上限
        {
            get
            {
                lock (_鍵)
                {
                    return _上限;
                }
            }
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 始めの上限を求める
        /// </summary>
        /// <param name="p_総塩基数">間引いたあとに使うリードの総塩基数。分からないときは null</param>
        /// <param name="p_既定の上限">上限を掛けないときに GC が使えるメモリ (バイト)</param>
        /// <returns>上限 (バイト)。掛けないときは null</returns>
        public static long? Get_始めの上限(long? p_総塩基数, long p_既定の上限)
        {
            if (p_総塩基数 is not > 0L)
            {
                return null;
            }

            var l_上限 = Math.Max(C_始めの上限の下限, C_始めの上限の土台 + (long)(p_総塩基数.Value * C_塩基あたりの量));
            return l_上限 < p_既定の上限 ? l_上限 : null;
        }

        /// <summary>
        /// 生きている量から、次の上限を求める
        /// </summary>
        /// <param name="p_生きている量">GC のあとに残った量 (バイト)</param>
        /// <param name="p_上限">今の上限 (バイト)</param>
        /// <param name="p_既定の上限">上限を掛けないときに GC が使えるメモリ (バイト)</param>
        /// <returns>次の上限 (バイト)。引き上げないときは今の上限のまま</returns>
        public static long Get_次の上限(long p_生きている量, long p_上限, long p_既定の上限)
        {
            if (p_生きている量 <= p_上限 * C_引き上げる割合)
            {
                return p_上限;
            }

            var l_次 = Math.Max((long)(p_生きている量 * C_引き上げの倍率), p_生きている量 + C_引き上げの余裕);
            return Math.Max(p_上限, Math.Min(l_次, p_既定の上限));
        }

        /// <summary>
        /// 使うリードの量から決めた上限を掛け、見張りを始める
        /// </summary>
        /// <param name="p_総塩基数">間引いたあとに使うリードの総塩基数。分からないときは null で、何もしない</param>
        public static void V_開始(long? p_総塩基数)
        {
            if (Get_始めの上限(p_総塩基数, GC.GetGCMemoryInfo().TotalAvailableMemoryBytes) is { } l_始め)
            {
                V_開始_上限から(l_始め);
            }
        }

        /// <summary>
        /// 決めた上限を掛け、見張りを始める
        /// </summary>
        /// <param name="p_始めの上限">始めの上限 (バイト)</param>
        internal static void V_開始_上限から(long p_始めの上限)
        {
            lock (_鍵)
            {
                if (_上限 is not null)
                {
                    return;
                }

                GC.Collect();
                var l_情報 = GC.GetGCMemoryInfo();
                _既定の上限 = l_情報.TotalAvailableMemoryBytes;
                var l_上限 = Get_次の上限(Get_生きている量(l_情報), p_始めの上限, _既定の上限);
                if (l_上限 >= _既定の上限 || !Util.Is成功_適用_ヒープ上限(l_上限))
                {
                    return;
                }

                _上限 = l_上限;
                Logger.V_出力(メッセージID.自動のメモリ上限を掛けた, Util.Get_表示用メモリサイズ(l_上限));
            }

            GCの合図.V_仕掛ける();
        }

        /// <summary>
        /// 見張りをやめ、掛けていた上限を既定に戻す
        /// </summary>
        public static void V_終了()
        {
            lock (_鍵)
            {
                if (_上限 is null)
                {
                    return;
                }

                _上限 = null;
                _ = Is成功_書き換え(_既定の上限);
            }
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// GC のあとに残った量から、中の空きを除く
        /// </summary>
        /// <param name="p_情報">GC の記録</param>
        /// <returns>生きている量 (バイト)</returns>
        private static long Get_生きている量(GCMemoryInfo p_情報)
        {
            return p_情報.HeapSizeBytes - p_情報.FragmentedBytes;
        }

        /// <summary>
        /// 上限を書き換える (GC は起こさない)
        /// </summary>
        /// <param name="p_上限">上限 (バイト)</param>
        /// <returns>書き換えられたら真</returns>
        private static bool Is成功_書き換え(long p_上限)
        {
            try
            {
                AppContext.SetData(Consts.GCヒープ上限の設定名, (ulong)p_上限);
                GC.RefreshMemoryLimit();
                return true;
            }
            catch (InvalidOperationException)
            {
                return false;
            }
        }

        /// <summary>
        /// 直前の GC の記録を見て、要れば上限を引き上げる
        /// </summary>
        /// <returns>見張りを続けるなら真</returns>
        private static bool Is続ける_見直し()
        {
            lock (_鍵)
            {
                if (_上限 is not { } l_上限)
                {
                    return false;
                }

                var l_情報 = GC.GetGCMemoryInfo(GCKind.Any);
                if (l_情報.Generation < C_全体を見る世代)
                {
                    return true;
                }

                var l_次 = Get_次の上限(Get_生きている量(l_情報), l_上限, _既定の上限);
                if (l_次 == l_上限 || !Is成功_書き換え(l_次))
                {
                    return true;
                }

                _上限 = l_次 < _既定の上限 ? l_次 : null;
                Logger.V_出力(_上限 is null ? メッセージID.自動のメモリ上限をやめた : メッセージID.自動のメモリ上限を引き上げた, Util.Get_表示用メモリサイズ(l_次));
                return _上限 is not null;
            }
        }

        #endregion

        #region 内部クラス

        /// <summary>
        /// どこからも参照しないことで GC のたびに後始末が呼ばれるのを使い、GC が終わったことを知る
        /// </summary>
        private sealed class GCの合図
        {
            /// <summary>
            /// 次の GC の合図を仕掛ける
            /// </summary>
            public static void V_仕掛ける()
            {
                _ = new GCの合図();
            }

            /// <summary>
            /// GC のあとに呼ばれ、上限を見直して次の合図を仕掛ける
            /// </summary>
            ~GCの合図()
            {
                if (!Environment.HasShutdownStarted && Is続ける_見直し())
                {
                    V_仕掛ける();
                }
            }
        }

        #endregion
    }
}
