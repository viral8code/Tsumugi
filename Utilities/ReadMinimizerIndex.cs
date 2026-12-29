using System.Buffers;
using System.Collections.Concurrent;
using System.Numerics;
using System.Runtime.InteropServices;
using Tsumugi.Commons;

namespace Tsumugi.Utilities
{
    /// <summary>
    /// リードを minimizer で引けるようにした索引 (長い配列がリードかその逆相補に出てくるかを答える)
    /// </summary>
    internal sealed class ReadMinimizerIndex
    {
        #region 定数

        /// <summary>
        /// 項目 結果の長さは 配列の長さ   窓長   1 でなければならない
        /// </summary>
        private const string C_項目_結果の長さは_配列の長さ___窓長___1_でなければならない = "結果の長さは 配列の長さ - 窓長 + 1 でなければならない";

        /// <summary>
        /// minimizer にする k-mer の長さ
        /// </summary>
        public const int C_種長 = 15;

        /// <summary>
        /// minimizer を選ぶ窓に並ぶ k-mer の数
        /// </summary>
        public const int C_窓の種数 = 27;

        /// <summary>
        /// 問い合わせられる配列の最短の長さ (これより短いと、どの minimizer も丸ごと含むとは限らない)
        /// </summary>
        public const int C_最短の問い合わせ長 = C_種長 + C_窓の種数 - 1;

        /// <summary>
        /// 短い問い合わせ用の索引の窓の種数 (既定より小さく、最短の問い合わせ長を短くする)
        /// </summary>
        public const int C_短い問い合わせ用の窓の種数 = 17;

        /// <summary>
        /// 短い問い合わせ用の索引に問い合わせられる配列の最短の長さ
        /// </summary>
        public const int C_短い問い合わせの最短長 = C_種長 + C_短い問い合わせ用の窓の種数 - 1;

        /// <summary>
        /// 配列をファイルとやり取りするときに、一度に渡す要素数
        /// </summary>
        private const int C_一度に渡す要素数 = 1 << 20;

        /// <summary>
        /// 1 語に詰める文字数
        /// </summary>
        private const int C_語あたりの文字数 = 32;

        /// <summary>
        /// 2 bit の値の順の塩基
        /// </summary>
        private const string C_塩基の並び = "ACGT";

        /// <summary>
        /// minimizer を並列に集めるときの 1 束の区間数
        /// </summary>
        private const int C_区間の束の大きさ = 4_096;

        /// <summary>
        /// 一度に詰める区間の数
        /// </summary>
        private const int C_詰める束の大きさ = 8_192;

        /// <summary>
        /// 詰める先の最初の語数 (足りなければ倍に広げる)
        /// </summary>
        private const int C_語の初期数 = 1 << 20;

        /// <summary>
        /// 並べるときに振り分ける種の上位ビットの数
        /// </summary>
        private const int C_振り分けのビット数 = 10;

        /// <summary>
        /// 並べるときの振り分け先の数
        /// </summary>
        internal const int C_振り分け先の数 = 1 << C_振り分けのビット数;

        /// <summary>
        /// 種の値から振り分け先を得るシフト量
        /// </summary>
        private const int C_振り分けのシフト = (2 * C_種長) - C_振り分けのビット数;

        /// <summary>
        /// 種の値のマスク
        /// </summary>
        private const ulong C_種のマスク = (1UL << (2 * C_種長)) - 1UL;

        /// <summary>
        /// 数える問い合わせで、最初の窓の種の束がこの項目数を超えたら、問い合わせの中でいちばん小さい束の窓に替える
        /// </summary>
        internal const int C_窓を替える束の大きさ = 4_096;

        /// <summary>
        /// 束の項目の数がこれを超えれば、続く配列の順に並べた束 (並べた束) を初めて引くときに作り、二分探索で引く
        /// </summary>
        internal const int C_並べる束の大きさ = 1_024;

        /// <summary>
        /// 出てくる場所を集めるときに、並べた束から引く束の項目の数の下限 (これを超えれば引く)<br/>
        /// 場所を集める問い合わせは束の種類が多いので、並べた束のメモリが増えすぎないよう、A だけが続くような特に大きい束に限る
        /// </summary>
        internal const int C_場所を集めるときに並べる束の大きさ = 16_384;

        #endregion

        #region 内部変数

        /// <summary>
        /// 2 bit で詰めたリード (A・C・G・T が続く区間ごと)
        /// </summary>
        private ulong[] _語;

        /// <summary>
        /// 区間の最後の文字の位置の印
        /// </summary>
        private ulong[] _末尾印;

        /// <summary>
        /// minimizer の正準値の種類 (昇順)
        /// </summary>
        private uint[] _種類;

        /// <summary>
        /// 種類ごとの束の先頭の項目の番号 (末尾に項目の総数)
        /// </summary>
        private int[] _束の先頭;

        /// <summary>
        /// minimizer の位置 (種の値の順の項目ごと、塩基数が 32 bit に収まるとき)
        /// </summary>
        private uint[]? _位置32;

        /// <summary>
        /// minimizer の位置 (種の値の順の項目ごと、塩基数が 32 bit に収まらないとき)
        /// </summary>
        private 詰めた位置[]? _位置40;

        /// <summary>
        /// 問い合わせに使える長さの区間を C_区間の束の大きさ 本ずつに分けた、束ごとの最初の区間の始まり
        /// </summary>
        private readonly long[] _束の始まり;

        /// <summary>
        /// 中の配列を書き出したファイル、書いていなければ null
        /// </summary>
        private string? _預けた先;

        /// <summary>
        /// 大きい束を続く配列の順に並べたもの (束の先頭の項目の番号ごと、引いた束だけ)
        /// </summary>
        private readonly ConcurrentDictionary<int, Lazy<並べた束>> _並べた束群 = new();

        /// <summary>
        /// 大きい束の、位置の順に並べた種の開始位置と、その項目の束の中での番号 (束の先頭の項目の番号ごと、場所を元の順に直した束だけ)
        /// </summary>
        private readonly ConcurrentDictionary<int, Lazy<(long[] A_場所群, int[] A_番号群)>> _項の番号群 = new();

        #endregion

        #region プロパティ

        /// <summary>
        /// 索引に入れた塩基数
        /// </summary>
        public long A_塩基数 { get; }

        /// <summary>
        /// minimizer を選ぶ窓に並ぶ k-mer の数
        /// </summary>
        public int A_窓の種数 { get; }

        /// <summary>
        /// 問い合わせられる配列の最短の長さ (これより短いと、どの minimizer も丸ごと含むとは限らない)
        /// </summary>
        public int A_最短の問い合わせ長 => C_種長 + this.A_窓の種数 - 1;

        /// <summary>
        /// 続く配列の順に並べて持っている束の数
        /// </summary>
        internal int A_並べた束の数 => this._並べた束群.Count;

        /// <summary>
        /// 出てくる場所を集めるときに、並べた束から引く束の項目の数の下限 (テストで変える)
        /// </summary>
        internal int A_場所を集めるときに並べる束の大きさ { get; set; } = C_場所を集めるときに並べる束の大きさ;

        /// <summary>
        /// 索引が使うおおよそのバイト数
        /// </summary>
        public long A_使用量 => (8L * (this._語.LongLength + this._末尾印.LongLength + this._束の始まり.LongLength)) + (4L * (this._種類.LongLength + this._束の先頭.LongLength + (this._位置32?.LongLength ?? 0L))) + (詰めた位置.C_バイト数 * (this._位置40?.LongLength ?? 0L));

        #endregion

        #region コンストラクタ

        /// <summary>
        /// 組み立てた中身で作る
        /// </summary>
        /// <param name="p_語">詰めたリード</param>
        /// <param name="p_末尾印">区間の末尾の印</param>
        /// <param name="p_種類">minimizer の正準値の種類 (昇順)</param>
        /// <param name="p_束の先頭">種類ごとの束の先頭の項目の番号 (末尾に総数)</param>
        /// <param name="p_位置32">minimizer の位置 (32 bit)</param>
        /// <param name="p_位置40">minimizer の位置 (40 bit)</param>
        /// <param name="p_塩基数">塩基数</param>
        /// <param name="p_窓の種数">minimizer を選ぶ窓に並ぶ k-mer の数</param>
        /// <param name="p_束の始まり">区間の束ごとの最初の区間の始まり</param>
        private ReadMinimizerIndex(ulong[] p_語, ulong[] p_末尾印, uint[] p_種類, int[] p_束の先頭, uint[]? p_位置32, 詰めた位置[]? p_位置40, long p_塩基数, int p_窓の種数, long[] p_束の始まり)
        {
            this._語 = p_語;
            this._末尾印 = p_末尾印;
            this._種類 = p_種類;
            this._束の先頭 = p_束の先頭;
            this._位置32 = p_位置32;
            this._位置40 = p_位置40;
            this.A_塩基数 = p_塩基数;
            this.A_窓の種数 = p_窓の種数;
            this._束の始まり = p_束の始まり;
        }

        #endregion

        #region 公開メソッド

        /// <summary>
        /// 配列群から索引を作る
        /// </summary>
        /// <param name="p_配列列">配列を先頭から返すもの (2 回呼ぶ)</param>
        /// <param name="p_窓の種数">minimizer を選ぶ窓に並ぶ k-mer の数 (17 以上、既定は 27)</param>
        /// <param name="p_32bitの上限">位置を 32 bit で持つ塩基数の上限 (超えれば 40 bit)</param>
        /// <returns>作った索引</returns>
        public static ReadMinimizerIndex V_構築(Func<IEnumerable<string>> p_配列列, int p_窓の種数 = C_窓の種数, long p_32bitの上限 = uint.MaxValue)
        {
            ArgumentOutOfRangeException.ThrowIfLessThan(p_窓の種数, C_短い問い合わせ用の窓の種数);
            var l_語 = new ulong[C_語の初期数];
            var l_末尾印 = new ulong[C_語の初期数];
            List<string> l_束 = new(C_詰める束の大きさ);
            var l_位置 = 0L;
            foreach (var l_配列 in p_配列列())
            {
                l_束.Add(l_配列);
                if (l_束.Count >= C_詰める束の大きさ)
                {
                    l_位置 = V_詰める_束(ref l_語, ref l_末尾印, l_束, l_位置);
                    l_束.Clear();
                }
            }

            var l_長さ = V_詰める_束(ref l_語, ref l_末尾印, l_束, l_位置);
            Array.Resize(ref l_語, (int)((l_長さ / C_語あたりの文字数) + 2L));
            Array.Resize(ref l_末尾印, (int)((l_長さ / 64L) + 2L));
            return V_組み立てる(l_語, l_末尾印, Get_束の始まり(l_末尾印, l_長さ), l_長さ, p_窓の種数, p_32bitの上限);
        }

        /// <summary>
        /// 大きい配列をファイルに書いて手放す (書くのは初めの 1 回だけ)<br/>
        /// V_戻す を呼ぶまで問い合わせてはならない。問い合わせれば例外になる
        /// </summary>
        /// <param name="p_パス">書き出すファイル</param>
        /// <returns>手放したら true、書けなければ配列を持ったまま false</returns>
        public bool Is成功_預ける(string p_パス)
        {
            if (this._預けた先 is null)
            {
                try
                {
                    using var l_先 = new FileStream(p_パス, FileMode.Create, FileAccess.Write);
                    V_書く(l_先, this._語);
                    V_書く(l_先, this._末尾印);
                    V_書く(l_先, this._種類);
                    V_書く(l_先, this._束の先頭);
                    V_書く(l_先, this._位置32 ?? []);
                    V_書く(l_先, this._位置40 ?? []);
                }
                catch (Exception l_例外) when (l_例外 is IOException or UnauthorizedAccessException)
                {
                    V_消す_ファイル(p_パス);
                    return false;
                }

                this._預けた先 = p_パス;
            }

            this._語 = null!;
            this._末尾印 = null!;
            this._種類 = null!;
            this._束の先頭 = null!;
            this._位置32 = null;
            this._位置40 = null;
            this._並べた束群.Clear();
            this._項の番号群.Clear();
            return true;
        }

        /// <summary>
        /// 預けた配列を読み戻す (預けていなければ何もしない)
        /// </summary>
        public void V_戻す()
        {
            if (this._語 is not null || this._預けた先 is null)
            {
                return;
            }

            // GC は使い終わった領域を抱えたまま上限に達することがあり、そのままでは大きい配列の場所が取れない。先に OS へ返させる
            GC.Collect(GC.MaxGeneration, GCCollectionMode.Aggressive, blocking: true, compacting: true);
            using var l_元 = new FileStream(this._預けた先, FileMode.Open, FileAccess.Read);
            var l_語 = Get_読んだ配列<ulong>(l_元);
            this._末尾印 = Get_読んだ配列<ulong>(l_元);
            this._種類 = Get_読んだ配列<uint>(l_元);
            this._束の先頭 = Get_読んだ配列<int>(l_元);
            var l_位置32 = Get_読んだ配列<uint>(l_元);
            var l_位置40 = Get_読んだ配列<詰めた位置>(l_元);
            this._位置32 = l_位置40.Length > 0 ? null : l_位置32;
            this._位置40 = l_位置40.Length > 0 ? l_位置40 : null;
            this._語 = l_語;
        }

        /// <summary>
        /// 書き出したファイルを消す (索引を捨てるときに呼ぶ)
        /// </summary>
        public void V_消す_預けた分()
        {
            if (this._預けた先 is { } l_パス)
            {
                V_消す_ファイル(l_パス);
                this._預けた先 = null;
            }
        }

        /// <summary>
        /// 配列がリードかその逆相補に 1 回以上出てくるか
        /// </summary>
        /// <param name="p_配列">調べる配列 (最短の問い合わせ長以上、A・C・G・T だけ)</param>
        /// <returns>出てくれば true</returns>
        public bool Has出現(ReadOnlySpan<char> p_配列)
        {
            return this.Get_出現数(p_配列, 1) > 0;
        }

        /// <summary>
        /// 長さ p_窓長 の全ての窓について、Has 出現 と同じ答えを一度に求める (配列全体の 15-mer を一度だけ計算する)
        /// </summary>
        /// <param name="p_配列">調べる配列 (A・C・G・T 以外を含みうる)</param>
        /// <param name="p_窓長">窓の長さ (最短の問い合わせ長以上)</param>
        /// <param name="p_結果">窓の開始位置ごとの答え (長さは 配列の長さ - 窓長 + 1)</param>
        public void V_判定_出現_全窓(ReadOnlySpan<char> p_配列, int p_窓長, Span<bool> p_結果)
        {
            if (p_窓長 < this.A_最短の問い合わせ長)
            {
                throw new ArgumentException($"窓は {this.A_最短の問い合わせ長} 塩基以上が要る", nameof(p_窓長));
            }

            var l_窓数 = p_配列.Length - p_窓長 + 1;
            if (p_結果.Length != l_窓数)
            {
                throw new ArgumentException(C_項目_結果の長さは_配列の長さ___窓長___1_でなければならない, nameof(p_結果));
            }

            if (l_窓数 <= 0)
            {
                return;
            }

            var l_種数 = p_配列.Length - C_種長 + 1;
            var l_正準値 = new uint[l_種数];
            var l_ハッシュ = new ulong[l_種数];
            var l_順 = 0UL;
            var l_逆 = 0UL;
            var l_連続 = 0;
            for (var l_配列の位置 = 0; l_配列の位置 < p_配列.Length; l_配列の位置++)
            {
                var l_文字 = Get_2bit値(p_配列[l_配列の位置]);
                if (l_文字 < 0)
                {
                    l_連続 = 0;
                    l_順 = 0UL;
                    l_逆 = 0UL;
                    continue;
                }

                l_順 = ((l_順 << 2) | (uint)l_文字) & C_種のマスク;
                l_逆 = (l_逆 >> 2) | ((ulong)(3 - l_文字) << (2 * (C_種長 - 1)));
                l_連続 = Math.Min(l_連続 + 1, C_種長);
                if (l_連続 == C_種長)
                {
                    var l_開始 = l_配列の位置 - C_種長 + 1;
                    var l_値 = (uint)Math.Min(l_順, l_逆);
                    l_正準値[l_開始] = l_値;
                    l_ハッシュ[l_開始] = Get_ハッシュ(l_値);
                }
            }

            var l_次の不正 = 0;
            for (var l_窓 = 0; l_窓 < l_窓数; l_窓++)
            {
                l_次の不正 = Math.Max(l_次の不正, l_窓);
                while (l_次の不正 < p_配列.Length && Get_2bit値(p_配列[l_次の不正]) >= 0)
                {
                    l_次の不正++;
                }

                if (l_次の不正 < l_窓 + p_窓長)
                {
                    p_結果[l_窓] = false;
                    continue;
                }

                p_結果[l_窓] = this.Get_出現場所群_束を選んで(p_配列.Slice(l_窓, p_窓長), l_ハッシュ.AsSpan(l_窓, p_窓長 - C_種長 + 1), l_正準値.AsSpan(l_窓, p_窓長 - C_種長 + 1), 1).Count > 0;
            }
        }

        /// <summary>
        /// 配列がリードかその逆相補に出てくる箇所の数を、上限まで数える
        /// </summary>
        /// <param name="p_配列">調べる配列 (最短の問い合わせ長以上、A・C・G・T だけ)</param>
        /// <param name="p_上限">ここまで数えたら打ち切る</param>
        /// <returns>出てくる箇所の数 (上限で頭打ち)</returns>
        public int Get_出現数(ReadOnlySpan<char> p_配列, int p_上限)
        {
            if (p_配列.Length < this.A_最短の問い合わせ長)
            {
                throw new ArgumentException($"配列は {this.A_最短の問い合わせ長} 塩基以上が要る");
            }

            Span<ulong> l_ハッシュ = stackalloc ulong[this.A_窓の種数];
            Span<uint> l_正準値 = stackalloc uint[this.A_窓の種数];
            for (var l_窓の種 = 0; l_窓の種 < this.A_窓の種数; l_窓の種++)
            {
                var l_値 = Get_種の値(p_配列.Slice(l_窓の種, C_種長));
                if (l_値 < 0L)
                {
                    return 0;
                }

                l_正準値[l_窓の種] = (uint)l_値;
                l_ハッシュ[l_窓の種] = Get_ハッシュ((uint)l_値);
            }

            return this.Get_出現場所群_束を選んで(p_配列, l_ハッシュ, l_正準値, p_上限).Count;
        }

        /// <summary>
        /// 配列の末尾の 1 塩基を A・C・G・T に替えた 4 本それぞれについて、Get_出現数 と同じ数を一度に求める<br/>
        /// 窓の minimizer が末尾の塩基によらなければ、末尾を除いた配列を束の中で 1 回だけ照らし、続く塩基ごとに数える
        /// </summary>
        /// <param name="p_配列">調べる配列 (最短の問い合わせ長以上、末尾の塩基は読まない)</param>
        /// <param name="p_上限">塩基ごとに、ここまで数えたら打ち切る</param>
        /// <param name="p_数">塩基 (ACGT の順) ごとの、出てくる箇所の数の書き込み先 (長さ 4)</param>
        public void V_数える_末尾の塩基ごと(ReadOnlySpan<char> p_配列, int p_上限, Span<int> p_数)
        {
            if (p_配列.Length < this.A_最短の問い合わせ長)
            {
                throw new ArgumentException($"配列は {this.A_最短の問い合わせ長} 塩基以上が要る");
            }

            p_数.Clear();
            var l_前 = p_配列[..^1];
            var l_種数 = l_前.Length - C_種長 + 1;
            var l_共通の種数 = Math.Min(l_種数, this.A_窓の種数);
            Span<ulong> l_ハッシュ = stackalloc ulong[l_共通の種数];
            Span<uint> l_正準値 = stackalloc uint[l_共通の種数];
            if (!Is成功_種を求める(l_前, l_ハッシュ, l_正準値))
            {
                return;
            }

            var (l_最小, l_種) = Get_最小の種(l_ハッシュ, l_正準値);
            var l_まとめる塩基 = (1 << C_塩基の並び.Length) - 1;
            if (l_共通の種数 < this.A_窓の種数)
            {
                l_まとめる塩基 = this.Get_まとめられる塩基(p_配列, l_最小, p_上限, p_数);
                if (l_まとめる塩基 != 0)
                {
                    this.V_数える_束から(l_前, l_ハッシュ, l_最小, this.Get_束(l_種), 0, l_まとめる塩基, p_上限, p_数);
                }

                return;
            }

            var l_束 = this.Get_束(l_種);
            var l_開始 = 0;
            if (l_種数 > this.A_窓の種数 && Is大きい束(l_束))
            {
                var l_全ハッシュ = new ulong[l_種数];
                var l_全正準値 = new uint[l_種数];
                if (!Is成功_種を求める(l_前, l_全ハッシュ, l_全正準値))
                {
                    return;
                }

                l_開始 = this.Get_束が最小の窓(l_全ハッシュ, l_全正準値);
                l_全ハッシュ.AsSpan(l_開始, this.A_窓の種数).CopyTo(l_ハッシュ);
                (l_最小, l_種) = Get_最小の種(l_ハッシュ, l_全正準値.AsSpan(l_開始, this.A_窓の種数));
                l_束 = this.Get_束(l_種);
            }

            this.V_数える_束から(l_前, l_ハッシュ, l_最小, l_束, l_開始, l_まとめる塩基, p_上限, p_数);
        }

        /// <summary>
        /// 配列が出てくるリードごとに、配列の直前と直後の塩基を配列の向きで取り出す (リードの端で止まる)
        /// </summary>
        /// <param name="p_配列">錨にする配列 (最短の問い合わせ長以上、A・C・G・T だけ)</param>
        /// <param name="p_長さ">前後それぞれ取り出す長さの上限</param>
        /// <param name="p_上限">取り出すリードの数の上限</param>
        /// <returns>(直前の塩基列, 直後の塩基列) 、無ければ空文字</returns>
        public List<(string A_前, string A_続き)> Get_前後群(ReadOnlySpan<char> p_配列, int p_長さ, int p_上限)
        {
            List<(string A_前, string A_続き)> l_前後群 = [];
            foreach (var (l_開始, l_Is逆鎖) in this.Get_出現場所群(p_配列, p_上限))
            {
                var l_終わり = l_開始 + p_配列.Length;
                var l_右側 = this.Get_外側(l_終わり, 1, p_長さ);
                var l_左側 = this.Get_外側(l_開始 - 1L, -1, p_長さ);
                l_前後群.Add(l_Is逆鎖 ? (Get_逆相補(l_右側, 0), Get_逆相補(l_左側, 1)) : (Get_逆相補(l_左側, 2), l_右側));
            }

            return l_前後群;
        }

        /// <summary>
        /// 詰めたリードと区間群は共有したまま、窓の種数だけ変えた索引を作る (minimizer だけを集め直す)
        /// </summary>
        /// <param name="p_窓の種数">minimizer を選ぶ窓に並ぶ k-mer の数 (17 以上)</param>
        /// <returns>窓の種数を変えた索引</returns>
        public ReadMinimizerIndex Get_窓違い(int p_窓の種数)
        {
            ArgumentOutOfRangeException.ThrowIfLessThan(p_窓の種数, C_短い問い合わせ用の窓の種数);
            return V_組み立てる(this._語, this._末尾印, this._束の始まり, this.A_塩基数, p_窓の種数, this._位置32 is null ? 0L : uint.MaxValue);
        }

        #endregion

        #region 内部メソッド

        /// <summary>
        /// 要素数に続けて、配列の中身を書く
        /// </summary>
        /// <typeparam name="T">要素の型</typeparam>
        /// <param name="p_先">書き込み先</param>
        /// <param name="p_配列">書く配列</param>
        private static void V_書く<T>(Stream p_先, T[] p_配列)
            where T : unmanaged
        {
            p_先.Write(BitConverter.GetBytes(p_配列.Length));
            for (var l_開始 = 0; l_開始 < p_配列.Length; l_開始 += C_一度に渡す要素数)
            {
                p_先.Write(MemoryMarshal.AsBytes(p_配列.AsSpan(l_開始, Math.Min(C_一度に渡す要素数, p_配列.Length - l_開始))));
            }
        }

        /// <summary>
        /// V_書く で書いた配列を 1 つ読む
        /// </summary>
        /// <typeparam name="T">要素の型</typeparam>
        /// <param name="p_元">読み込み元</param>
        /// <returns>読んだ配列</returns>
        private static T[] Get_読んだ配列<T>(Stream p_元)
            where T : unmanaged
        {
            Span<byte> l_要素数 = stackalloc byte[sizeof(int)];
            p_元.ReadExactly(l_要素数);
            var l_配列 = GC.AllocateUninitializedArray<T>(BitConverter.ToInt32(l_要素数));
            for (var l_開始 = 0; l_開始 < l_配列.Length; l_開始 += C_一度に渡す要素数)
            {
                p_元.ReadExactly(MemoryMarshal.AsBytes(l_配列.AsSpan(l_開始, Math.Min(C_一度に渡す要素数, l_配列.Length - l_開始))));
            }

            return l_配列;
        }

        /// <summary>
        /// ファイルを消す (消せなくても続ける)
        /// </summary>
        /// <param name="p_パス">消すファイル</param>
        private static void V_消す_ファイル(string p_パス)
        {
            try
            {
                File.Delete(p_パス);
            }
            catch (Exception l_例外) when (l_例外 is IOException or UnauthorizedAccessException)
            {
                Logger.V_出力_警告(Logger.Get_メソッド名(), l_例外);
            }
        }

        /// <summary>
        /// 配列の先頭から順に、渡した入れ物の数だけ種のハッシュと正準値を求める
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_ハッシュ">種のハッシュの書き込み先</param>
        /// <param name="p_正準値">種の正準値の書き込み先</param>
        /// <returns>どの種も A・C・G・T だけなら true</returns>
        private static bool Is成功_種を求める(ReadOnlySpan<char> p_配列, Span<ulong> p_ハッシュ, Span<uint> p_正準値)
        {
            for (var l_種の番号 = 0; l_種の番号 < p_ハッシュ.Length; l_種の番号++)
            {
                var l_値 = Get_種の値(p_配列.Slice(l_種の番号, C_種長));
                if (l_値 < 0L)
                {
                    return false;
                }

                p_正準値[l_種の番号] = (uint)l_値;
                p_ハッシュ[l_種の番号] = Get_ハッシュ((uint)l_値);
            }

            return true;
        }

        /// <summary>
        /// 窓の最後の種が末尾の塩基を含むときに、まとめて数えられる塩基を求める<br/>
        /// 最後の種のハッシュが手前の最小以下の塩基は、minimizer が変わりうるので、ここで 1 本ずつ数える
        /// </summary>
        /// <param name="p_配列">調べる配列 (最短の問い合わせ長ちょうど)</param>
        /// <param name="p_手前の最小">末尾の塩基を含まない種の、ハッシュの最小</param>
        /// <param name="p_上限">ここまで数えたら打ち切る</param>
        /// <param name="p_数">塩基ごとの数の書き込み先</param>
        /// <returns>まとめて数える塩基のビット (ACGT の順)</returns>
        private int Get_まとめられる塩基(ReadOnlySpan<char> p_配列, ulong p_手前の最小, int p_上限, Span<int> p_数)
        {
            Span<char> l_配列 = stackalloc char[p_配列.Length];
            p_配列.CopyTo(l_配列);
            var l_塩基のビット = 0;
            for (var l_塩基の番号 = 0; l_塩基の番号 < C_塩基の並び.Length; l_塩基の番号++)
            {
                l_配列[^1] = C_塩基の並び[l_塩基の番号];
                var l_値 = Get_種の値(l_配列[^C_種長..]);
                if (l_値 < 0L)
                {
                    continue;
                }

                if (Get_ハッシュ((uint)l_値) > p_手前の最小)
                {
                    l_塩基のビット |= 1 << l_塩基の番号;
                }
                else
                {
                    p_数[l_塩基の番号] = this.Get_出現数(l_配列, p_上限);
                }
            }

            return l_塩基のビット;
        }

        /// <summary>
        /// 配列の中の窓のうち、minimizer の束がいちばん小さい窓の開始 (種の番号)
        /// </summary>
        /// <param name="p_ハッシュ">配列の全ての種のハッシュ</param>
        /// <param name="p_正準値">p_ハッシュ と同じ並びの種の正準値</param>
        /// <returns>窓の開始</returns>
        private int Get_束が最小の窓(ReadOnlySpan<ulong> p_ハッシュ, ReadOnlySpan<uint> p_正準値)
        {
            var (l_開始, l_最小の束) = (0, int.MaxValue);
            for (var l_インデックス = 0; l_インデックス + this.A_窓の種数 <= p_ハッシュ.Length && l_最小の束 > 0L; l_インデックス++)
            {
                var (_, l_窓の種) = Get_最小の種(p_ハッシュ.Slice(l_インデックス, this.A_窓の種数), p_正準値.Slice(l_インデックス, this.A_窓の種数));
                var (l_下, l_上) = this.Get_束(l_窓の種);
                if (l_上 - l_下 < l_最小の束)
                {
                    (l_開始, l_最小の束) = (l_インデックス, l_上 - l_下);
                }
            }

            return l_開始;
        }

        /// <summary>
        /// 選んだ窓の minimizer の束を照らし、配列 (末尾の塩基を除いたもの) がリードかその逆相補に出てくる場所を、続く塩基ごとに上限まで数える
        /// </summary>
        /// <param name="p_前">末尾の塩基を除いた配列</param>
        /// <param name="p_ハッシュ">選んだ窓の種のハッシュ</param>
        /// <param name="p_最小">選んだ窓の最小のハッシュ</param>
        /// <param name="p_束">最小のハッシュの種の束 (項目の番号の範囲)</param>
        /// <param name="p_窓の開始">選んだ窓の、配列の中での開始 (種の番号)</param>
        /// <param name="p_塩基のビット">数える塩基のビット (ACGT の順)</param>
        /// <param name="p_上限">塩基ごとに、ここまで数えたら打ち切る</param>
        /// <param name="p_数">塩基ごとの数の書き込み先</param>
        private void V_数える_束から(ReadOnlySpan<char> p_前, ReadOnlySpan<ulong> p_ハッシュ, ulong p_最小, (int A_下, int A_上) p_束, int p_窓の開始, int p_塩基のビット, int p_上限, Span<int> p_数)
        {
            var l_語数 = (p_前.Length + C_語あたりの文字数 - 1) / C_語あたりの文字数;
            var l_順の語 = new ulong[l_語数];
            var l_逆の語 = new ulong[l_語数];
            if (!Is成功_詰める(p_前, false, l_順の語) || !Is成功_詰める(p_前, true, l_逆の語))
            {
                return;
            }

            if (p_束.A_上 - p_束.A_下 > C_並べる束の大きさ)
            {
                this.V_数える_並べた束から(p_前, l_順の語, l_逆の語, p_窓の開始 + p_ハッシュ.IndexOf(p_最小), p_窓の開始 + p_ハッシュ.LastIndexOf(p_最小), p_束, p_塩基のビット, p_上限, p_数);
                return;
            }

            var l_照らす形群 = Get_照らす形群(p_ハッシュ, p_最小, p_窓の開始, p_前.Length, true);
            var l_残り = BitOperations.PopCount((uint)p_塩基のビット);
            for (var l_項 = p_束.A_下; l_残り > 0 && l_項 < p_束.A_上; l_項++)
            {
                var l_場所 = this._位置32?[l_項] ?? this._位置40![l_項].A_値;
                foreach (var (l_ずれ, l_Is逆鎖) in l_照らす形群)
                {
                    var l_開始 = l_場所 - l_ずれ;
                    if (!this.Is一致(l_開始, l_Is逆鎖 ? l_逆の語 : l_順の語, p_前.Length))
                    {
                        continue;
                    }

                    var l_塩基の番号 = this.Get_続く塩基(l_開始, p_前.Length, l_Is逆鎖);
                    if (l_塩基の番号 < 0 || (p_塩基のビット & (1 << l_塩基の番号)) == 0 || p_数[l_塩基の番号] >= p_上限)
                    {
                        continue;
                    }

                    if (++p_数[l_塩基の番号] >= p_上限)
                    {
                        l_残り--;
                    }
                }
            }
        }

        /// <summary>
        /// V_数える_束から と同じ数を、続く配列の順に並べた束から求める (束の全部は照らさない)<br/>
        /// 種から末尾までの配列に塩基を 1 つ続けたもので始まる場所を二分探索で絞り、種より手前が合うものだけを数える
        /// </summary>
        /// <param name="p_前">末尾の塩基を除いた配列</param>
        /// <param name="p_順の語">p_前 を詰めたもの</param>
        /// <param name="p_逆の語">p_前 の逆相補を詰めたもの</param>
        /// <param name="p_左端の種">選んだ窓の最小の種のうち左端のものの、配列の中での開始</param>
        /// <param name="p_右端の種">選んだ窓の最小の種のうち右端のものの、配列の中での開始</param>
        /// <param name="p_束">最小のハッシュの種の束 (項目の番号の範囲)</param>
        /// <param name="p_塩基のビット">数える塩基のビット (ACGT の順)</param>
        /// <param name="p_上限">塩基ごとに、ここまで数えたら打ち切る</param>
        /// <param name="p_数">塩基ごとの数の書き込み先</param>
        private void V_数える_並べた束から(ReadOnlySpan<char> p_前, ulong[] p_順の語, ulong[] p_逆の語, int p_左端の種, int p_右端の種, (int A_下, int A_上) p_束, int p_塩基のビット, int p_上限, Span<int> p_数)
        {
            var l_並べた束 = this.Get_並べた束(p_束);
            Span<char> l_続き = stackalloc char[p_前.Length + 1];
            p_前.CopyTo(l_続き);
            Span<ulong> l_詰めた続き = stackalloc ulong[(l_続き.Length + C_語あたりの文字数 - 1) / C_語あたりの文字数];
            for (var l_塩基の番号 = 0; l_塩基の番号 < C_塩基の並び.Length; l_塩基の番号++)
            {
                if ((p_塩基のビット & (1 << l_塩基の番号)) == 0)
                {
                    continue;
                }

                l_続き[^1] = C_塩基の並び[l_塩基の番号];
                foreach (var l_Is逆鎖 in (ReadOnlySpan<bool>)[false, true])
                {
                    var l_種の開始 = l_Is逆鎖 ? p_右端の種 : p_左端の種;
                    var l_調べる続き = l_続き[l_種の開始..];
                    var l_語群 = l_詰めた続き[..((l_調べる続き.Length + C_語あたりの文字数 - 1) / C_語あたりの文字数)];
                    _ = Is成功_詰める(l_調べる続き, false, l_語群);
                    var l_ずれ = l_Is逆鎖 ? p_前.Length - l_種の開始 - C_種長 : l_種の開始;
                    foreach (var l_場所 in l_並べた束.Get_続きで始まる場所群(l_語群, l_調べる続き.Length, l_Is逆鎖))
                    {
                        if (p_数[l_塩基の番号] >= p_上限)
                        {
                            break;
                        }

                        p_数[l_塩基の番号] += this.Is一致(l_場所 - l_ずれ, l_Is逆鎖 ? p_逆の語 : p_順の語, p_前.Length) ? 1 : 0;
                    }
                }
            }
        }

        /// <summary>
        /// 続く配列の順に並べた束 (初めて引くときに作る)
        /// </summary>
        /// <param name="p_束">項目の番号の範囲</param>
        /// <returns>並べた束</returns>
        private 並べた束 Get_並べた束((int A_下, int A_上) p_束)
        {
            return this._並べた束群.GetOrAdd(p_束.A_下, _ => new Lazy<並べた束>(() => new 並べた束(this._語, this._末尾印, this.Get_束の場所群(p_束)))).Value;
        }

        /// <summary>
        /// 配列がリードかその逆相補に出てくる場所を、並べた束から上限まで集める (順は決まらない)<br/>
        /// 種から後ろの配列と、種から手前の配列のうち、当てはまる場所が少ないほうで絞ってから、全体が合うかを確かめる
        /// </summary>
        /// <param name="p_配列">調べる配列 (A・C・G・T だけ)</param>
        /// <param name="p_順の語">p_配列 を詰めたもの</param>
        /// <param name="p_逆の語">p_配列 の逆相補を詰めたもの</param>
        /// <param name="p_左端の種">選んだ窓の最小の種のうち左端のものの、配列の中での開始</param>
        /// <param name="p_右端の種">選んだ窓の最小の種のうち右端のものの、配列の中での開始</param>
        /// <param name="p_束">最小のハッシュの種の束 (項目の番号の範囲)</param>
        /// <param name="p_上限">ここまで集めたら打ち切る</param>
        /// <returns>(詰めた配列上の始まり, 逆相補で出てきたか)</returns>
        private List<(long A_開始, bool A_Is逆鎖)> Get_並べた束の出現場所群(ReadOnlySpan<char> p_配列, ulong[] p_順の語, ulong[] p_逆の語, int p_左端の種, int p_右端の種, (int A_下, int A_上) p_束, int p_上限)
        {
            List<(long A_開始, bool A_Is逆鎖)> l_見つけた場所 = [];
            var l_並べた束 = this.Get_並べた束(p_束);
            var l_後ろの語 = new ulong[p_順の語.Length];
            var l_手前の語 = new ulong[p_順の語.Length];
            foreach (var l_Is逆鎖 in (ReadOnlySpan<bool>)[false, true])
            {
                // リードの向きに直した配列の中での、種の開始と、種から後ろ・種から手前の長さ
                var l_種の開始 = l_Is逆鎖 ? p_配列.Length - p_右端の種 - C_種長 : p_左端の種;
                var l_後ろの長さ = p_配列.Length - l_種の開始;
                var l_手前の長さ = l_種の開始 + C_種長;
                _ = Is成功_詰める(l_Is逆鎖 ? p_配列[..l_後ろの長さ] : p_配列[l_種の開始..], l_Is逆鎖, l_後ろの語.AsSpan(0, Get_語数(l_後ろの長さ)));
                _ = Is成功_詰める(l_Is逆鎖 ? p_配列[^l_手前の長さ..] : p_配列[..l_手前の長さ], !l_Is逆鎖, l_手前の語.AsSpan(0, Get_語数(l_手前の長さ)));
                var l_後ろで絞った場所群 = l_並べた束.Get_続きで始まる場所群(l_後ろの語.AsSpan(0, Get_語数(l_後ろの長さ)), l_後ろの長さ, false);
                var l_手前で絞った場所群 = l_並べた束.Get_続きで始まる場所群(l_手前の語.AsSpan(0, Get_語数(l_手前の長さ)), l_手前の長さ, true);
                foreach (var l_場所 in l_後ろで絞った場所群.Length <= l_手前で絞った場所群.Length ? l_後ろで絞った場所群 : l_手前で絞った場所群)
                {
                    if (!this.Is一致(l_場所 - l_種の開始, l_Is逆鎖 ? p_逆の語 : p_順の語, p_配列.Length))
                    {
                        continue;
                    }

                    l_見つけた場所.Add((l_場所 - l_種の開始, l_Is逆鎖));
                    if (l_見つけた場所.Count >= p_上限)
                    {
                        return l_見つけた場所;
                    }
                }
            }

            return l_見つけた場所;
        }

        /// <summary>
        /// 並べた束から集めた場所を、束を頭から照らしたときに見つかる順 (項目の順、項目の中は照らす形の順) に並べ、上限で切る
        /// </summary>
        /// <param name="p_場所群">出てくる場所の全部</param>
        /// <param name="p_照らす形群">束を照らすときの形</param>
        /// <param name="p_束">項目の番号の範囲</param>
        /// <param name="p_上限">残す数の上限</param>
        /// <returns>並べた場所</returns>
        private List<(long A_開始, bool A_Is逆鎖)> Get_見つかる順の場所群(List<(long A_開始, bool A_Is逆鎖)> p_場所群, List<(int A_ずれ, bool A_Is逆鎖)> p_照らす形群, (int A_下, int A_上) p_束, int p_上限)
        {
            if (p_場所群.Count <= 1)
            {
                return p_場所群;
            }

            var (l_束の場所群, l_番号群) = this._項の番号群.GetOrAdd(p_束.A_下, _ => new Lazy<(long[] A_場所群, int[] A_番号群)>(() =>
            {
                var l_並べた場所群 = this.Get_束の場所群(p_束);
                var l_元の番号群 = Enumerable.Range(0, l_並べた場所群.Length).ToArray();
                Array.Sort(l_並べた場所群, l_元の番号群);
                return (l_並べた場所群, l_元の番号群);
            })).Value;
            return [.. p_場所群.OrderBy(x =>
            {
                var l_最初 = (A_番号: int.MaxValue, A_形: int.MaxValue);
                for (var l_形の番号 = 0; l_形の番号 < p_照らす形群.Count; l_形の番号++)
                {
                    var (l_ずれ, l_Is逆鎖) = p_照らす形群[l_形の番号];
                    var l_見つけた番号 = l_Is逆鎖 == x.A_Is逆鎖 ? Array.BinarySearch(l_束の場所群, x.A_開始 + l_ずれ) : -1;
                    if (l_見つけた番号 >= 0 && l_番号群[l_見つけた番号] < l_最初.A_番号)
                    {
                        l_最初 = (l_番号群[l_見つけた番号], l_形の番号);
                    }
                }

                return l_最初;
            }).Take(p_上限)];
        }

        /// <summary>
        /// 塩基を 2 bit で詰めるのに要る語の数
        /// </summary>
        /// <param name="p_長さ">塩基の数</param>
        /// <returns>語の数</returns>
        private static int Get_語数(int p_長さ)
        {
            return (p_長さ + C_語あたりの文字数 - 1) / C_語あたりの文字数;
        }

        /// <summary>
        /// 束の項目の、種の開始位置
        /// </summary>
        /// <param name="p_束">項目の番号の範囲</param>
        /// <returns>項目の順の位置</returns>
        private long[] Get_束の場所群((int A_下, int A_上) p_束)
        {
            var l_場所群 = new long[p_束.A_上 - p_束.A_下];
            for (var l_番号 = 0; l_番号 < l_場所群.Length; l_番号++)
            {
                l_場所群[l_番号] = this._位置32?[p_束.A_下 + l_番号] ?? this._位置40![p_束.A_下 + l_番号].A_値;
            }

            return l_場所群;
        }

        /// <summary>
        /// 一致した場所で、配列の向きの次に来る塩基 (区間の端なら無し)
        /// </summary>
        /// <param name="p_開始">一致した場所の始まり</param>
        /// <param name="p_長さ">一致した長さ</param>
        /// <param name="p_Is逆鎖">逆相補で一致したか</param>
        /// <returns>塩基の 2 bit の値、無ければ -1</returns>
        private int Get_続く塩基(long p_開始, int p_長さ, bool p_Is逆鎖)
        {
            if (p_Is逆鎖)
            {
                return p_開始 > 0L && !this.Is区間の末尾(p_開始 - 1L) ? 3 - Get_文字(this._語, p_開始 - 1L) : -1;
            }

            var l_次 = p_開始 + p_長さ;
            return l_次 < this.A_塩基数 && !this.Is区間の末尾(l_次 - 1L) ? Get_文字(this._語, l_次) : -1;
        }

        /// <summary>
        /// 詰めたリードと区間群から、指定の窓の種数で minimizer を集めて並べ、索引を組み立てる
        /// </summary>
        /// <param name="p_語">詰めたリード</param>
        /// <param name="p_末尾印">区間の末尾の印</param>
        /// <param name="p_束の始まり">区間の束ごとの最初の区間の始まり</param>
        /// <param name="p_塩基数">塩基数</param>
        /// <param name="p_窓の種数">minimizer を選ぶ窓に並ぶ k-mer の数</param>
        /// <param name="p_32bitの上限">位置を 32 bit で持つ塩基数の上限</param>
        /// <returns>作った索引</returns>
        private static ReadMinimizerIndex V_組み立てる(ulong[] p_語, ulong[] p_末尾印, long[] p_束の始まり, long p_塩基数, int p_窓の種数, long p_32bitの上限)
        {
            var l_束数 = p_束の始まり.Length;
            var l_束ごとの数 = new long[l_束数][];
            _ = Parallel.For(0, l_束数, l_束 =>
            {
                var l_数 = new long[C_振り分け先の数];
                V_集める_束(p_語, p_末尾印, p_束の始まり[l_束], p_塩基数, p_窓の種数, (l_値, _) => l_数[l_値 >> C_振り分けのシフト]++);
                l_束ごとの数[l_束] = l_数;
            });
            var l_先頭 = Get_書き始め(l_束ごとの数);
            var l_種 = new uint[l_先頭[^1]];
            var l_Is32bit = p_塩基数 <= p_32bitの上限;
            var l_位置32 = l_Is32bit ? new uint[l_種.LongLength] : null;
            var l_位置40 = l_Is32bit ? null : new 詰めた位置[l_種.LongLength];
            _ = Parallel.For(0, l_束数, l_束 =>
            {
                var l_書く = l_束ごとの数[l_束];
                V_集める_束(p_語, p_末尾印, p_束の始まり[l_束], p_塩基数, p_窓の種数, (l_値, l_場所) =>
                {
                    var l_先 = l_書く[l_値 >> C_振り分けのシフト]++;
                    l_種[l_先] = l_値;
                    if (l_位置32 is not null)
                    {
                        l_位置32[l_先] = (uint)l_場所;
                    }
                    else
                    {
                        l_位置40![l_先] = new 詰めた位置(l_場所);
                    }
                });
            });
            if (l_位置32 is not null)
            {
                V_並べる_振り分け先ごと(l_種, l_位置32, l_先頭);
            }
            else
            {
                V_並べる_振り分け先ごと(l_種, l_位置40!, l_先頭);
            }

            var (l_種類, l_束の先頭) = Get_束の表(l_種, l_先頭);
            return new ReadMinimizerIndex(p_語, p_末尾印, l_種類, l_束の先頭, l_位置32, l_位置40, p_塩基数, p_窓の種数, p_束の始まり);
        }

        /// <summary>
        /// 値の順に並んだ項目ごとの種を、種類と束の先頭の表にまとめる (同じ種は 1 つの振り分け先の中に続けて並ぶ)
        /// </summary>
        /// <param name="p_種">項目ごとの種の値 (昇順)</param>
        /// <param name="p_先頭">振り分け先ごとの先頭の位置 (末尾に総数)</param>
        /// <returns>種の種類と、種類ごとの束の先頭 (末尾に総数)</returns>
        private static (uint[] A_種類, int[] A_束の先頭) Get_束の表(uint[] p_種, long[] p_先頭)
        {
            var l_数 = new int[p_先頭.Length];
            _ = Parallel.For(0, p_先頭.Length - 1, b =>
            {
                for (var l_項 = (int)p_先頭[b]; l_項 < (int)p_先頭[b + 1]; l_項++)
                {
                    l_数[b + 1] += l_項 == (int)p_先頭[b] || p_種[l_項] != p_種[l_項 - 1] ? 1 : 0;
                }
            });
            for (var l_先 = 1; l_先 < l_数.Length; l_先++)
            {
                l_数[l_先] += l_数[l_先 - 1];
            }

            var l_種類 = new uint[l_数[^1]];
            var l_束の先頭 = new int[l_数[^1] + 1];
            _ = Parallel.For(0, p_先頭.Length - 1, b =>
            {
                var l_番号 = l_数[b];
                for (var l_項 = (int)p_先頭[b]; l_項 < (int)p_先頭[b + 1]; l_項++)
                {
                    if (l_項 == (int)p_先頭[b] || p_種[l_項] != p_種[l_項 - 1])
                    {
                        l_種類[l_番号] = p_種[l_項];
                        l_束の先頭[l_番号++] = l_項;
                    }
                }
            });
            l_束の先頭[^1] = p_種.Length;
            return (l_種類, l_束の先頭);
        }

        /// <summary>
        /// 問い合わせに使える長さの区間を位置の順に C_区間の束の大きさ 本ずつに分け、束ごとの最初の区間の始まりを返す
        /// </summary>
        /// <param name="p_末尾印">区間の末尾の印</param>
        /// <param name="p_塩基数">塩基数</param>
        /// <returns>束ごとの最初の区間の始まり</returns>
        private static long[] Get_束の始まり(ulong[] p_末尾印, long p_塩基数)
        {
            List<long> l_始まり群 = [];
            var l_区間数 = 0L;
            for (var l_開始 = 0L; l_開始 < p_塩基数;)
            {
                var l_末尾 = Get_次の末尾(p_末尾印, l_開始);
                if (l_末尾 - l_開始 + 1L >= C_短い問い合わせの最短長 && l_区間数++ % C_区間の束の大きさ == 0L)
                {
                    l_始まり群.Add(l_開始);
                }

                l_開始 = l_末尾 + 1L;
            }

            return [.. l_始まり群];
        }

        /// <summary>
        /// 位置以降で最初の区間の末尾の位置
        /// </summary>
        /// <param name="p_末尾印">区間の末尾の印</param>
        /// <param name="p_位置">調べ始める位置 (以降に末尾がある)</param>
        /// <returns>末尾の位置</returns>
        private static long Get_次の末尾(ulong[] p_末尾印, long p_位置)
        {
            var l_番号 = p_位置 / 64L;
            var l_印 = p_末尾印[l_番号] & (ulong.MaxValue << (int)(p_位置 % 64L));
            while (l_印 == 0UL)
            {
                l_印 = p_末尾印[++l_番号];
            }

            return (l_番号 * 64L) + BitOperations.TrailingZeroCount(l_印);
        }

        /// <summary>
        /// 束ごと・振り分け先ごとの数を、書き始める位置に書き換える<br/>
        /// 同じ振り分け先の中は束の順に並ぶ (束を順に連ねてから、順を保って振り分けたのと同じ並び)
        /// </summary>
        /// <param name="p_束ごとの数">束ごとの、振り分け先ごとの数 (呼んだあとは書き始める位置)</param>
        /// <returns>振り分け先ごとの先頭の位置 (末尾に総数)</returns>
        internal static long[] Get_書き始め(long[][] p_束ごとの数)
        {
            var l_先頭 = new long[C_振り分け先の数 + 1];
            var l_位置 = 0L;
            for (var l_先 = 0; l_先 < C_振り分け先の数; l_先++)
            {
                l_先頭[l_先] = l_位置;
                foreach (var l_束の数 in p_束ごとの数)
                {
                    (l_束の数[l_先], l_位置) = (l_位置, l_位置 + l_束の数[l_先]);
                }
            }

            l_先頭[C_振り分け先の数] = l_位置;
            return l_先頭;
        }

        /// <summary>
        /// 配列がリードかその逆相補に出てくる場所を、上限まで集める
        /// </summary>
        /// <param name="p_配列">調べる配列 (最短の問い合わせ長以上、A・C・G・T だけ)</param>
        /// <param name="p_上限">ここまで集めたら打ち切る</param>
        /// <returns>(詰めた配列上の始まり, 逆相補で出てきたか)</returns>
        private List<(long A_開始, bool A_Is逆鎖)> Get_出現場所群(ReadOnlySpan<char> p_配列, int p_上限)
        {
            if (p_配列.Length < this.A_最短の問い合わせ長)
            {
                throw new ArgumentException($"配列は {this.A_最短の問い合わせ長} 塩基以上が要る");
            }

            Span<ulong> l_ハッシュ = stackalloc ulong[this.A_窓の種数];
            Span<uint> l_正準値 = stackalloc uint[this.A_窓の種数];
            for (var l_窓の種 = 0; l_窓の種 < this.A_窓の種数; l_窓の種++)
            {
                var l_値 = Get_種の値(p_配列.Slice(l_窓の種, C_種長));
                if (l_値 < 0L)
                {
                    return [];
                }

                l_正準値[l_窓の種] = (uint)l_値;
                l_ハッシュ[l_窓の種] = Get_ハッシュ((uint)l_値);
            }

            var (l_最小, l_種) = Get_最小の種(l_ハッシュ, l_正準値);
            return this.Get_出現場所群_束から(p_配列, l_ハッシュ, l_最小, this.Get_束(l_種), 0, false, p_上限);
        }

        /// <summary>
        /// 配列がリードかその逆相補に出てくる場所を、上限まで集める (数える問い合わせ用)<br/>
        /// 最初の窓の種の束が C_窓を替える束の大きさ を超えるときは、配列の中の窓ごとに minimizer の束の大きさを求め、いちばん小さい束の窓で照らす。<br/>
        /// どの窓の minimizer も、配列を含むリードには索引に入っているので、集まる場所は同じ (並びだけが違いうる)
        /// </summary>
        /// <param name="p_配列">調べる配列 (最短の問い合わせ長以上)</param>
        /// <param name="p_ハッシュ">配列の先頭からの種のハッシュ (少なくとも A_窓の種数 個。足りなければ要るときに求める)</param>
        /// <param name="p_正準値">p_ハッシュ と同じ並びの種の正準値</param>
        /// <param name="p_上限">ここまで集めたら打ち切る</param>
        /// <returns>(詰めた配列上の始まり, 逆相補で出てきたか)</returns>
        private List<(long A_開始, bool A_Is逆鎖)> Get_出現場所群_束を選んで(ReadOnlySpan<char> p_配列, ReadOnlySpan<ulong> p_ハッシュ, ReadOnlySpan<uint> p_正準値, int p_上限)
        {
            var l_窓の種数 = this.A_窓の種数;
            var (l_最小, l_種) = Get_最小の種(p_ハッシュ[..l_窓の種数], p_正準値[..l_窓の種数]);
            var l_束 = this.Get_束(l_種);
            var l_種数 = p_配列.Length - C_種長 + 1;
            if (l_種数 == l_窓の種数 || !Is大きい束(l_束))
            {
                return this.Get_出現場所群_束から(p_配列, p_ハッシュ[..l_窓の種数], l_最小, l_束, 0, true, p_上限);
            }

            var l_全ハッシュ = p_ハッシュ;
            var l_全正準値 = p_正準値;
            if (p_ハッシュ.Length < l_種数)
            {
                var l_ハッシュ = new ulong[l_種数];
                var l_正準値 = new uint[l_種数];
                for (var l_インデックス = 0; l_インデックス < l_種数; l_インデックス++)
                {
                    var l_値 = Get_種の値(p_配列.Slice(l_インデックス, C_種長));
                    if (l_値 < 0L)
                    {
                        return [];
                    }

                    l_正準値[l_インデックス] = (uint)l_値;
                    l_ハッシュ[l_インデックス] = Get_ハッシュ((uint)l_値);
                }

                l_全ハッシュ = l_ハッシュ;
                l_全正準値 = l_正準値;
            }

            var l_開始 = this.Get_束が最小の窓(l_全ハッシュ[..l_種数], l_全正準値[..l_種数]);
            var l_選んだハッシュ = l_全ハッシュ.Slice(l_開始, l_窓の種数);
            var (l_選んだ最小, l_選んだ種) = Get_最小の種(l_選んだハッシュ, l_全正準値.Slice(l_開始, l_窓の種数));
            return this.Get_出現場所群_束から(p_配列, l_選んだハッシュ, l_選んだ最小, this.Get_束(l_選んだ種), l_開始, true, p_上限);
        }

        /// <summary>
        /// 窓の種のうちハッシュが最小のもの (同じハッシュなら先のもの) の、ハッシュと正準値
        /// </summary>
        /// <param name="p_ハッシュ">窓の種のハッシュ</param>
        /// <param name="p_正準値">窓の種の正準値</param>
        /// <returns>最小のハッシュと、その種の正準値</returns>
        private static (ulong A_最小, uint A_種) Get_最小の種(ReadOnlySpan<ulong> p_ハッシュ, ReadOnlySpan<uint> p_正準値)
        {
            var l_最小 = ulong.MaxValue;
            for (var l_ハッシュの番号 = 0; l_ハッシュの番号 < p_ハッシュ.Length; l_ハッシュの番号++)
            {
                l_最小 = Math.Min(l_最小, p_ハッシュ[l_ハッシュの番号]);
            }

            var l_種 = uint.MaxValue;
            for (var l_ハッシュの番号 = 0; l_ハッシュの番号 < p_ハッシュ.Length; l_ハッシュの番号++)
            {
                if (p_ハッシュ[l_ハッシュの番号] == l_最小)
                {
                    l_種 = p_正準値[l_ハッシュの番号];
                    break;
                }
            }

            return (l_最小, l_種);
        }

        /// <summary>
        /// 種の束が C_窓を替える束の大きさ を超えるか
        /// </summary>
        /// <param name="p_束">項目の番号の範囲</param>
        /// <returns>超えれば真</returns>
        private static bool Is大きい束((int A_下, int A_上) p_束)
        {
            return p_束.A_上 - p_束.A_下 > C_窓を替える束の大きさ;
        }

        /// <summary>
        /// 種の束 (その種の項目の番号の範囲) を引く
        /// </summary>
        /// <param name="p_種">種の正準値</param>
        /// <returns>束の先頭と末尾の次 (無ければ空の範囲)</returns>
        private (int A_下, int A_上) Get_束(uint p_種)
        {
            var l_番号 = Array.BinarySearch(this._種類, p_種);
            return l_番号 < 0 ? (0, 0) : (this._束の先頭[l_番号], this._束の先頭[l_番号 + 1]);
        }

        /// <summary>
        /// 束の項目 1 つから配列の始まりを求めるための、位置のずれと向きを並べる<br/>
        /// 索引に入っているのは、窓ごとに最小の種のうち左端のものだけなので、数えるときは端の種 (順の向きは左端、逆の向きは右端) だけで足り、同じ場所が重なることもない
        /// </summary>
        /// <param name="p_ハッシュ">選んだ窓の種のハッシュ</param>
        /// <param name="p_最小">選んだ窓の最小のハッシュ</param>
        /// <param name="p_窓の開始">選んだ窓の、配列の中での開始 (種の番号)</param>
        /// <param name="p_配列長">照らす配列の長さ</param>
        /// <param name="p_Is端だけ">端の種だけにするか (場所は同じで、見つかる順が変わりうる)</param>
        /// <returns>(項目の位置から引くずれ, 逆相補か)</returns>
        private static List<(int A_ずれ, bool A_Is逆鎖)> Get_照らす形群(ReadOnlySpan<ulong> p_ハッシュ, ulong p_最小, int p_窓の開始, int p_配列長, bool p_Is端だけ)
        {
            var (l_左端, l_右端) = (p_ハッシュ.IndexOf(p_最小), p_ハッシュ.LastIndexOf(p_最小));
            List<(int A_ずれ, bool A_Is逆鎖)> l_照らす形群 = [];
            for (var l_窓の種 = 0; l_窓の種 < p_ハッシュ.Length; l_窓の種++)
            {
                if (p_ハッシュ[l_窓の種] != p_最小)
                {
                    continue;
                }

                if (!p_Is端だけ || l_窓の種 == l_左端)
                {
                    l_照らす形群.Add((p_窓の開始 + l_窓の種, false));
                }

                if (!p_Is端だけ || l_窓の種 == l_右端)
                {
                    l_照らす形群.Add((p_配列長 - p_窓の開始 - l_窓の種 - C_種長, true));
                }
            }

            return l_照らす形群;
        }

        /// <summary>
        /// 選んだ窓の minimizer の束を照らし、配列がリードかその逆相補に出てくる場所を、上限まで集める
        /// </summary>
        /// <param name="p_配列">調べる配列 (最短の問い合わせ長以上、A・C・G・T だけ)</param>
        /// <param name="p_ハッシュ">選んだ窓の A_窓の種数 個の種のハッシュ</param>
        /// <param name="p_最小">選んだ窓の最小のハッシュ</param>
        /// <param name="p_束">最小のハッシュの種の束 (項目の番号の範囲)</param>
        /// <param name="p_窓の開始">選んだ窓の、配列の中での開始 (種の番号)</param>
        /// <param name="p_Is端だけ">端の種だけから照らすか (Get_照らす形群)</param>
        /// <param name="p_上限">ここまで集めたら打ち切る</param>
        /// <returns>(詰めた配列上の始まり, 逆相補で出てきたか)</returns>
        private List<(long A_開始, bool A_Is逆鎖)> Get_出現場所群_束から(ReadOnlySpan<char> p_配列, ReadOnlySpan<ulong> p_ハッシュ, ulong p_最小, (int A_下, int A_上) p_束, int p_窓の開始, bool p_Is端だけ, int p_上限)
        {
            List<(long A_開始, bool A_Is逆鎖)> l_見つけた場所 = [];
            var l_語数 = (p_配列.Length + C_語あたりの文字数 - 1) / C_語あたりの文字数;
            var l_順の語 = new ulong[l_語数];
            var l_逆の語 = new ulong[l_語数];
            if (!Is成功_詰める(p_配列, false, l_順の語) || !Is成功_詰める(p_配列, true, l_逆の語))
            {
                return l_見つけた場所;
            }

            var l_照らす形群 = Get_照らす形群(p_ハッシュ[..this.A_窓の種数], p_最小, p_窓の開始, p_配列.Length, p_Is端だけ);
            var l_束の大きさ = p_束.A_上 - p_束.A_下;
            if (l_束の大きさ > this.A_場所を集めるときに並べる束の大きさ)
            {
                // 順が要るときは全部を集めてから並べ直す。場所が多ければ、頭から照らすほうが早く上限に届くので、集めるのをやめて照らす
                var l_集める上限 = p_Is端だけ ? p_上限 : (int)Math.Min(int.MaxValue, Math.Sqrt(2D * p_上限 * l_束の大きさ) + 1D);
                var l_窓のハッシュ = p_ハッシュ[..this.A_窓の種数];
                var l_場所群 = this.Get_並べた束の出現場所群(p_配列, l_順の語, l_逆の語, p_窓の開始 + l_窓のハッシュ.IndexOf(p_最小), p_窓の開始 + l_窓のハッシュ.LastIndexOf(p_最小), p_束, l_集める上限);
                if (p_Is端だけ)
                {
                    return l_場所群;
                }

                if (l_場所群.Count < l_集める上限)
                {
                    return this.Get_見つかる順の場所群(l_場所群, l_照らす形群, p_束, p_上限);
                }
            }

            HashSet<(long, bool)> l_見つけた印 = [];
            for (var l_項 = p_束.A_下; l_項 < p_束.A_上; l_項++)
            {
                var l_場所 = this._位置32?[l_項] ?? this._位置40![l_項].A_値;
                foreach (var (l_ずれ, l_Is逆鎖) in l_照らす形群)
                {
                    var l_開始 = l_場所 - l_ずれ;
                    if (!this.Is一致(l_開始, l_Is逆鎖 ? l_逆の語 : l_順の語, p_配列.Length) || (!p_Is端だけ && !l_見つけた印.Add((l_開始, l_Is逆鎖))))
                    {
                        continue;
                    }

                    l_見つけた場所.Add((l_開始, l_Is逆鎖));
                    if (l_見つけた場所.Count >= p_上限)
                    {
                        return l_見つけた場所;
                    }
                }
            }

            return l_見つけた場所;
        }

        /// <summary>
        /// 位置から向きへ、区間 (リード) の端まで塩基を読む
        /// </summary>
        /// <param name="p_位置">読み始める位置</param>
        /// <param name="p_向き">+1 なら右へ、-1 なら左へ</param>
        /// <param name="p_長さ">読む長さの上限</param>
        /// <returns>読んだ順の塩基列</returns>
        private string Get_外側(long p_位置, int p_向き, int p_長さ)
        {
            var l_塩基 = new char[p_長さ];
            var l_数 = 0;
            for (var l_位置 = p_位置; l_数 < p_長さ && l_位置 >= 0L && l_位置 < this.A_塩基数 && !(p_向き > 0 ? this.Is区間の末尾(l_位置 - 1L) : this.Is区間の末尾(l_位置)); l_位置 += p_向き)
            {
                l_塩基[l_数++] = C_塩基の並び[Get_文字(this._語, l_位置)];
            }

            return new string(l_塩基, 0, l_数);
        }

        /// <summary>
        /// 読んだ塩基列を、錨の向きの並びに直す
        /// </summary>
        /// <param name="p_塩基列">読んだ順の塩基列</param>
        /// <param name="p_直し方">0: 右へ読んだものを逆相補 (逆鎖の直前) 、1: 左へ読んだものを相補 (逆鎖の直後) 、2: 左へ読んだものを逆順 (順鎖の直前)</param>
        /// <returns></returns>
        private static string Get_逆相補(string p_塩基列, int p_直し方)
        {
            var l_結果 = new char[p_塩基列.Length];
            for (var l_塩基列の位置 = 0; l_塩基列の位置 < p_塩基列.Length; l_塩基列の位置++)
            {
                l_結果[l_塩基列の位置] = p_直し方 switch
                {
                    0 => Util.Get_相補塩基(p_塩基列[p_塩基列.Length - 1 - l_塩基列の位置]),
                    1 => Util.Get_相補塩基(p_塩基列[l_塩基列の位置]),
                    _ => p_塩基列[p_塩基列.Length - 1 - l_塩基列の位置],
                };
            }

            return new string(l_結果);
        }

        /// <summary>
        /// 位置が区間 (リードの A・C・G・T の続き) の最後の文字か
        /// </summary>
        /// <param name="p_位置"></param>
        /// <returns></returns>
        private bool Is区間の末尾(long p_位置)
        {
            return (this._末尾印[p_位置 / 64L] & (1UL << (int)(p_位置 % 64L))) != 0UL;
        }

        /// <summary>
        /// 束ねた配列を並列に 2 bit へ詰める (A・C・G・T が続く区間ごとに詰め、区間の境目で語を分け合うので、語へは OR で書く)
        /// </summary>
        /// <param name="p_語">詰める先 (足りなければ広げる)</param>
        /// <param name="p_末尾印">区間の末尾の印 (足りなければ広げる)</param>
        /// <param name="p_束">配列</param>
        /// <param name="p_位置">束の最初の配列を詰め始める位置</param>
        /// <returns>束の最後の配列の直後の位置</returns>
        private static long V_詰める_束(ref ulong[] p_語, ref ulong[] p_末尾印, List<string> p_束, long p_位置)
        {
            var l_件数 = p_束.Count;
            var l_開始位置 = new long[l_件数 + 1];
            _ = Parallel.For(0, l_件数, i => l_開始位置[i + 1] = Get_塩基数(p_束[i]));
            l_開始位置[0] = p_位置;
            for (var l_件数の番号 = 0; l_件数の番号 < l_件数; l_件数の番号++)
            {
                l_開始位置[l_件数の番号 + 1] += l_開始位置[l_件数の番号];
            }

            var l_終端 = l_開始位置[l_件数];
            var l_要る語数 = (l_終端 / C_語あたりの文字数) + 2L;
            if (p_語.LongLength < l_要る語数)
            {
                Array.Resize(ref p_語, (int)Math.Max(l_要る語数, Math.Min(Array.MaxLength, p_語.LongLength * 2L)));
            }

            var l_要る印数 = (l_終端 / 64L) + 2L;
            if (p_末尾印.LongLength < l_要る印数)
            {
                Array.Resize(ref p_末尾印, (int)Math.Max(l_要る印数, Math.Min(Array.MaxLength, p_末尾印.LongLength * 2L)));
            }

            var l_語 = p_語;
            var l_末尾印 = p_末尾印;
            _ = Parallel.For(0, l_件数, i =>
            {
                var l_配列 = p_束[i];
                var l_今 = l_開始位置[i];
                var l_Is区間内 = false;
                var l_語番号 = l_今 / C_語あたりの文字数;
                var l_溜め = 0UL;
                for (var l_配列の位置 = 0; l_配列の位置 <= l_配列.Length; l_配列の位置++)
                {
                    var l_値 = l_配列の位置 < l_配列.Length ? Get_2bit値(l_配列[l_配列の位置]) : -1;
                    if (l_値 < 0)
                    {
                        if (l_Is区間内)
                        {
                            var l_末尾 = l_今 - 1L;
                            _ = Interlocked.Or(ref l_末尾印[l_末尾 / 64L], 1UL << (int)(l_末尾 % 64L));
                            l_Is区間内 = false;
                        }

                        continue;
                    }

                    if (l_今 / C_語あたりの文字数 != l_語番号)
                    {
                        _ = Interlocked.Or(ref l_語[l_語番号], l_溜め);
                        l_溜め = 0UL;
                        l_語番号 = l_今 / C_語あたりの文字数;
                    }

                    l_溜め |= (ulong)l_値 << (62 - (int)(2L * (l_今 % C_語あたりの文字数)));
                    l_今++;
                    l_Is区間内 = true;
                }

                if (l_溜め != 0UL)
                {
                    _ = Interlocked.Or(ref l_語[l_語番号], l_溜め);
                }
            });
            return l_終端;
        }

        /// <summary>
        /// 配列の A・C・G・T の数
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <returns>塩基数</returns>
        private static long Get_塩基数(string p_配列)
        {
            var l_塩基数 = 0L;
            foreach (var l_文字 in p_配列)
            {
                l_塩基数 += Get_2bit値(l_文字) >= 0 ? 1L : 0L;
            }

            return l_塩基数;
        }

        /// <summary>
        /// 振り分け先の中を種の値の順に並べる (振り分け先ごとに並列に並べる。振り分け先は種の上位ビットの順に並んでいるので、全体が種の値の順になる)
        /// </summary>
        /// <param name="p_種">種の値 (振り分け先ごとにまとまっている)</param>
        /// <param name="p_位置">種と組になる位置</param>
        /// <param name="p_先頭">振り分け先ごとの先頭の位置 (末尾に総数)</param>
        private static void V_並べる_振り分け先ごと<T>(uint[] p_種, T[] p_位置, long[] p_先頭)
        {
            _ = Parallel.For(0, p_先頭.Length - 1, b =>
            {
                var l_長さ = (int)(p_先頭[b + 1] - p_先頭[b]);
                if (l_長さ > 1)
                {
                    p_種.AsSpan((int)p_先頭[b], l_長さ).Sort(p_位置.AsSpan((int)p_先頭[b], l_長さ));
                }
            });
        }

        /// <summary>
        /// 束に入る区間の minimizer を、区間の順に渡す
        /// </summary>
        /// <param name="p_語">詰めたリード</param>
        /// <param name="p_末尾印">区間の末尾の印</param>
        /// <param name="p_始まり">束の最初の区間の始まり</param>
        /// <param name="p_塩基数">塩基数</param>
        /// <param name="p_窓の種数">minimizer を選ぶ窓の種数</param>
        /// <param name="p_渡し先">minimizer の正準値と位置を受け取る処理</param>
        private static void V_集める_束(ulong[] p_語, ulong[] p_末尾印, long p_始まり, long p_塩基数, int p_窓の種数, Action<uint, long> p_渡し先)
        {
            var l_最短 = C_種長 + p_窓の種数 - 1;
            var l_残り = C_区間の束の大きさ;
            for (var l_開始 = p_始まり; l_開始 < p_塩基数 && l_残り > 0;)
            {
                var l_末尾 = Get_次の末尾(p_末尾印, l_開始);
                var l_長さ = (int)(l_末尾 - l_開始 + 1L);
                if (l_長さ >= C_短い問い合わせの最短長)
                {
                    l_残り--;
                    if (l_長さ >= l_最短)
                    {
                        V_集める_minimizer(p_語, l_開始, l_長さ, p_窓の種数, p_渡し先);
                    }
                }

                l_開始 = l_末尾 + 1L;
            }
        }

        /// <summary>
        /// 区間の minimizer (窓ごとにハッシュ最小で左端のもの) を重複なしで順に渡す
        /// </summary>
        /// <param name="p_語">詰めたリード</param>
        /// <param name="p_開始">区間の開始位置</param>
        /// <param name="p_長さ">区間の長さ</param>
        /// <param name="p_窓の種数">minimizer を選ぶ窓の種数</param>
        /// <param name="p_渡し先">minimizer の正準値と位置を受け取る処理</param>
        internal static void V_集める_minimizer(ulong[] p_語, long p_開始, int p_長さ, int p_窓の種数, Action<uint, long> p_渡し先)
        {
            var l_種数 = p_長さ - C_種長 + 1;
            if (l_種数 < p_窓の種数)
            {
                return;
            }

            var l_正準値 = ArrayPool<uint>.Shared.Rent(l_種数);
            var l_ハッシュ = ArrayPool<ulong>.Shared.Rent(l_種数);
            var l_キュー = ArrayPool<int>.Shared.Rent(l_種数);
            try
            {
                var l_順 = 0UL;
                var l_逆 = 0UL;
                for (var l_位置 = 0; l_位置 < p_長さ; l_位置++)
                {
                    var l_文字 = Get_文字(p_語, p_開始 + l_位置);
                    l_順 = ((l_順 << 2) | (uint)l_文字) & C_種のマスク;
                    l_逆 = (l_逆 >> 2) | ((ulong)(3 - l_文字) << (2 * (C_種長 - 1)));
                    if (l_位置 >= C_種長 - 1)
                    {
                        var l_値 = (uint)Math.Min(l_順, l_逆);
                        l_正準値[l_位置 - C_種長 + 1] = l_値;
                        l_ハッシュ[l_位置 - C_種長 + 1] = Get_ハッシュ(l_値);
                    }
                }

                var l_前 = -1;
                var l_頭 = 0;
                var l_尾 = 0;
                for (var l_種 = 0; l_種 < l_種数; l_種++)
                {
                    while (l_尾 > l_頭 && l_ハッシュ[l_キュー[l_尾 - 1]] > l_ハッシュ[l_種])
                    {
                        l_尾--;
                    }

                    l_キュー[l_尾++] = l_種;
                    var l_窓 = l_種 - p_窓の種数 + 1;
                    if (l_窓 < 0)
                    {
                        continue;
                    }

                    while (l_キュー[l_頭] < l_窓)
                    {
                        l_頭++;
                    }

                    var l_最小位置 = l_キュー[l_頭];
                    if (l_最小位置 != l_前)
                    {
                        p_渡し先(l_正準値[l_最小位置], p_開始 + l_最小位置);
                        l_前 = l_最小位置;
                    }
                }
            }
            finally
            {
                ArrayPool<uint>.Shared.Return(l_正準値);
                ArrayPool<ulong>.Shared.Return(l_ハッシュ);
                ArrayPool<int>.Shared.Return(l_キュー);
            }
        }

        /// <summary>
        /// 配列を、先頭を上位に 1 語 32 塩基ずつ 2 bit で詰める (余りの下位ビットは 0)
        /// </summary>
        /// <param name="p_配列">配列</param>
        /// <param name="p_Is逆相補">逆相補を詰めるか</param>
        /// <param name="p_詰めた配列">書き込み先 (配列の長さを 32 で割って切り上げた語数)</param>
        /// <returns>全て A・C・G・T なら true</returns>
        private static bool Is成功_詰める(ReadOnlySpan<char> p_配列, bool p_Is逆相補, Span<ulong> p_詰めた配列)
        {
            p_詰めた配列.Clear();
            for (var l_配列の位置 = 0; l_配列の位置 < p_配列.Length; l_配列の位置++)
            {
                var l_値 = Get_2bit値(p_Is逆相補 ? p_配列[p_配列.Length - 1 - l_配列の位置] : p_配列[l_配列の位置]);
                if (l_値 < 0)
                {
                    return false;
                }

                p_詰めた配列[l_配列の位置 / C_語あたりの文字数] |= (ulong)(p_Is逆相補 ? 3 - l_値 : l_値) << (62 - (2 * (l_配列の位置 % C_語あたりの文字数)));
            }

            return true;
        }

        /// <summary>
        /// 位置から、詰めた配列がそのまま並んでいるか (区間をまたがない)
        /// </summary>
        /// <param name="p_開始">照合を始める位置</param>
        /// <param name="p_詰めた配列">Is成功_詰める で詰めた配列</param>
        /// <param name="p_長さ">配列の長さ</param>
        /// <returns>並んでいれば true</returns>
        private bool Is一致(long p_開始, ReadOnlySpan<ulong> p_詰めた配列, int p_長さ)
        {
            if (p_開始 < 0L || p_開始 + p_長さ > this.A_塩基数)
            {
                return false;
            }

            var l_語番号 = p_開始 / C_語あたりの文字数;
            var l_ずれ = (int)(2L * (p_開始 % C_語あたりの文字数));
            var l_残り = p_長さ;
            for (var l_番号 = 0; l_番号 < p_詰めた配列.Length; l_番号++, l_語番号++, l_残り -= C_語あたりの文字数)
            {
                var l_語 = l_ずれ == 0 ? this._語[l_語番号] : (this._語[l_語番号] << l_ずれ) | (this._語[l_語番号 + 1L] >> (64 - l_ずれ));
                var l_差 = l_語 ^ p_詰めた配列[l_番号];
                if (l_残り < C_語あたりの文字数)
                {
                    l_差 &= ulong.MaxValue << (64 - (2 * l_残り));
                }

                if (l_差 != 0UL)
                {
                    return false;
                }
            }

            return !this.Has区間の末尾(p_開始, p_長さ - 1);
        }

        /// <summary>
        /// 位置から数えた範囲に、区間の最後の文字があるか
        /// </summary>
        /// <param name="p_開始">範囲の始まり</param>
        /// <param name="p_長さ">範囲の長さ</param>
        /// <returns>あれば true</returns>
        private bool Has区間の末尾(long p_開始, int p_長さ)
        {
            if (p_長さ <= 0)
            {
                return false;
            }

            var l_最後 = p_開始 + p_長さ - 1L;
            var l_最初の語 = p_開始 / 64L;
            var l_最後の語 = l_最後 / 64L;
            for (var l_語番号 = l_最初の語; l_語番号 <= l_最後の語; l_語番号++)
            {
                var l_印 = this._末尾印[l_語番号];
                if (l_語番号 == l_最初の語)
                {
                    l_印 &= ulong.MaxValue << (int)(p_開始 % 64L);
                }

                if (l_語番号 == l_最後の語)
                {
                    l_印 &= ulong.MaxValue >> (63 - (int)(l_最後 % 64L));
                }

                if (l_印 != 0UL)
                {
                    return true;
                }
            }

            return false;
        }

        /// <summary>
        /// 種の正準値 (逆相補と小さいほう)
        /// </summary>
        /// <param name="p_種">種長の配列</param>
        /// <returns>正準値、A・C・G・T 以外を含めば -1</returns>
        private static long Get_種の値(ReadOnlySpan<char> p_種)
        {
            var l_順 = 0UL;
            var l_逆 = 0UL;
            for (var l_種の位置 = 0; l_種の位置 < p_種.Length; l_種の位置++)
            {
                var l_文字 = Get_2bit値(p_種[l_種の位置]);
                if (l_文字 < 0)
                {
                    return -1;
                }

                l_順 = (l_順 << 2) | (uint)l_文字;
                l_逆 |= (ulong)(3 - l_文字) << (2 * l_種の位置);
            }

            return (long)Math.Min(l_順, l_逆);
        }

        /// <summary>
        /// 種の正準値を並べ替える順 (値ごとに異なる、並びの偏りを崩すための混ぜ合わせ)
        /// </summary>
        /// <param name="p_値">正準値</param>
        /// <returns></returns>
        internal static ulong Get_ハッシュ(uint p_値)
        {
            var l_値 = (ulong)p_値;
            l_値 ^= l_値 >> 33;
            l_値 *= 0xFF51_AFD7_ED55_8CCDUL;
            l_値 ^= l_値 >> 33;
            l_値 *= 0xC4CE_B9FE_1A85_EC53UL;
            l_値 ^= l_値 >> 33;
            return l_値;
        }

        /// <summary>
        /// 2 bit で詰めた配列の位置の文字
        /// </summary>
        /// <param name="p_配列">詰めた配列</param>
        /// <param name="p_位置">位置</param>
        /// <returns></returns>
        private static int Get_文字(ulong[] p_配列, long p_位置)
        {
            return (int)((p_配列[p_位置 / C_語あたりの文字数] >> (62 - (int)(2L * (p_位置 % C_語あたりの文字数)))) & 3UL);
        }

        /// <summary>
        /// 塩基 1 文字の 2 bit の値
        /// </summary>
        /// <param name="p_塩基">塩基</param>
        /// <returns>A・C・G・T なら 0〜3、それ以外は -1</returns>
        private static int Get_2bit値(char p_塩基)
        {
            return p_塩基 switch
            {
                'A' => 0,
                'C' => 1,
                'G' => 2,
                'T' => 3,
                _ => -1,
            };
        }

        #endregion
    }
}
