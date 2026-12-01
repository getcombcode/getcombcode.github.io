// PrismDecode.cs - stream decode layer: PADK, padVote, PLcd, PLfb, dA2, dA0, dA, wA, mA.
// Transliterated from ports/c/reader/prism_decode.c. Float32 stores round like the JS Float32Array.
using System;
using System.Collections.Generic;
using System.Text;

namespace Prism.Reader
{
    internal static class Decode
    {
        private static PrismErr Mk(string stage, string msg) => new PrismErr { Stage = stage, Msg = msg };
        private static void Set(PrismErr e, string stage, string msg) { e.Stage = stage; e.Msg = msg; }
        private static void Copy(PrismErr from, PrismErr to) { to.Stage = from.Stage; to.Msg = from.Msg; }

        private static bool BudgetCheck(PrismErr err)
        {
            if (Budget.BudgetExceeded())
            {
                if (err != null) Set(err, "budget", "Image needs a clearer view. Processing limit reached.");
                return true;
            }
            return false;
        }

        private static int PADK(int o)
        {
            uint x = unchecked((uint)(o + unchecked((int)0x9e3779b9)) * 0x85ebca6bu);
            x ^= x >> 13;
            x = unchecked(x * 0xc2b2ae35u);
            x ^= x >> 16;
            return (int)(x & 255);
        }

        private static bool PadVote(PrismHeader h, float[] st)
        {
            if (!(h.Length > 0)) return true;
            PrismCapacity c = new PrismCapacity(); Foundations.CapacityGet(h.Size, h.Ecc, h.Mode, c);
            byte[] by = new byte[8192];
            for (int i = 0; i < c.N; i++)
            {
                int v = 0;
                for (int k = 0; k < 8; k++) v = (v << 1) | (st[8 * i + k] < 0 ? 1 : 0);
                by[i] = (byte)v;
            }
            int[] offs = new int[32]; int a = 0, maxn = 0;
            for (int j = 0; j < c.NBlocks; j++) { offs[j] = a; a += c.Blocks[j].K; if (c.Blocks[j].N > maxn) maxn = c.Blocks[j].N; }
            int at = 0, z = 0, q = 0;
            for (int p = 0; p < maxn; p++)
                for (int j = 0; j < c.NBlocks; j++)
                {
                    PrismBlock b = c.Blocks[j];
                    if (p < b.N)
                    {
                        if (p < b.K && offs[j] + p >= h.Length + 4)
                        {
                            int v = by[at];
                            if (v == 0) z++;
                            if (v == PADK(offs[j] + p)) q++;
                        }
                        at++;
                    }
                }
            return q >= z;
        }

        private sealed class RsCand { public byte[] Data = new byte[256]; public int Corrected, Erasures; public double Score; public int Seq; }
        private sealed class RsBlock
        {
            public int N, Nsym, K, Offset;
            public byte[] Bytes = new byte[256]; public float[] Conf = new float[256]; public byte[] Masks = new byte[256];
            public int[] Order = new int[256];
            public RsCand[] Cands = new RsCand[8]; public int NCands, CandSeq;
            public bool[] Tried = new bool[128];
            public RsBlock() { for (int i = 0; i < 8; i++) Cands[i] = new RsCand(); }
        }

        private static bool SameK(byte[] a, byte[] b, int k) { for (int i = 0; i < k; i++) if (a[i] != b[i]) return false; return true; }

        private static void CandPush(RsBlock e, byte[] data, int corrected, int erasures, double score)
        {
            for (int i = 0; i < e.NCands; i++) if (SameK(e.Cands[i].Data, data, e.K)) return;
            if (e.NCands == 8) { if (!(score < e.Cands[7].Score)) return; }
            RsCand c = e.Cands[e.NCands < 8 ? e.NCands++ : 7];
            Array.Copy(data, c.Data, e.K);
            c.Corrected = corrected; c.Erasures = erasures; c.Score = score; c.Seq = e.CandSeq++;
            for (int i = e.NCands - 1; i > 0; i--)
            {
                if (e.Cands[i].Score < e.Cands[i - 1].Score) { var tmp = e.Cands[i]; e.Cands[i] = e.Cands[i - 1]; e.Cands[i - 1] = tmp; }
                else break;
            }
        }

        private static bool Utf8Valid(byte[] p, int n)
        {
            int i = 0;
            while (i < n)
            {
                byte b = p[i];
                if (b < 0x80) { i++; continue; }
                int need; uint minc, c;
                if ((b & 0xe0) == 0xc0) { need = 1; c = (uint)(b & 0x1f); minc = 0x80; }
                else if ((b & 0xf0) == 0xe0) { need = 2; c = (uint)(b & 0x0f); minc = 0x800; }
                else if ((b & 0xf8) == 0xf0) { need = 3; c = (uint)(b & 0x07); minc = 0x10000; }
                else return false;
                if (i + need >= n) return false;
                for (int k = 1; k <= need; k++)
                {
                    byte cb = p[i + k];
                    if ((cb & 0xc0) != 0x80) return false;
                    c = (c << 6) | (uint)(cb & 0x3f);
                }
                if (c < minc || c > 0x10ffff || (c >= 0xd800 && c <= 0xdfff)) return false;
                i += need + 1;
            }
            return true;
        }

        private sealed class D2Ctx
        {
            public PrismHeader A; public RsBlock[] L; public int NBlocks;
            public long Attempts, Valid; public byte[] Found; public int FCorrected, FErasures; public long CrcTried;
        }

        private static void D2Dfs(D2Ctx cx, int o, byte[] a, int na, int ic, int ig)
        {
            if (cx.Found != null || cx.CrcTried >= 1024) return;
            if (o == cx.NBlocks)
            {
                cx.CrcTried++;
                int len = cx.A.Length;
                uint want = 0;
                for (int e = len; e < len + 4; e++) want = (want << 8) | a[e];
                if (Foundations.Crc32Bytes(a, len) == want)
                {
                    if (cx.A.Type == 0 && !Utf8Valid(a, len)) return;
                    cx.Found = new byte[len];
                    Array.Copy(a, cx.Found, len);
                    cx.FCorrected = ic; cx.FErasures = ig;
                }
                return;
            }
            RsBlock b = cx.L[o];
            for (int i = 0; i < b.NCands; i++)
            {
                Array.Copy(b.Cands[i].Data, 0, a, na, b.K);
                D2Dfs(cx, o + 1, a, na + b.K, ic + b.Cands[i].Corrected, ig + b.Cands[i].Erasures);
                if (cx.Found != null || cx.CrcTried >= 1024) return;
            }
        }
        private static bool D2Combine(D2Ctx cx, byte[] work)
        {
            for (int i = 0; i < cx.NBlocks; i++) if (cx.L[i].NCands == 0) return false;
            D2Dfs(cx, 0, work, 0, 0, 0);
            return cx.Found != null;
        }

        private static int DA2(PrismHeader A, float[] r, bool PK, PrismPayload outP, PrismErr err)
        {
            PrismCapacity o = new PrismCapacity(); Foundations.CapacityGet(A.Size, A.Ecc, A.Mode, o);
            RsBlock[] l = new RsBlock[o.NBlocks];
            for (int i = 0; i < o.NBlocks; i++) l[i] = new RsBlock();
            D2Ctx cx = new D2Ctx { A = A, L = l, NBlocks = o.NBlocks };
            int I = 0;
            for (int bi = 0; bi < o.NBlocks; bi++) { l[bi].N = o.Blocks[bi].N; l[bi].Nsym = o.Blocks[bi].Nsym; l[bi].K = o.Blocks[bi].K; }
            int maxn = 0; for (int bi = 0; bi < o.NBlocks; bi++) if (l[bi].N > maxn) maxn = l[bi].N;
            byte[] ab = new byte[o.N]; float[] cf = new float[o.N]; byte[] mk = new byte[o.N];
            for (int i = 0; i < o.N; i++)
            {
                int e = 0; float t = 12;
                for (int k = 0; k < 8; k++)
                {
                    float a = r[8 * i + k];
                    e = (e << 1) | (a < 0 ? 1 : 0);
                    if (a == 0) mk[i] |= (byte)(1 << (7 - k));
                    if (Math.Abs(a) < t) t = Math.Abs(a);
                }
                ab[i] = (byte)e; cf[i] = t;
            }
            for (int p = 0; p < maxn; p++)
                for (int bi = 0; bi < o.NBlocks; bi++)
                    if (p < l[bi].N) { l[bi].Bytes[p] = ab[I]; l[bi].Conf[p] = cf[I]; l[bi].Masks[p] = mk[I]; I++; }
            int s = 0;
            for (int bi = 0; bi < o.NBlocks; bi++)
            {
                RsBlock e = l[bi];
                e.Offset = s;
                for (int t = 0; t < e.K; t++)
                    if (A.Length > 0 && s + t >= A.Length + 4)
                    {
                        e.Bytes[t] = (byte)(PK ? PADK(s + t) : 0);
                        e.Conf[t] = 12; e.Masks[t] = 0;
                    }
                s += e.K;
                for (int i = 0; i < e.N; i++) e.Order[i] = i;
                for (int i = 1; i < e.N; i++)
                {
                    int v = e.Order[i], j = i - 1;
                    while (j >= 0 && e.Conf[e.Order[j]] > e.Conf[v]) { e.Order[j + 1] = e.Order[j]; j--; }
                    e.Order[j + 1] = v;
                }
            }
            byte[] work = new byte[o.K + 8];
            void Try(RsBlock eb, int rc_)
            {
                if (eb.Tried[rc_]) return;
                eb.Tried[rc_] = true; cx.Attempts++;
                byte[] buf = new byte[256]; Array.Copy(eb.Bytes, buf, eb.N);
                int[] eras = new int[128]; for (int i = 0; i < rc_; i++) eras[i] = eb.Order[i];
                int corr = Foundations.RsDecode(buf, eb.N, eb.Nsym, eras, rc_, out _);
                if (corr >= 0)
                {
                    bool padok = true;
                    for (int t = 0; t < eb.K; t++)
                        if (eb.Offset + t >= A.Length + 4 && (PK ? PADK(eb.Offset + t) : 0) != buf[t]) { padok = false; break; }
                    if (padok)
                    {
                        cx.Valid++;
                        double sc = 0;
                        for (int i = 0; i < eb.N; i++) if (buf[i] != eb.Bytes[i]) sc += 0.02 + eb.Conf[i];
                        CandPush(eb, buf, corr, rc_, sc);
                    }
                }
            }
            bool done = false;
            for (int bi = 0; bi < o.NBlocks; bi++)
            {
                RsBlock e = l[bi];
                int prev = -1;
                for (int fi = 0; fi < 5; fi++)
                {
                    int v = (int)Math.Floor((double)e.Nsym * ((double)fi / 4.0) + 0.5);
                    if (v == prev) continue;
                    prev = v;
                    Try(e, v);
                    if (e.NCands != 0) break;
                }
            }
            if (D2Combine(cx, work)) done = true;
            if (!done)
            {
                for (int bi = 0; bi < o.NBlocks; bi++)
                {
                    RsBlock e = l[bi];
                    for (int r2 = 0; r2 <= e.Nsym; r2 += 2) Try(e, r2);
                }
                if (D2Combine(cx, work)) done = true;
            }
            if (!done && A.Size <= 1)
            {
                for (int bi = 0; bi < o.NBlocks; bi++)
                {
                    RsBlock t = l[bi];
                    if (BudgetCheck(err)) return -1;
                    byte[] rb = new byte[256];
                    int corr = Foundations.RsRecoverBits(t.Bytes, t.Masks, t.N, t.Nsym, rb, out _);
                    if (corr < 0) continue;
                    bool bad = false;
                    for (int e = 0; e < t.K; e++)
                        if (t.Offset + e >= A.Length + 4 && (PK ? PADK(t.Offset + e) : 0) != rb[e]) { bad = true; break; }
                    if (bad) continue;
                    bool dup = false;
                    for (int i = 0; i < t.NCands; i++) if (SameK(t.Cands[i].Data, rb, t.K)) { dup = true; break; }
                    if (!dup && t.NCands < 8)
                    {
                        RsCand c = t.Cands[t.NCands++];
                        Array.Copy(rb, c.Data, t.K);
                        c.Corrected = corr; c.Erasures = 0; c.Score = 0; c.Seq = t.CandSeq++;
                    }
                }
                if (D2Combine(cx, work)) done = true;
            }
            if (!done)
            {
                bool someEmpty = false;
                for (int bi = 0; bi < o.NBlocks; bi++) if (l[bi].NCands == 0) someEmpty = true;
                if (someEmpty) Set(err, "RS", "Error correction could not recover this image");
                else Set(err, "CRC", "Payload checksum did not pass");
                return -1;
            }
            int len = A.Length;
            outP.Bytes = cx.Found; outP.NBytes = len;
            outP.Header = A;
            outP.Corrected = cx.FCorrected; outP.Erasures = cx.FErasures;
            outP.Text = A.Type == 0 ? Encoding.UTF8.GetString(cx.Found, 0, len) : null;
            return 0;
        }

        private static int DA0(PrismHeader A, float[] r, PrismPayload outP, PrismErr err)
        {
            bool t = PadVote(A, r);
            if (DA2(A, r, t, outP, err) == 0) return 0;
            PrismErr e1 = Mk(err.Stage, err.Msg);
            if (DA2(A, r, !t, outP, err) == 0) return 0;
            Copy(e1, err);
            return -1;
        }

        private struct CdEnt { public PrismCell C; public int K; public int B; }

        private static int Plfb(PrismHeader h, float[] st, PrismPayload outP, PrismErr err)
        {
            PrismLayout l = Foundations.LayoutGet(h.Size);
            int N = l.Data.Length, m = h.Mode != 0 ? 1 : 3;
            CdEnt[] cd = new CdEnt[N];
            double cx = l.W / 2, cy = l.H / 2;
            for (int k = 0; k < N; k++)
            {
                double dx = l.Data[k].X - cx, dy = l.Data[k].Y - cy;
                cd[k].C = l.Data[k]; cd[k].K = k;
                cd[k].B = (int)Math.Floor(Math.Sqrt(dx * dx + dy * dy) / 3);
            }
            Array.Sort(cd, (p, q) => p.B != q.B ? q.B - p.B : p.K - q.K);
            float[] s2 = new float[N * m];
            for (int k = 0; k < N; k++)
            {
                int p = -1;
                for (int i = 0; i < N; i++) if (l.Data[i].Index == cd[k].C.Index) { p = i; break; }
                for (int j = 0; j < m; j++) s2[k * m + j] = st[p * m + j];
            }
            int n1 = (int)Math.Floor((double)N * 0.12);
            double ga = 0, gc = 0; long gb = 0, gd = 0;
            for (int k = 0; k < N; k++)
            {
                double v = 0;
                for (int j = 0; j < m; j++) v += Math.Abs((double)s2[k * m + j]);
                if (k >= N - n1) { ga += v; gb++; }
                else if (k < N / 2) { gc += v; gd++; }
            }
            if (ga / (double)gb > (0.9 * gc) / (double)gd) { Set(err, "logo", "center-distance gate"); return -1; }
            double[] fr = { 0.1, 0.18, 0.26, 0.34 };
            PrismErr last = Mk(err.Stage, err.Msg);
            for (int fi = 0; fi < 4; fi++)
            {
                float[] s3 = (float[])s2.Clone();
                for (int k = (int)Math.Floor((double)N * (1 - fr[fi])); k < N; k++)
                    for (int j = 0; j < m; j++) s3[k * m + j] = 0;
                if (DA0(h, s3, outP, err) == 0) return 0;
                last = Mk(err.Stage, err.Msg);
            }
            Copy(last, err);
            return -1;
        }

        public static int DecodeStream(PrismHeader h, float[] st, PrismPayload outP, PrismErr err)
        {
            if (DA0(h, st, outP, err) == 0) return 0;
            PrismErr e1 = Mk(err.Stage, err.Msg);
            if (Flags.NoLogo == 0) { if (Plfb(h, st, outP, err) == 0) return 0; }
            Copy(e1, err);
            return -1;
        }

        private static int WA(PrismClassify A, float[] stream, PrismPayload outP, PrismErr err)
        {
            PrismErr last = null;
            int nh = A.NHeaders != 0 ? A.NHeaders : 1;
            for (int ri = 0; ri < nh; ri++)
            {
                PrismHeader r = A.NHeaders != 0 ? A.Headers[ri] : A.Header;
                if (BudgetCheck(err)) return -1;
                for (int o = 0; o < 2; o++)
                {
                    float[] a = stream;
                    if (o != 0)
                    {
                        PrismRng g = default; Foundations.RngSeed(ref g, 49374);
                        float[] white = new float[A.NStream];
                        for (int i = 0; i < A.NStream; i++) white[i] = Foundations.RngNext(ref g) < 0.5 ? -stream[i] : stream[i];
                        a = white;
                    }
                    if (DecodeStream(r, a, outP, err) == 0) { outP.Variant = o != 0 ? "generator-whitened" : "original"; return 0; }
                    last = Mk(err.Stage, err.Msg);
                }
            }
            if (last != null) Copy(last, err);
            else Set(err, "header", "Header checksum did not pass");
            return -1;
        }

        public static int DecodeClass(PrismClassify A, PrismPayload outP, PrismErr err)
        {
            if (A.MixDecoded != null)
            {
                PrismPayload m = A.MixDecoded;
                outP.Bytes = (byte[])m.Bytes.Clone(); outP.NBytes = m.NBytes; outP.Text = m.Text; outP.Header = m.Header;
                outP.Corrected = m.Corrected; outP.Erasures = m.Erasures; outP.Variant = m.Variant;
                return 0;
            }
            PrismErr t = Mk("", "");
            if (WA(A, A.Stream, outP, t) == 0) return 0;
            bool skipGlare = A.NGlare == 0 || A.KnownMatch < 0.85;
            if (skipGlare) Copy(t, err);
            else
            {
                if (BudgetCheck(err)) return -1;
                float[] r = new float[A.NStream];
                Array.Copy(A.Stream, r, A.NStream);
                double[] llr = new double[3];
                for (int i = 0; i < A.NGlare; i++)
                {
                    Classify.LlrBits(A.GlareSamples[i].Cv, 0, A.Sigma, 0, llr);
                    for (int j = 0; j < 3; j++)
                    {
                        int at = A.GlareSamples[i].At + j;
                        if (at >= 0 && at < A.NStream) r[at] = (float)(0.001 * llr[j]);
                    }
                }
                if (WA(A, r, outP, t) == 0) return 0;
            }
            if (A.NExtGlare == 0 || A.KnownMatch < 0.85) { Copy(t, err); return -1; }
            if (BudgetCheck(err)) return -1;
            {
                float[] r = new float[A.NStream];
                Array.Copy(A.Stream, r, A.NStream);
                for (int i = 0; i < A.NExtGlare; i++)
                    for (int j = 0; j < 3; j++)
                    {
                        int at = A.ExtGlare[i] + j;
                        if (at >= 0 && at < A.NStream) r[at] = 0;
                    }
                if (WA(A, r, outP, t) == 0) return 0;
            }
            Copy(t, err);
            return -1;
        }
    }
}
