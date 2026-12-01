// PrismFoundations.cs - GF(256), Reed-Solomon, bit-erasure RS, rng, crc,
// bit writer, layout / capacity / header. Transliterated from the verified C
// port (ports/c/reader/prism_foundations.c), which is bit-exact vs the live
// JS reader.
using System;

namespace Prism.Reader
{
    internal enum Role { Data = 0, Gap = 1, Ring = 2, Pilot = 3, Header = 4 }

    internal sealed class PrismCell
    {
        public int I, J;          // col, row
        public double X, Y;       // lattice position
        public int Role;
        public int Symbol;        // gap=8, ring=(5j+3i)%8, pilot=(2pi+3pj)%9, data=-1
        public double Pi, Pj;     // pilot lattice coords (fractional on non-pilot cells)
        public int Index;         // position in Cells[]
        public int Header;        // header bit index 0..71, else -1
    }

    internal sealed class PrismLayout
    {
        public int Size, C, R;
        public double W, H;
        public PrismCell[] Cells;
        public PrismCell[] Headers;   // 72
        public PrismCell[] Data;      // post-header, shuffled
        public PrismCell[] Known;     // ring+pilot, scan order
    }

    internal struct PrismBlock { public int N, Nsym, K; }

    internal sealed class PrismCapacity
    {
        public int N;             // total stream bytes
        public int NBlocks;
        public PrismBlock[] Blocks = new PrismBlock[32];
        public int K;             // sum k
        public int Payload;       // k - 4
    }

    internal struct PrismRng { public uint S; }

    internal static class Foundations
    {
        public const double SQRT3 = 1.7320508075688772;
        public const double Q = 3.0 * SQRT3;

        public static readonly int[,] Sizes = { { 21, 24 }, { 29, 33 }, { 41, 47 }, { 57, 66 }, { 81, 94 }, { 113, 130 } };

        /* ================= GF(256) ================= */
        private static readonly byte[] EXP = new byte[512];
        private static readonly byte[] LOG = new byte[256];
        private static bool gfReady;
        private static void GfInit()
        {
            if (gfReady) return;
            int qq = 1;
            for (int A = 0; A < 255; A++)
            {
                EXP[A] = (byte)qq; LOG[qq] = (byte)A; qq <<= 1; if ((qq & 256) != 0) qq ^= 285;
            }
            for (int A = 255; A < 512; A++) EXP[A] = EXP[A - 255];
            gfReady = true;
        }
        public static byte GfMul(byte A, byte e) { GfInit(); return (A != 0 && e != 0) ? EXP[LOG[A] + LOG[e]] : (byte)0; }
        public static byte GfDiv(byte A, byte e) { GfInit(); return A != 0 ? EXP[(LOG[A] + 255 - LOG[e]) % 255] : (byte)0; }
        public static byte GfPeval(byte[] p, int n, byte x)
        {
            byte t = 0;
            for (int r = n - 1; r >= 0; r--) t = (byte)(GfMul(t, x) ^ p[r]);
            return t;
        }
        public static void GfPolyMul(byte[] a, int na, byte[] b, int nb, byte[] outBuf)
        {
            for (int r = 0; r < na; r++)
                for (int o = 0; o < nb; o++) outBuf[r + o] ^= GfMul(a[r], b[o]);
        }

        /* generator polynomial cache: gen[e] has e+1 coeffs */
        private static readonly byte[][] genCache = new byte[65][];
        private static byte[] RsGen(int e)
        {
            GfInit();
            if (genCache[e] != null) return genCache[e];
            byte[] cur = new byte[66]; cur[0] = 1;
            int nc = 1;
            for (int A = 0; A < e; A++)
            {
                byte[] nxt = new byte[nc + 1];
                byte[] f2 = { 1, EXP[A] };
                GfPolyMul(cur, nc, f2, 2, nxt);
                cur = new byte[66];
                Array.Copy(nxt, cur, nc + 1); nc++;
            }
            byte[] g = new byte[nc];
            Array.Copy(cur, g, nc);
            genCache[e] = g;
            return g;
        }
        public static void RsEncode(byte[] msg, int len, int e, byte[] outBuf)
        {
            byte[] g = RsGen(e);
            Array.Clear(outBuf, 0, len + e);
            Array.Copy(msg, outBuf, len);
            for (int i = 0; i < len; i++)
            {
                byte A = outBuf[i];
                if (A != 0) for (int o = 1; o <= e; o++) outBuf[i + o] ^= GfMul(g[o], A);
            }
            Array.Copy(msg, outBuf, len);
        }
        public static void RsSyndromes(byte[] cw, int len, int e, byte[] outBuf)
        {
            GfInit();
            for (int r = 0; r < e; r++)
            {
                byte acc = 0;
                for (int t = 0; t < len; t++) acc = (byte)(GfMul(acc, EXP[r]) ^ cw[t]);
                outBuf[r] = acc;
            }
        }

        /* Berlekamp-Massey on Forney syndromes i[0..ni); writes locator (len r+1) into outBuf, returns r */
        private static int RsBm(byte[] i, int ni, byte[] outBuf)
        {
            byte[] e2 = new byte[130], t2 = new byte[130];
            e2[0] = t2[0] = 1;
            int r = 0, o = 1;
            byte a = 1;
            for (int i2 = 0; i2 < ni; i2++)
            {
                byte g = i[i2];
                for (int t = 1; t <= r; t++) g ^= GfMul(e2[t], i[i2 - t]);
                if (g == 0) { o++; continue; }
                byte[] l = (byte[])e2.Clone();
                byte I = GfDiv(g, a);
                for (int A = 0; A + o < ni + 1; A++) e2[A + o] ^= GfMul(I, t2[A]);
                if (2 * r <= i2) { r = i2 + 1 - r; t2 = l; a = g; o = 1; }
                else o++;
            }
            Array.Copy(e2, outBuf, r + 1);
            return r;
        }

        /* returns corrected count, or -1 with err set */
        public static int RsDecode(byte[] r, int n, int e, int[] eras, int nEras, out string err)
        {
            err = null;
            GfInit();
            byte[] o = new byte[130];
            RsSyndromes(r, n, e, o);
            bool allzero = true;
            for (int i = 0; i < e; i++) if (o[i] != 0) { allzero = false; break; }
            if (allzero) return 0;
            if (nEras > e) { err = "Too many erasures"; return -1; }
            byte[] a = new byte[130]; int na = 1; a[0] = 1;
            byte[] i_ = new byte[130]; int ni = e;
            Array.Copy(o, i_, e);
            for (int q = 0; q < nEras; q++)
            {
                int A = eras[q];
                if (A < 0 || A >= n) { err = "Erasure index"; return -1; }
                byte er = EXP[n - 1 - A];
                byte[] f2 = { 1, er }, nxt = new byte[130];
                GfPolyMul(a, na, f2, 2, nxt);
                Array.Copy(nxt, a, na + 1); na++;
                for (int A2 = 0; A2 < ni - 1; A2++) i_[A2] = (byte)(GfMul(i_[A2], er) ^ i_[A2 + 1]);
                ni--;
            }
            byte[] g = new byte[130];
            int deg = RsBm(i_, ni, g);
            if (2 * deg + nEras > e) { err = "RS correction limit"; return -1; }
            byte[] l = new byte[300]; /* l = c(a, g) */
            GfPolyMul(a, na, g, deg + 1, l);
            int nl = na + deg;
            int[] I = new int[300]; int nI = 0;
            for (int A = 0; A < n; A++)
            {
                int ev = n - 1 - A;
                if (0 == GfPeval(l, nl, EXP[(255 - ev) % 255])) I[nI++] = A;
            }
            if (nI != nl - 1) { err = "RS roots"; return -1; }
            byte[] h2 = new byte[300]; /* c(o, l).slice(0, e) */
            {
                byte[] tmp = new byte[400];
                GfPolyMul(o, e, l, nl, tmp);
                Array.Copy(tmp, h2, e < tmp.Length ? e : tmp.Length);
            }
            byte[] dv = new byte[300]; int ndv = nl - 1 > 1 ? nl - 1 : 1;
            for (int A = 1; A < nl; A += 2) dv[A - 1] = l[A];
            for (int q = 0; q < nI; q++)
            {
                int A = I[q];
                int ev = n - 1 - A;
                byte t_ = EXP[ev], o_ = EXP[(255 - ev) % 255];
                byte num = GfMul(t_, GfPeval(h2, e, o_));
                byte den = GfPeval(dv, ndv, o_);
                if (den == 0) { err = "GF division by zero"; return -1; }
                r[A] ^= GfDiv(num, den);
            }
            RsSyndromes(r, n, e, o);
            for (int i = 0; i < e; i++) if (o[i] != 0) { err = "RS syndrome check"; return -1; }
            return nI;
        }

        public static int RsRecoverBits(byte[] A, byte[] mask, int n, int t, byte[] outBuf, out string err)
        {
            err = null;
            GfInit();
            byte[] o = new byte[600];
            Array.Copy(A, o, n);
            int[] aPos = new int[2100], aBit = new int[2100];
            int ni = 0;
            for (int i = 0; i < n; i++)
            {
                o[i] &= (byte)~mask[i];
                for (int e = 0; e < 8; e++) if ((mask[i] & (1 << e)) != 0) { aPos[ni] = i; aBit[ni] = e; ni++; }
            }
            int limit = 8 * t < 512 ? 8 * t : 512;
            if (ni == 0 || ni > limit) { err = "Bit erasure count"; return -1; }
            int rows = 8 * t;
            int W = (ni + 1 + 31) / 32;
            uint[] g = new uint[rows * W];
            byte[] l = new byte[130];
            RsSyndromes(o, n, t, l);
            for (int A2 = 0; A2 < t; A2++)
            {
                for (int e = 0; e < 8; e++)
                    if ((l[A2] & (1 << e)) != 0) g[(8 * A2 + e) * W + (ni >> 5)] |= 1u << (31 & ni);
                for (int e = 0; e < ni; e++)
                {
                    byte coef = GfMul((byte)(1 << aBit[e]), EXP[(A2 * (n - 1 - aPos[e])) % 255]);
                    for (int r2 = 0; r2 < 8; r2++)
                        if ((coef & (1 << r2)) != 0) g[(8 * A2 + r2) * W + (e >> 5)] |= 1u << (31 & e);
                }
            }
            int I = 0; int[] h = new int[520];
            for (int A2 = 0; A2 < ni; A2++)
            {
                int t2 = I;
                for (; t2 < rows && ((g[t2 * W + (A2 >> 5)] >> (31 & A2)) & 1) == 0;) t2++;
                if (t2 == rows) { err = "Ambiguous bit erasures"; return -1; }
                for (int w = 0; w < W; w++) { uint tmp = g[t2 * W + w]; g[t2 * W + w] = g[I * W + w]; g[I * W + w] = tmp; }
                for (int e2 = I + 1; e2 < rows; e2++)
                    if (((g[e2 * W + (A2 >> 5)] >> (31 & A2)) & 1) != 0)
                        for (int w = A2 >> 5; w < W; w++) g[e2 * W + w] ^= g[I * W + w];
                h[I] = A2; I++;
            }
            for (int A2 = I; A2 < rows; A2++)
                if (((g[A2 * W + (ni >> 5)] >> (31 & ni)) & 1) != 0) { err = "Inconsistent bit erasures"; return -1; }
            byte[] n_ = new byte[520];
            for (int A2 = I - 1; A2 >= 0; A2--)
            {
                int e = h[A2];
                int t2 = (int)((g[A2 * W + (ni >> 5)] >> (31 & ni)) & 1);
                for (int r2 = e + 1; r2 < ni; r2++)
                    if (((g[A2 * W + (r2 >> 5)] >> (31 & r2)) & 1) != 0) t2 ^= n_[r2];
                n_[e] = (byte)t2;
            }
            for (int A2 = 0; A2 < ni; A2++) if (n_[A2] != 0) o[aPos[A2]] |= (byte)(1 << aBit[A2]);
            RsSyndromes(o, n, t, l);
            for (int i = 0; i < t; i++) if (l[i] != 0) { err = "Bit erasure syndrome check"; return -1; }
            Array.Copy(o, outBuf, n);
            int corr = 0;
            for (int i = 0; i < n; i++) if (o[i] != A[i]) corr++;
            return corr;
        }

        /* ================= rng ================= */
        public static void RngSeed(ref PrismRng r, uint seed) { r.S = seed; }
        private static int Imul32(int a, int b) { unchecked { return (int)((uint)a * (uint)b); } }
        public static double RngNext(ref PrismRng r)
        {
            unchecked
            {
                int A = (int)r.S;
                A = (int)((uint)A + 1831565813u);
                r.S = (uint)A;
                int e = Imul32(A ^ (int)((uint)A >> 15), 1 | A);
                e = (int)((uint)(e + Imul32(e ^ (int)((uint)e >> 7), 61 | e)) ^ (uint)e);
                return (double)(uint)(e ^ (int)((uint)e >> 14)) / 4294967296.0;
            }
        }

        /* ================= crc ================= */
        private static readonly uint[] CRC32T = new uint[256];
        private static bool crcReady;
        private static void CrcInit()
        {
            if (crcReady) return;
            for (int e = 0; e < 256; e++)
            {
                uint v = (uint)e;
                for (int A = 0; A < 8; A++) v = (v & 1) != 0 ? (3988292384u ^ (v >> 1)) : (v >> 1);
                CRC32T[e] = v;
            }
            crcReady = true;
        }
        public static uint Crc32Bytes(byte[] p, int n)
        {
            CrcInit();
            uint e = 4294967295u;
            for (int t = 0; t < n; t++) e = CRC32T[(int)(255 & (e ^ p[t]))] ^ (e >> 8);
            return 4294967295u ^ e;
        }
        public static int Crc4Bits(byte[] bits, int n)
        {
            int e = 0;
            for (int t = 0; t < n; t++)
            {
                int A = ((e >> 3) & 1) ^ bits[t];
                e = (e << 1) & 15;
                if (A != 0) e ^= 3;
            }
            return e;
        }
        public static void BitsPush(byte[] bits, ref int n, uint v, int nbits)
        {
            for (int r = nbits - 1; r >= 0; r--) bits[n++] = (byte)((v >> r) & 1);
        }

        /* ================= layout / capacity / header ================= */
        private static readonly PrismLayout[] LAY = new PrismLayout[6];
        public static PrismLayout LayoutGet(int size)
        {
            if (LAY[size] != null) return LAY[size];
            PrismLayout L = new PrismLayout();
            int C = Sizes[size, 0], R = Sizes[size, 1];
            double r = SQRT3;
            int n = C * R;
            L.Cells = new PrismCell[n];
            for (int q = 0; q < n; q++) L.Cells[q] = new PrismCell();
            PrismCell[] scanData = new PrismCell[n];
            int nScan = 0, nKnown = 0;
            for (int A = 0; A < R; A++)
                for (int a = 0; a < C; a++)
                {
                    PrismCell s = L.Cells[A * C + a];
                    int role = (int)Reader.Role.Data, sym = -1;
                    double h2 = (a - 2) / 5.0, n2 = (A - 2) / 5.0;
                    if (A <= 2 && a <= 2) { role = (int)Reader.Role.Gap; sym = 8; }
                    else if (0 == A || A == R - 1 || 0 == a || a == C - 1) { role = (int)Reader.Role.Ring; sym = (5 * A + 3 * a) % 8; }
                    else if (a % 5 == 2 && A % 5 == 2) { role = (int)Reader.Role.Pilot; sym = (2 * (int)h2 + 3 * (int)n2) % 9; }
                    s.I = a; s.J = A;
                    s.X = r * (a + 0.5 + 0.5 * (1 & A));
                    s.Y = 1 + 1.5 * A;
                    s.Role = role; s.Symbol = sym; s.Pi = h2; s.Pj = n2;
                    s.Index = A * C + a; s.Header = -1;
                    if (role == (int)Reader.Role.Data) scanData[nScan++] = s;
                    else if (role != (int)Reader.Role.Gap) nKnown++;
                }
            L.Headers = new PrismCell[72];
            for (int A = 0; A < 72; A++)
            {
                PrismCell e = scanData[(int)Math.Floor(((A + 0.5) * nScan) / 72.0)];
                e.Role = (int)Reader.Role.Header; e.Header = A;
                L.Headers[A] = e;
            }
            int nData = 0;
            for (int q = 0; q < nScan; q++) if (scanData[q].Role == (int)Reader.Role.Data) nData++;
            L.Data = new PrismCell[nData];
            nData = 0;
            for (int q = 0; q < nScan; q++) if (scanData[q].Role == (int)Reader.Role.Data) L.Data[nData++] = scanData[q];
            /* Fisher-Yates with rng(24301 ^ size) */
            PrismRng rng = default; RngSeed(ref rng, (uint)(24301 ^ size));
            for (int A = L.Data.Length - 1; A > 0; A--)
            {
                int e = (int)Math.Floor(RngNext(ref rng) * (A + 1));
                PrismCell tmp = L.Data[A]; L.Data[A] = L.Data[e]; L.Data[e] = tmp;
            }
            L.Known = new PrismCell[nKnown];
            nKnown = 0;
            for (int A = 0; A < R; A++)
                for (int a = 0; a < C; a++)
                {
                    PrismCell s = L.Cells[A * C + a];
                    if (s.Role == (int)Reader.Role.Ring || s.Role == (int)Reader.Role.Pilot) L.Known[nKnown++] = s;
                }
            L.Size = size; L.C = C; L.R = R;
            L.W = r * (C + 0.5);
            L.H = 2 + 1.5 * (R - 1);
            LAY[size] = L;
            return L;
        }

        public static void CapacityGet(int size, int ecc, int mode, PrismCapacity outCap)
        {
            PrismLayout L = LayoutGet(size);
            double[] FRAC = { 0.1, 0.2, 0.3, 0.4 };
            int o = (int)Math.Floor((L.Data.Length * (mode != 0 ? 1 : 3)) / 8.0);
            int a = (o + 254) / 255;
            outCap.N = o; outCap.NBlocks = a; outCap.K = 0;
            for (int A = 0; A < a; A++)
            {
                int t = o / a + (A < o % a ? 1 : 0);
                int ns = 2 * (int)Math.Floor(t * FRAC[ecc] / 2.0 + 0.5);
                if (ns < 4) ns = 4;
                outCap.Blocks[A].N = t; outCap.Blocks[A].Nsym = ns; outCap.Blocks[A].K = t - ns;
                outCap.K += t - ns;
            }
            outCap.Payload = outCap.K - 4 > 0 ? outCap.K - 4 : 0;
        }

        public static void HeaderBits(int size, int ecc, int mode, int type, int len, byte[] outBuf)
        {
            int n = 0;
            BitsPush(outBuf, ref n, (uint)size, 3);
            BitsPush(outBuf, ref n, (uint)ecc, 2);
            BitsPush(outBuf, ref n, (uint)mode, 1);
            BitsPush(outBuf, ref n, (uint)type, 1);
            BitsPush(outBuf, ref n, (uint)len, 13);
            int c = Crc4Bits(outBuf, n);
            BitsPush(outBuf, ref n, (uint)c, 4);
        }
    }
}
