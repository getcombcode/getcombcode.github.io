// PrismImage.cs - frame, sampling, Lab palette, homography, hypothesis
// scoring, quad refinement. Transliterated from the verified C port
// (ports/c/reader/prism_image.c), bit-exact vs the live JS reader.
using System;

namespace Prism.Reader
{
    internal sealed class PrismFrame
    {
        public int W, H;
        public float[] P;         // interleaved RGB, linear
        public byte[] Image;      // original RGBA
    }

    internal sealed class PrismMap
    {
        public double[] H = new double[8];
        public int HasWarp;
        public double WarpW, WarpH;
        public double[] WarpP = new double[10];
        public void CopyFrom(PrismMap o)
        {
            Array.Copy(o.H, H, 8);
            HasWarp = o.HasWarp; WarpW = o.WarpW; WarpH = o.WarpH;
            Array.Copy(o.WarpP, WarpP, 10);
        }
    }

    internal static class Image
    {
        /* sRGB linearize table (N), float32 storage like the JS Float32Array */
        private static readonly float[] LIN = new float[256];
        private static bool linReady;
        public static double LinSPub(double A) { return LinS(A); }
        private static double LinS(double A) { return A <= 0.04045 ? A / 12.92 : JsMath.Pow((A + 0.055) / 1.055, 2.4); }
        public static double SrgbQ(double A) { return A <= 0.0031308 ? 12.92 * A : 1.055 * JsMath.Pow(A, 1 / 2.4) - 0.055; }

        private static void LinInit()
        {
            if (linReady) return;
            for (int i = 0; i < 256; i++) LIN[i] = (float)LinS(i / 255.0);
            linReady = true;
        }

        /* 7-point stencil: center + 6 hex at 0.45, exact V8/fdlibm doubles */
        private static readonly double[,] STEN = new double[7, 2];
        private static bool stenReady;
        private static void StenInit()
        {
            if (stenReady) return;
            long[] bits = {
                0x3fdccccccccccccdL, 0x0000000000000000L,
                0x3fcccccccccccccfL, 0x3fd8f1083782ab66L,
                unchecked((long)0xbfccccccccccccc9UL), 0x3fd8f1083782ab67L,
                unchecked((long)0xbfdccccccccccccdUL), 0x3c8fc4ab28be3f40L,
                unchecked((long)0xbfccccccccccccd4UL), unchecked((long)0xbfd8f1083782ab65UL),
                0x3fcccccccccccccfL, unchecked((long)0xbfd8f1083782ab66UL),
            };
            for (int i = 0; i < 6; i++) { STEN[i + 1, 0] = BitConverter.Int64BitsToDouble(bits[2 * i]); STEN[i + 1, 1] = BitConverter.Int64BitsToDouble(bits[2 * i + 1]); }
            stenReady = true;
        }

        public static PrismFrame FrameCreate(int w, int h, byte[] rgba)
        {
            LinInit(); StenInit();
            PrismFrame f = new PrismFrame { W = w, H = h, Image = rgba };
            f.P = new float[w * h * 3];
            int e = 0;
            for (int A = 0; A < w * h * 4; A += 4)
            {
                f.P[e++] = LIN[rgba[A]];
                f.P[e++] = LIN[rgba[A + 1]];
                f.P[e++] = LIN[rgba[A + 2]];
            }
            return f;
        }
        public static void LinDump(float[] outBuf) { LinInit(); Array.Copy(LIN, outBuf, 256); }
        public static void StencilGet(double[,] outBuf) { StenInit(); Array.Copy(STEN, outBuf, 14); }

        public static void FrameSample(PrismFrame A, double t, double r, double[] outBuf)
        {
            if (t < 0 || r < 0 || t >= A.W - 1 || r >= A.H - 1) { outBuf[0] = outBuf[1] = outBuf[2] = 1; return; }
            int o = (int)Math.Floor(t), a = (int)Math.Floor(r);
            double i = t - o, g = r - a;
            int l = 3 * (a * A.W + o);
            float[] p = A.P;
            outBuf[0] = (p[l + 0] * (1 - i) + p[l + 3] * i) * (1 - g) + (p[l + 3 * A.W + 0] * (1 - i) + p[l + 3 * A.W + 3] * i) * g;
            outBuf[1] = (p[l + 1] * (1 - i) + p[l + 4] * i) * (1 - g) + (p[l + 3 * A.W + 1] * (1 - i) + p[l + 3 * A.W + 4] * i) * g;
            outBuf[2] = (p[l + 2] * (1 - i) + p[l + 5] * i) * (1 - g) + (p[l + 3 * A.W + 2] * (1 - i) + p[l + 3 * A.W + 5] * i) * g;
        }

        private static double MedianN(double[] A, int n) { Array.Sort(A, 0, n); return A[n >> 1]; }
        /* O(): NaN check on first 7 then insertion sort median */
        private static double MedianO(double[] A, int n)
        {
            bool nan = false;
            for (int i = 0; i < 7 && i < n; i++) if (A[i] != A[i]) { nan = true; break; }
            if (nan) return MedianN(A, n);
            for (int e = 1; e < n; e++)
            {
                double t = A[e];
                int r = e - 1;
                for (; r >= 0 && A[r] > t;) { A[r + 1] = A[r]; r--; }
                A[r + 1] = t;
            }
            return A[n >> 1];
        }

        public static void MapPoint(PrismMap A, double t, double r, out double ox, out double oy)
        {
            if (A.HasWarp != 0)
            {
                double i = (2 * t) / A.WarpW - 1, g = (2 * r) / A.WarpH - 1;
                double[] a = A.WarpP;
                t += (1 - i * i) * (a[0] + a[1] * g) + a[2] * (1 - g * g) + a[6] * i * (1 - i * i) + a[8] * i * (1 - g * g);
                r += (1 - g * g) * (a[3] + a[4] * i) + a[5] * (1 - i * i) + a[7] * g * (1 - i * i) + a[9] * g * (1 - g * g);
            }
            double o = A.H[6] * t + A.H[7] * r + 1;
            ox = (A.H[0] * t + A.H[1] * r + A.H[2]) / o;
            oy = (A.H[3] * t + A.H[4] * r + A.H[5]) / o;
        }

        /* W(): Gauss-Jordan with partial pivot; returns 0 ok */
        public static int SolveN(int n, double[] A /* n rows of n */, double[] e, double[] outBuf)
        {
            double[] r = new double[n * (n + 1)];
            for (int i = 0; i < n; i++) { Array.Copy(A, i * n, r, i * (n + 1), n); r[i * (n + 1) + n] = e[i]; }
            for (int A2 = 0; A2 < n; A2++)
            {
                int e2 = A2;
                for (int o = A2 + 1; o < n; o++) if (Math.Abs(r[o * (n + 1) + A2]) > Math.Abs(r[e2 * (n + 1) + A2])) e2 = o;
                if (Math.Abs(r[e2 * (n + 1) + A2]) < 1e-10) return -1;
                if (e2 != A2) for (int k = 0; k <= n; k++) { double tmp = r[A2 * (n + 1) + k]; r[A2 * (n + 1) + k] = r[e2 * (n + 1) + k]; r[e2 * (n + 1) + k] = tmp; }
                double piv = r[A2 * (n + 1) + A2];
                for (int e3 = A2; e3 <= n; e3++) r[A2 * (n + 1) + e3] /= piv;
                for (int e3 = 0; e3 < n; e3++)
                    if (e3 != A2)
                    {
                        piv = r[e3 * (n + 1) + A2];
                        for (int a = A2; a <= n; a++) r[e3 * (n + 1) + a] -= piv * r[A2 * (n + 1) + a];
                    }
            }
            for (int i = 0; i < n; i++) outBuf[i] = r[i * (n + 1) + n];
            return 0;
        }

        public static int Homography(double[,] A, double[,] e, PrismMap outMap)
        {
            double[] t = new double[8 * 8], r = new double[8];
            for (int o = 0; o < 4; o++)
            {
                double a = A[o, 0], i = A[o, 1], g = e[o, 0], l = e[o, 1];
                double[] row0 = { a, i, 1, 0, 0, 0, -g * a, -g * i };
                double[] row1 = { 0, 0, 0, a, i, 1, -l * a, -l * i };
                Array.Copy(row0, 0, t, o * 16, 8);
                Array.Copy(row1, 0, t, o * 16 + 8, 8);
                r[o * 2] = g; r[o * 2 + 1] = l;
            }
            return SolveN(8, t, r, outMap.H);
        }

        public static void CornersOf(PrismLayout l, double[,] outBuf)
        {
            outBuf[0, 0] = 0; outBuf[0, 1] = 0;
            outBuf[1, 0] = l.W; outBuf[1, 1] = 0;
            outBuf[2, 0] = l.W; outBuf[2, 1] = l.H;
            outBuf[3, 0] = 0; outBuf[3, 1] = l.H;
        }

        public static int KnownSymbol(PrismCell A, int e)
        {
            if (e != 0) return (A.Role == (int)Role.Ring || (A.Pi + A.Pj) % 2.0 == 0.0) ? 0 : 8;
            return A.Symbol;
        }

        /* palette: 9 hex colors, linear + Lab */
        private static readonly double[,] PAL = new double[9, 3];
        private static readonly double[,] LAB = new double[9, 3];
        private static readonly string[] HEX = { "#1B1B1B", "#2E5BFF", "#00B8D9", "#2DB35A", "#F5C518", "#F77F00", "#D7263D", "#B5179E", "#FFFFFF" };

        public static void LabOf(double[] A, double[] outBuf)
        {
            double e = (0.4124564 * A[0] + 0.3575761 * A[1] + 0.1804375 * A[2]) / 0.95047;
            double t = 0.2126729 * A[0] + 0.7151522 * A[1] + 0.0721750 * A[2];
            double r = (0.0193339 * A[0] + 0.1191920 * A[1] + 0.9503041 * A[2]) / 1.08883;
            double fo;
            e = e > 0.008856 ? JsMath.Cbrt(e) : 7.787 * e + 16.0 / 116;
            fo = t > 0.008856 ? JsMath.Cbrt(t) : 7.787 * t + 16.0 / 116;
            r = r > 0.008856 ? JsMath.Cbrt(r) : 7.787 * r + 16.0 / 116;
            outBuf[0] = 116 * fo - 16;
            outBuf[1] = 500 * (e - fo);
            outBuf[2] = 200 * (fo - r);
        }
        public static double LabDist2(double[] A, double[] e)
        {
            return (A[0] - e[0]) * (A[0] - e[0]) + (A[1] - e[1]) * (A[1] - e[1]) + (A[2] - e[2]) * (A[2] - e[2]);
        }
        private static bool palReady;
        public static void PalInit()
        {
            if (palReady) return;
            LinInit();
            for (int i = 0; i < 9; i++)
            {
                for (int c = 0; c < 3; c++)
                {
                    int v = Convert.ToInt32(HEX[i].Substring(1 + 2 * c, 2), 16);
                    PAL[i, c] = LinS(v / 255.0);
                }
                double[] rgb = { PAL[i, 0], PAL[i, 1], PAL[i, 2] };
                double[] lab = new double[3];
                LabOf(rgb, lab);
                LAB[i, 0] = lab[0]; LAB[i, 1] = lab[1]; LAB[i, 2] = lab[2];
            }
            palReady = true;
        }

        public static void PalDump(double[,] pal, double[,] lab) { PalInit(); Array.Copy(PAL, pal, 27); Array.Copy(LAB, lab, 27); }

        public static int NearestSym(double[] A, int e, out double d)
        {
            PalInit();
            double[] t = new double[3];
            LabOf(A, t);
            int r = -1;
            double o = double.PositiveInfinity;
            for (int A2 = 0; A2 < 9; A2++)
            {
                if (e != 0 && 0 != A2 && 8 != A2) continue;
                double[] labRow = { LAB[A2, 0], LAB[A2, 1], LAB[A2, 2] };
                double a = LabDist2(t, labRow);
                if (a < o) { o = a; r = A2; }
            }
            d = Math.Sqrt(o);
            return r;
        }

        public static void SampleCellEx(PrismFrame A, PrismMap e, PrismCell t, double[] r, double mdx, double mdy, int a, double[] outBuf)
        {
            StenInit();
            if (a != 0)
            {
                MapPoint(e, t.X + STEN[0, 0], t.Y + STEN[0, 1], out double x, out double y);
                double[] s = new double[3];
                FrameSample(A, x + mdx, y + mdy, s);
                outBuf[0] = s[0] / r[0]; outBuf[1] = s[1] / r[1]; outBuf[2] = s[2] / r[2];
                return;
            }
            double[,] g = new double[3, 7];
            for (int o = 0; o < 7; o++)
            {
                MapPoint(e, t.X + STEN[o, 0], t.Y + STEN[o, 1], out double x, out double y);
                double[] l = new double[3];
                FrameSample(A, x + mdx, y + mdy, l);
                for (int c = 0; c < 3; c++) g[c, o] = l[c] / r[c];
            }
            for (int c = 0; c < 3; c++)
            {
                double[] col = new double[7];
                for (int o = 0; o < 7; o++) col[o] = g[c, o];
                outBuf[c] = MedianO(col, 7);
            }
        }

        public static void SampleCell(PrismFrame A, PrismMap e, PrismCell t, double[] r, int a, double[] outBuf)
        {
            SampleCellEx(A, e, t, r, 0, 0, a, outBuf);
        }

        public static void WhiteBalance(PrismFrame A, PrismMap e, PrismLayout t, double[] outBuf)
        {
            double[][] r = { new double[96], new double[96], new double[96] };
            int[] n = { 0, 0, 0 };
            for (int o = 0; o < 24; o++)
            {
                double a = (o + 0.5) / 24.0;
                double[,] pts = { { a * t.W, -2.5 }, { a * t.W, t.H + 2.5 }, { -2.5, a * t.H }, { t.W + 2.5, a * t.H } };
                for (int q = 0; q < 4; q++)
                {
                    MapPoint(e, pts[q, 0], pts[q, 1], out double x, out double y);
                    if (x < 0 || y < 0 || x >= A.W - 1 || y >= A.H - 1) continue;
                    double[] s = new double[3];
                    FrameSample(A, x, y, s);
                    for (int c = 0; c < 3; c++) r[c][n[c]++] = s[c];
                }
            }
            for (int c = 0; c < 3; c++)
            {
                double m = n[c] != 0 ? MedianN(r[c], n[c]) : 1.0;
                outBuf[c] = m > 0.08 ? m : 0.08;
            }
        }

        public static void HypothesisScore(PrismFrame A, PrismMap t, PrismLayout r, int o, double[] a, int i, out double cost, out double score)
        {
            PalInit();
            double g = 0;
            int I = 0, l = 0;
            int h = r.Known.Length / ((i != 0 && o == 0) ? 60 : 120);
            if (h < 1) h = 1;
            for (int e = 0; e < r.Known.Length; e += h)
            {
                PrismCell hc = r.Known[e];
                if (o != 0 && hc.Role == (int)Role.Ring) continue;
                double[] n2 = new double[3];
                SampleCell(A, t, hc, a, i, n2);
                int s = KnownSymbol(hc, o);
                double[] un = new double[3];
                LabOf(n2, un);
                double[] labRow = { LAB[s, 0], LAB[s, 1], LAB[s, 2] };
                double Q = Math.Sqrt(LabDist2(un, labRow));
                int C = NearestSym(n2, o, out double d);
                g += Q / 30 < 1 ? Q / 30 : 1;
                I += C == s ? 1 : 0;
                l++;
            }
            cost = g / l;
            score = (double)I / l;
        }

        public static double RefineQuad(PrismFrame A, PrismMap e, PrismLayout t, int r, double[,] o, double[] a, ref int err)
        {
            double[,] i = (double[,])o.Clone();
            double g = JsMath.Hypot2(i[1, 0] - i[0, 0], i[1, 1] - i[0, 1]) / t.W;
            double I = 0.5 * g;
            HypothesisScore(A, e, t, r, a, 0, out double h, out double sc);
            double[,] src = new double[4, 2];
            CornersOf(t, src);
            for (; I > g * 0.03; I *= 0.5)
            {
                for (int round = 0; round < 2; round++)
                {
                    bool changed = false;
                    for (int g2 = 0; g2 < 4; g2++)
                        for (int l = 0; l < 2; l++)
                        {
                            double n = i[g2, l], s = n;
                            for (int Cs = 0; Cs < 2; Cs++)
                            {
                                double C = Cs != 0 ? 1.0 : -1.0;
                                i[g2, l] = n + C * I;
                                PrismMap Q2 = new PrismMap();
                                if (Homography(src, i, Q2) != 0) { err = 1; return h; }
                                HypothesisScore(A, Q2, t, r, a, 0, out double E, out double sc2);
                                if (E < h) { h = E; s = i[g2, l]; e.CopyFrom(Q2); changed = true; }
                            }
                            i[g2, l] = s;
                        }
                    if (!changed) break;
                }
            }
            Array.Copy(i, o, 8);
            err = 0;
            return h;
        }
    }
}
