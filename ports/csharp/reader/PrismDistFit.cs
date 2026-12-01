// PrismDistFit.cs - PrismLocal.normalize, PrismDistance.fields, detectTexture, PrismDistFit.read,
// PrismFastReader.read. Transliterated from ports/c/reader/prism_distfit.c.
using System;
using System.Collections.Generic;

namespace Prism.Reader
{
    internal static class DistFit
    {
        private static double Clamp01(double A) => A < 0 ? 0 : A > 1 ? 1 : A;
        private static double EA(double[] A, double[] e, double[] t) => (e[0] - A[0]) * (t[1] - A[1]) - (e[1] - A[1]) * (t[0] - A[0]);
        private static int JsRound(double x) => (int)Math.Floor(x + 0.5);

        private static void MorphU8(byte[] A, int e, int t, int r, bool o, byte[] outBuf)
        {
            byte[] a = new byte[e * t];
            for (int i = 0; i < t; i++)
                for (int tt = 0; tt < e; tt++)
                {
                    int g = o ? 0 : 1;
                    for (int da = -r; da <= r; da++)
                    {
                        int rr = tt + da; if (rr < 0) rr = 0; if (rr > e - 1) rr = e - 1;
                        if (o) g |= A[i * e + rr]; else g &= A[i * e + rr];
                    }
                    a[i * e + tt] = (byte)g;
                }
            for (int A2 = 0; A2 < t; A2++)
                for (int g2 = 0; g2 < e; g2++)
                {
                    int l = o ? 0 : 1;
                    for (int di = -r; di <= r; di++)
                    {
                        int rr = A2 + di; if (rr < 0) rr = 0; if (rr > t - 1) rr = t - 1;
                        if (o) l |= a[rr * e + g2]; else l &= a[rr * e + g2];
                    }
                    outBuf[A2 * e + g2] = (byte)l;
                }
        }

        public static void LocalNormalize(byte[] rgba, int w, int h, byte[] outBuf)
        {
            int n = w * h;
            uint[][] hist = { new uint[256], new uint[256], new uint[256] };
            float[][] ch = { new float[n], new float[n], new float[n] };
            for (int A = 0; A < n * 4; A += 4)
                for (int e = 0; e < 3; e++) { hist[e][rgba[A + e]]++; ch[e][A / 4] = (float)rgba[A + e]; }
            int[] blk = new int[3];
            for (int e = 0; e < 3; e++)
            {
                uint r = 0; blk[e] = 0;
                for (int o = 0; o < 256; o++)
                {
                    r += hist[e][o];
                    if (r > (double)w * h * 0.02) { blk[e] = o; break; }
                }
            }
            int rp = JsRound(0.035 * (w < h ? w : h));
            float[][] mn = new float[3][];
            for (int e = 0; e < 3; e++)
            {
                float[] o = new float[n], a2 = new float[n];
                int i2 = (w > h ? w : h) + 2 * rp + 1;
                int[] gq = new int[i2]; float[] lq = new float[i2];
                for (int yy = 0; yy < h; yy++)
                {
                    int t = 0, i3 = 0;
                    int I = yy * w;
                    for (int a = -rp; a < w + rp; a++)
                    {
                        int ci = a < 0 ? 0 : a > w - 1 ? w - 1 : a;
                        float hv = ch[e][I + ci];
                        for (; i3 > t && lq[i3 - 1] <= hv;) i3--;
                        gq[i3] = a; lq[i3++] = hv;
                        for (; gq[t] < a - 2 * rp;) t++;
                        if (a >= rp) o[I + a - rp] = lq[t];
                    }
                }
                for (int xx = 0; xx < w; xx++)
                {
                    int i3 = 0, I3 = 0;
                    for (int hh = -rp; hh < h + rp; hh++)
                    {
                        int ci = hh < 0 ? 0 : hh > h - 1 ? h - 1 : hh;
                        float nv = o[ci * w + xx];
                        for (; I3 > i3 && lq[I3 - 1] <= nv;) I3--;
                        gq[I3] = hh; lq[I3++] = nv;
                        for (; gq[i3] < hh - 2 * rp;) i3++;
                        if (hh >= rp) a2[(hh - rp) * w + xx] = lq[i3];
                    }
                }
                mn[e] = a2;
            }
            for (int A = 0; A < n; A++)
            {
                for (int e = 0; e < 3; e++)
                {
                    double d = (255.0 * (ch[e][A] - blk[e])) / Cm.Fmax(30, mn[e][A] - blk[e]);
                    if (d < 0) d = 0; if (d > 255) d = 255;
                    outBuf[4 * A + e] = (byte)Math.Round(d, MidpointRounding.ToEven);
                }
                outBuf[4 * A + 3] = 255;
            }
        }

        private sealed class DFields { public float[][] Maps = new float[9][]; public int W, H; public double Scale; }

        private static void Chamfer(float[] A, int t, int r)
        {
            for (int e = 0; e < r; e++)
                for (int rr = 0; rr < t; rr++)
                {
                    int o = e * t + rr;
                    double a = A[o];
                    if (rr != 0) { double v = A[o - 1] + 1; if (v < a) a = v; }
                    if (e != 0) { double v = A[o - t] + 1; if (v < a) a = v; }
                    if (rr != 0 && e != 0) { double v = A[o - t - 1] + 1.414; if (v < a) a = v; }
                    if (rr < t - 1 && e != 0) { double v = A[o - t + 1] + 1.414; if (v < a) a = v; }
                    A[o] = (float)a;
                }
            for (int e = r - 1; e >= 0; e--)
                for (int o2 = t - 1; o2 >= 0; o2--)
                {
                    int a2 = e * t + o2;
                    double i = A[a2];
                    if (o2 < t - 1) { double v = A[a2 + 1] + 1; if (v < i) i = v; }
                    if (e < r - 1) { double v = A[a2 + t] + 1; if (v < i) i = v; }
                    if (o2 < t - 1 && e < r - 1) { double v = A[a2 + t + 1] + 1.414; if (v < i) i = v; }
                    if (o2 != 0 && e < r - 1) { double v = A[a2 + t - 1] + 1.414; if (v < i) i = v; }
                    A[a2] = (float)i;
                }
        }

        private static DFields FieldsCompute(byte[] rgba, int W, int H)
        {
            DFields F = new DFields();
            double e = Math.Min(1, 240.0 / (W > H ? W : H));
            int t = JsRound(W * e), r = JsRound(H * e);
            uint[][] o = { new uint[256], new uint[256], new uint[256] };
            for (long e2 = 0; e2 < (long)W * H * 4; e2 += 16)
                for (int tt = 0; tt < 3; tt++) o[tt][rgba[e2 + tt]]++;
            double a = Math.Ceiling((double)W * H * 4 / 16);
            double[] lo = new double[3], hi = new double[3];
            for (int c = 0; c < 3; c++)
            {
                uint rr = 0; double elo = 0, ehi = 255;
                for (int tt = 0; tt < 256; tt++) { rr += o[c][tt]; if (rr >= 0.02 * a) { elo = tt; break; } }
                rr = 0;
                for (int e2 = 0; e2 < 256; e2++) { rr += o[c][e2]; if (rr >= 0.98 * a) { ehi = e2; break; } }
                lo[c] = elo; hi[c] = ehi;
            }
            int n = t * r;
            for (int k = 0; k < 9; k++)
            {
                F.Maps[k] = new float[n];
                for (int i = 0; i < n; i++) F.Maps[k][i] = 1e3f;
            }
            Dictionary<uint, int> memo = new Dictionary<uint, int>();
            double[] I = new double[3], lin = new double[3];
            for (int yy = 0; yy < r; yy++)
                for (int xx = 0; xx < t; xx++)
                {
                    int a2 = 4 * ((int)(yy / e) * W + (int)(xx / e));
                    for (int c = 0; c < 3; c++) I[c] = Clamp01((rgba[a2 + c] - lo[c]) / Cm.Fmax(20, hi[c] - lo[c]));
                    uint key = 32 * (32 * (uint)JsRound(31 * I[0]) + (uint)JsRound(31 * I[1])) + (uint)JsRound(31 * I[2]);
                    if (!memo.TryGetValue(key, out int sym))
                    {
                        lin[0] = Image.LinSPub(I[0]); lin[1] = Image.LinSPub(I[1]); lin[2] = Image.LinSPub(I[2]);
                        sym = Image.NearestSym(lin, 0, out double d);
                        memo[key] = sym;
                    }
                    F.Maps[sym][yy * t + xx] = 0;
                }
            for (int k = 0; k < 9; k++) Chamfer(F.Maps[k], t, r);
            for (int k = 0; k < 9; k++)
            {
                float[] ef = new float[n];
                for (int i = 0; i < n; i++) ef[i] = F.Maps[k][i] == 0 ? 1e3f : 0;
                Chamfer(ef, t, r);
                for (int i = 0; i < n; i++)
                    F.Maps[k][i] = (float)(F.Maps[k][i] / 0.6 + 0.7 * Cm.Fmax(0, 1.7 - ef[i] / 0.6));
            }
            F.W = t; F.H = r; F.Scale = e;
            return F;
        }

        private static double FieldsAt(DFields F, int sym, double o, double a)
        {
            a *= F.Scale; o *= F.Scale;
            if (o < 0 || a < 0 || o >= F.W - 1 || a >= F.H - 1) return 12;
            int i = (int)Math.Floor(o), l = (int)Math.Floor(a);
            double I = o - i, h = a - l;
            float[] n = F.Maps[sym];
            int s = l * F.W + i;
            return (n[s] * (1 - I) + n[s + 1] * I) * (1 - h) + (n[s + F.W] * (1 - I) + n[s + F.W + 1] * I) * h;
        }

        private static int HullTA(double[][] A, int n, double[][] outH)
        {
            for (int i = 0; i < n - 1; i++)
                for (int j = i + 1; j < n; j++)
                    if (A[j][0] < A[i][0] || (A[j][0] == A[i][0] && A[j][1] < A[i][1])) { var t = A[i]; A[i] = A[j]; A[j] = t; }
            double[][] e = new double[2 * (n + 1)][], t2 = new double[2 * (n + 1)][];
            int ne = 0, nt = 0;
            for (int i = 0; i < n; i++)
            {
                for (; ne > 1 && EA(e[ne - 2], e[ne - 1], A[i]) <= 0;) ne--;
                e[ne++] = new[] { A[i][0], A[i][1] };
            }
            for (int i = n - 1; i >= 0; i--)
            {
                for (; nt > 1 && EA(t2[nt - 2], t2[nt - 1], A[i]) <= 0;) nt--;
                t2[nt++] = new[] { A[i][0], A[i][1] };
            }
            ne--; nt--;
            int k = 0;
            for (int i = 0; i < ne; i++) outH[k++] = new[] { e[i][0], e[i][1] };
            for (int i = 0; i < nt; i++) outH[k++] = new[] { t2[i][0], t2[i][1] };
            return k;
        }

        private static double AreaRA(double[][] A, int n)
        {
            double s = 0;
            for (int i = 0; i < n; i++) { int j = (i + 1) % n; s += A[i][0] * A[j][1] - A[i][1] * A[j][0]; }
            return Math.Abs(s) / 2;
        }

        private static double[] LineIA(List<double[]> A)
        {
            int n = A.Count;
            double e = 0, t = 0;
            for (int i = 0; i < n; i++) { e += A[i][0]; t += A[i][1]; }
            e /= n; t /= n;
            double r = 0, o = 0, a = 0;
            for (int i = 0; i < n; i++)
            {
                double dx = A[i][0] - e, dy = A[i][1] - t;
                r += dx * dx; o += dx * dy; a += dy * dy;
            }
            double i2 = 0.5 * JsMath.Atan2(2 * o, r - a);
            double g = -JsMath.Sin(i2), l = JsMath.Cos(i2);
            return new[] { g, l, g * e + l * t };
        }

        private static double[] IsectGA(double[] A, double[] e)
        {
            double t = A[0] * e[1] - A[1] * e[0];
            if (Math.Abs(t) < 1e-6) return null;
            return new[] { (A[2] * e[1] - A[1] * e[2]) / t, (A[0] * e[2] - A[2] * e[0]) / t };
        }

        private sealed class Region { public double[][] Hu; public int Nhu; public int Tail; public double[][] Bnd; public int Nbnd; public double Ar; }

        private static double[,] Q4(double[][] p)
        {
            double[,] q = new double[4, 2];
            for (int k = 0; k < 4; k++) { q[k, 0] = p[k][0]; q[k, 1] = p[k][1]; }
            return q;
        }

        private static int DetectTexture(PrismFrame A, double edge, bool useEdge, double thresh, bool useThresh, int radius, bool useRadius, List<double[,]> outL, out string err)
        {
            err = null;
            double rEdge = useEdge ? edge : 0.13;
            double t = Math.Min(1, 320.0 / (A.W > A.H ? A.W : A.H));
            int i = JsRound(A.W * t), g = JsRound(A.H * t);
            float[] l = new float[i * g * 3];
            for (int rr = 0; rr < g; rr++)
                for (int oo = 0; oo < i; oo++)
                {
                    double a = oo / t, gg = rr / t;
                    int I = 3 * (rr * i + oo);
                    if (a < 0 || gg < 0 || a >= A.W - 1 || gg >= A.H - 1)
                    {
                        l[I] = l[I + 1] = l[I + 2] = (float)Image.SrgbQ(1);
                        continue;
                    }
                    int hh = (int)Math.Floor(a), nn = (int)Math.Floor(gg);
                    double s = a - hh, C = gg - nn;
                    int Q = 3 * (nn * A.W + hh);
                    for (int e = 0; e < 3; e++)
                        l[I + e] = (float)Image.SrgbQ(
                            (A.P[Q + e] * (1 - s) + A.P[Q + 3 + e] * s) * (1 - C) +
                            (A.P[3 * A.W + Q + e] * (1 - s) + A.P[3 * A.W + 3 + Q + e] * s) * C);
                }
            float[] Ie = new float[i * g];
            for (int A2 = 1; A2 < g - 1; A2++)
                for (int e2 = 1; e2 < i - 1; e2++)
                {
                    int tt = 3 * (A2 * i + e2);
                    double r = 0;
                    for (int A3 = 0; A3 < 2; A3++)
                    {
                        int e3 = tt + (A3 != 0 ? 3 * i : 3);
                        double o = 0;
                        for (int A4 = 0; A4 < 3; A4++) o += (l[tt + A4] - l[e3 + A4]) * (l[tt + A4] - l[e3 + A4]);
                        double sq = Math.Sqrt(o);
                        if (sq > r) r = sq;
                    }
                    Ie[A2 * i + e2] = r > rEdge ? 1 : 0;
                }
            float[] hI = new float[(i + 1) * (g + 1)];
            for (int A2 = 0; A2 < g; A2++)
            {
                double e2 = 0;
                for (int t2 = 0; t2 < i; t2++)
                {
                    e2 += Ie[A2 * i + t2];
                    hI[(A2 + 1) * (i + 1) + t2 + 1] = (float)(hI[A2 * (i + 1) + t2 + 1] + e2);
                }
            }
            byte[] hb = new byte[g * i];
            int n2 = useRadius ? radius : 4;
            double thr = useThresh ? thresh : 0.33;
            for (int A2 = 0; A2 < g; A2++)
                for (int e2 = 0; e2 < i; e2++)
                {
                    int tt = e2 - n2 > 0 ? e2 - n2 : 0;
                    int rr = e2 + n2 + 1 < i ? e2 + n2 + 1 : i;
                    int oo = A2 - n2 > 0 ? A2 - n2 : 0;
                    int aa = A2 + n2 + 1 < g ? A2 + n2 + 1 : g;
                    double iv = hI[aa * (i + 1) + rr] - hI[oo * (i + 1) + rr] - hI[aa * (i + 1) + tt] + hI[oo * (i + 1) + tt];
                    hb[A2 * i + e2] = iv / ((rr - tt) * (aa - oo)) > thr ? (byte)1 : (byte)0;
                }
            byte[] h2 = new byte[g * i];
            MorphU8(hb, i, g, 1, true, h2);
            MorphU8(h2, i, g, 1, false, hb);
            byte[] seen = new byte[g * i];
            int[] queue = new int[g * i];
            double[][] boundary = new double[g * i][];
            var regs = new List<Region>();
            for (int A2 = 0; A2 < g * i; A2++)
            {
                if (hb[A2] == 0 || seen[A2] != 0) continue;
                int e2 = 0, t2 = 1, nb = 0;
                queue[0] = A2; seen[A2] = 1;
                while (e2 < t2)
                {
                    int cur = queue[e2++];
                    int oo = cur % i, aa = cur / i;
                    bool isb = false;
                    for (int e3 = 0; e3 < 4; e3++)
                    {
                        int rr = e3 == 0 ? (oo > 0 ? cur - 1 : -1)
                               : e3 == 1 ? (oo < i - 1 ? cur + 1 : -1)
                               : e3 == 2 ? (aa > 0 ? cur - i : -1)
                               : (aa < g - 1 ? cur + i : -1);
                        if (rr < 0 || hb[rr] == 0) isb = true;
                        else if (seen[rr] == 0) { seen[rr] = 1; queue[t2++] = rr; }
                    }
                    if (isb) { boundary[nb++] = new double[] { oo, aa }; }
                }
                if (t2 < 100) continue;
                double[][] hull = new double[nb][];
                for (int k = 0; k < nb; k++) hull[k] = new[] { boundary[k][0], boundary[k][1] };
                double[][] hullOut = new double[nb + 2][];
                int nhu = HullTA(hull, nb, hullOut);
                /* JS tA sorts the boundary array itself in place */
                for (int a4 = 0; a4 < nb - 1; a4++)
                    for (int b4 = a4 + 1; b4 < nb; b4++)
                        if (boundary[b4][0] < boundary[a4][0] || (boundary[b4][0] == boundary[a4][0] && boundary[b4][1] < boundary[a4][1]))
                        { var tmp = boundary[a4]; boundary[a4] = boundary[b4]; boundary[b4] = tmp; }
                double[][] hl = new double[nhu][];
                for (int k = 0; k < nhu; k++) hl[k] = hullOut[k];
                double ar = AreaRA(hl, nhu);
                double minx = 1e300, maxx = -1e300, miny = 1e300, maxy = -1e300;
                for (int k = 0; k < nhu; k++)
                {
                    if (hl[k][0] < minx) minx = hl[k][0]; if (hl[k][0] > maxx) maxx = hl[k][0];
                    if (hl[k][1] < miny) miny = hl[k][1]; if (hl[k][1] > maxy) maxy = hl[k][1];
                }
                double asp = (maxx - minx) / (maxy - miny);
                if (t2 / ar < 0.04 || asp < 0.4 || asp > 2.5) continue;
                if (regs.Count < 64)
                {
                    Region R = new Region { Hu = hl, Nhu = nhu, Tail = t2, Ar = ar, Nbnd = nb };
                    R.Bnd = new double[nb][];
                    for (int k = 0; k < nb; k++) R.Bnd[k] = new[] { boundary[k][0], boundary[k][1] };
                    regs.Add(R);
                }
            }
            int nreg = regs.Count;
            for (int a2 = 0; a2 < nreg - 1; a2++)
                for (int b2 = a2 + 1; b2 < nreg; b2++)
                    if (regs[b2].Ar > regs[a2].Ar) { var tmp = regs[a2]; regs[a2] = regs[b2]; regs[b2] = tmp; }
            if (nreg == 0) { err = "No code found. Use a plain background with a wide white margin."; return -1; }
            for (int ri = 0; ri < nreg && ri < 3; ri++)
            {
                Region R = regs[ri];
                int nhu = R.Nhu;
                double best = double.PositiveInfinity; double[,] bq = new double[4, 2]; bool have = false;
                for (int rr = 0; rr < nhu; rr++)
                {
                    double[] o = R.Hu[rr], a2 = R.Hu[(rr + 1) % nhu];
                    double g2 = a2[0] - o[0], l2 = a2[1] - o[1];
                    double I2 = JsMath.Hypot2(g2, l2);
                    g2 /= I2; l2 /= I2;
                    double smin = 1e300, smax = -1e300, nmin = 1e300, nmax = -1e300;
                    for (int k = 0; k < nhu; k++)
                    {
                        double hp = R.Hu[k][0] * g2 + R.Hu[k][1] * l2;
                        double np = -R.Hu[k][0] * l2 + R.Hu[k][1] * g2;
                        if (hp < smin) smin = hp; if (hp > smax) smax = hp;
                        if (np < nmin) nmin = np; if (np > nmax) nmax = np;
                    }
                    double B = (smax - smin) * (nmax - nmin);
                    if (B < best)
                    {
                        best = B; have = true;
                        double[,] corners = { { smin, nmin }, { smax, nmin }, { smax, nmax }, { smin, nmax } };
                        for (int k = 0; k < 4; k++)
                        {
                            bq[k, 0] = (corners[k, 0] * g2 - corners[k, 1] * l2 + 0.5) / t;
                            bq[k, 1] = (corners[k, 0] * l2 + corners[k, 1] * g2 + 0.5) / t;
                        }
                    }
                }
                if (have) outL.Add((double[,])bq.Clone());
                List<double[]> r2 = new List<double[]>(R.Hu);
                int nr = nhu;
                while (nr > 4)
                {
                    double bestc = double.PositiveInfinity; int be = 0;
                    for (int tt = 0; tt < nr; tt++)
                    {
                        double[] po = r2[(tt + nr - 1) % nr], pa = r2[(tt + 1) % nr];
                        double ic = Math.Abs(EA(po, r2[tt], pa)) / Cm.Fmax(0.1, JsMath.Hypot2(pa[0] - po[0], pa[1] - po[1]));
                        if (ic < bestc) { bestc = ic; be = tt; }
                    }
                    r2.RemoveAt(be); nr--;
                }
                if (nr == 4)
                {
                    double[,] q4 = new double[4, 2];
                    for (int k = 0; k < 4; k++) { q4[k, 0] = (r2[k][0] + 0.5) / t; q4[k, 1] = (r2[k][1] + 0.5) / t; }
                    outL.Add(q4);
                    double[][] lines = new double[4][]; bool ok = true;
                    for (int tt = 0; tt < 4 && ok; tt++)
                    {
                        double[] o = r2[tt], a2 = r2[(tt + 1) % 4];
                        int ii = -1, gg = -1;
                        for (int k = 0; k < nhu; k++)
                        {
                            if (R.Hu[k][0] == o[0] && R.Hu[k][1] == o[1]) ii = k;
                            if (R.Hu[k][0] == a2[0] && R.Hu[k][1] == a2[1]) gg = k;
                        }
                        double bestg = 0; int bi = -1;
                        for (int e2 = ii; e2 != gg; e2 = (e2 + 1) % nhu)
                        {
                            double[] t3 = R.Hu[e2], r3 = R.Hu[(e2 + 1) % nhu];
                            double o2 = JsMath.Hypot2(t3[0] - r3[0], t3[1] - r3[1]);
                            if (o2 > bestg) { bestg = o2; bi = e2; }
                        }
                        double[] hh, nn;
                        if (bi >= 0) { hh = R.Hu[bi]; nn = R.Hu[(bi + 1) % nhu]; } else { hh = o; nn = a2; }
                        var spts = new List<double[]>();
                        for (int k = 0; k < R.Nbnd; k++)
                            if (Math.Abs(EA(hh, nn, R.Bnd[k])) / Cm.Fmax(1, bestg) < 2) spts.Add(R.Bnd[k]);
                        if (spts.Count > 2) lines[tt] = LineIA(spts);
                        else lines[tt] = LineIA(new List<double[]> { hh, nn });
                    }
                    double[][] tq = new double[4][];
                    for (int tt = 0; tt < 4 && ok; tt++)
                    {
                        tq[tt] = IsectGA(lines[(tt + 3) % 4], lines[tt]);
                        if (tq[tt] == null) ok = false;
                    }
                    if (ok)
                    {
                        double aq = AreaRA(tq, 4);
                        if (aq > 0.6 * R.Ar && aq < 1.5 * R.Ar)
                        {
                            double[,] q5 = new double[4, 2];
                            for (int k = 0; k < 4; k++) { q5[k, 0] = (tq[k][0] + 0.5) / t; q5[k, 1] = (tq[k][1] + 0.5) / t; }
                            outL.Add(q5);
                        }
                    }
                }
                List<double[]> o2l = new List<double[]>(R.Hu);
                int no = nhu;
                while (no > 4)
                {
                    double bestc = double.PositiveInfinity; int be = 0;
                    for (int tt = 0; tt < no; tt++)
                    {
                        double[] pr = o2l[(tt + no - 1) % no], pa = o2l[(tt + 1) % no];
                        double ic = Math.Abs(EA(pr, o2l[tt], pa)) / JsMath.Hypot2(pa[0] - pr[0], pa[1] - pr[1]);
                        if (ic < bestc) { bestc = ic; be = tt; }
                    }
                    if (bestc > 0.7) break;
                    o2l.RemoveAt(be); no--;
                }
                var segs = new (int idx, double len)[no];
                for (int e2 = 0; e2 < no; e2++)
                    segs[e2] = (e2, JsMath.Hypot2(o2l[e2][0] - o2l[(e2 + 1) % no][0], o2l[e2][1] - o2l[(e2 + 1) % no][1]));
                for (int a3 = 0; a3 < no - 1; a3++)
                    for (int b3 = a3 + 1; b3 < no; b3++)
                        if (segs[b3].len > segs[a3].len) { var tmp = segs[a3]; segs[a3] = segs[b3]; segs[b3] = tmp; }
                int ntake = no < 4 ? no : 4;
                var top = new (int idx, double len)[4];
                for (int k = 0; k < ntake; k++) top[k] = segs[k];
                for (int a3 = 0; a3 < ntake - 1; a3++)
                    for (int b3 = a3 + 1; b3 < ntake; b3++)
                        if (top[b3].idx < top[a3].idx) { var tmp = top[a3]; top[a3] = top[b3]; top[b3] = tmp; }
                if (ntake == 4)
                {
                    double[][] lines = new double[4][]; bool ok = true;
                    for (int e2 = 0; e2 < 4 && ok; e2++)
                    {
                        double[] t3 = o2l[top[e2].idx], r3 = o2l[(top[e2].idx + 1) % no];
                        double l3 = JsMath.Hypot2(t3[0] - r3[0], t3[1] - r3[1]);
                        var spts = new List<double[]>();
                        for (int k = 0; k < R.Nbnd; k++)
                            if (Math.Abs(EA(t3, r3, R.Bnd[k])) / l3 < 2) spts.Add(R.Bnd[k]);
                        if (spts.Count >= 2) lines[e2] = LineIA(spts);
                        else lines[e2] = LineIA(new List<double[]> { t3, r3 });
                    }
                    double[][] tq = new double[4][];
                    for (int e2 = 0; e2 < 4 && ok; e2++)
                    {
                        tq[e2] = IsectGA(lines[(e2 + 3) % 4], lines[e2]);
                        if (tq[e2] == null) ok = false;
                    }
                    if (ok)
                    {
                        double[,] q6 = new double[4, 2];
                        for (int k = 0; k < 4; k++) { q6[k, 0] = (tq[k][0] + 0.5) / t; q6[k, 1] = (tq[k][1] + 0.5) / t; }
                        outL.Add(q6);
                    }
                }
            }
            if (outL.Count == 0) { err = "Could not fit four edges"; return -1; }
            return 0;
        }

        /* Debug probe mirroring the C port's df_probe_fields (test_distfit.c). */
        public static string ProbeFields(byte[] rgba, int W, int H)
        {
            DFields F = FieldsCompute(rgba, W, H);
            var sb = new System.Text.StringBuilder();
            sb.Append("FIELDS w=" + F.W + " h=" + F.H + " scale=" + BitConverter.DoubleToInt64Bits(F.Scale).ToString("x16"));
            for (int k = 0; k < 9; k++)
            {
                ulong h2 = 0xcbf29ce484222325UL;
                foreach (float fv in F.Maps[k])
                    foreach (byte b in BitConverter.GetBytes(fv)) { h2 ^= b; h2 *= 0x100000001b3UL; }
                sb.Append(" m" + k + "=" + h2.ToString("x16"));
            }
            return sb.ToString();
        }

        /* Debug probe mirroring the C port's df_probe_texture (test_distfit.c). */
        public static List<string> ProbeTexture(byte[] rgba, int W, int H)
        {
            PrismFrame fr = Image.FrameCreate(W, H, rgba);
            var lines = new List<string>();
            for (int cfg = 0; cfg < 3; cfg++)
            {
                var ql = new List<double[,]>();
                string derr;
                int rc;
                if (cfg == 0) rc = DetectTexture(fr, 0, false, 0, false, 0, false, ql, out derr);
                else if (cfg == 1) rc = DetectTexture(fr, 0.13, true, 0.5, true, 0, false, ql, out derr);
                else rc = DetectTexture(fr, 0.2, true, 0.4, true, 0, false, ql, out derr);
                if (rc != 0) { lines.Add("DT err=\"" + (derr ?? "") + "\""); }
                else
                {
                    var sb = new System.Text.StringBuilder("DT n=" + ql.Count);
                    foreach (var q in ql)
                    {
                        sb.Append(" q=");
                        for (int k = 0; k < 4; k++)
                        {
                            if (k > 0) sb.Append(';');
                            sb.Append(BitConverter.DoubleToInt64Bits(q[k, 0]).ToString("x16"));
                            sb.Append(',');
                            sb.Append(BitConverter.DoubleToInt64Bits(q[k, 1]).ToString("x16"));
                        }
                    }
                    lines.Add(sb.ToString());
                }
            }
            return lines;
        }

        private static void DfSplitErr(string s, PrismErr e)
        {
            int c = s.IndexOf(':');
            if (c >= 0) { e.Stage = s.Substring(0, Math.Min(c, 23)); e.Msg = s.Substring(c + 1); }
            else { e.Stage = "undefined"; e.Msg = s; }
        }

        private sealed class DFHyp { public PrismMap H; public PrismLayout L; public double[,] Quad = new double[4, 2]; public double Score, Cost; public int Seq; }

        private static void DfRank(DFields F, PrismMap c, PrismLayout t, out double cost, out double score)
        {
            int nk = t.Known.Length;
            int step = nk / 48; if (step < 1) step = 1;
            double r = 0; int o = 0;
            for (int a = 0; a < nk; a += step)
            {
                PrismCell cell = t.Known[a];
                Image.MapPoint(c, cell.X, cell.Y, out double gx, out double gy);
                double l2 = FieldsAt(F, Image.KnownSymbol(cell, 0), gx, gy);
                double v = l2 * l2; if (v > 25) v = 25;
                r += v; o++;
            }
            cost = r / o;
            score = 1 / (1 + r / o);
        }

        private static double DfScore(DFields F, PrismMap R, PrismLayout S, PrismCell[] J, int nj)
        {
            double[] A = new double[nj];
            for (int k = 0; k < nj; k++)
            {
                Image.MapPoint(R, J[k].X, J[k].Y, out double gx, out double gy);
                double o = FieldsAt(F, Image.KnownSymbol(J[k], 0), gx, gy);
                double v = o * o; if (v > 64) v = 64;
                A[k] = v;
            }
            for (int a = 0; a < nj - 1; a++)
                for (int b = a + 1; b < nj; b++)
                    if (A[b] < A[a]) { double t2 = A[a]; A[a] = A[b]; A[b] = t2; }
            int t = (int)Math.Floor(0.85 * nj);
            double r = 0;
            for (int k = 0; k < t; k++) r += A[k];
            r /= t;
            double o2 = 0;
            for (int A2 = 0; A2 < 24; A2++)
            {
                double t2 = 0, r2 = 0;
                for (int k = 0; k < S.Headers.Length; k++)
                {
                    PrismCell hc = S.Headers[k];
                    if (hc.Header % 24 != A2) continue;
                    Image.MapPoint(R, hc.X, hc.Y, out double gx, out double gy);
                    double a3 = FieldsAt(F, 8, gx, gy), i3 = FieldsAt(F, 0, gx, gy);
                    double v1 = a3 * a3; if (v1 > 36) v1 = 36;
                    double v2 = i3 * i3; if (v2 > 36) v2 = 36;
                    t2 += v1; r2 += v2;
                }
                o2 += t2 < r2 ? t2 : r2;
            }
            return r + (o2 / 72) * 0.35;
        }

        private static PrismMap CloneMap(PrismMap m) { PrismMap c = new PrismMap(); c.CopyFrom(m); return c; }
        private static void SetWarp(PrismMap c, PrismLayout E, double[] p) { c.HasWarp = 1; c.WarpW = E.W; c.WarpH = E.H; Array.Copy(p, c.WarpP, 10); }

        public static int Read(byte[] rgba, int w, int h, PrismRead outR)
        {
            Budget.BudgetSet(15.0);
            double dfT0 = Budget.Now();
            DFields F = FieldsCompute(rgba, w, h);
            PrismFrame fr = Image.FrameCreate(w, h, rgba);
            var cands = new List<double[,]>();
            DetectTexture(fr, 0, false, 0, false, 0, false, cands, out _);
            DetectTexture(fr, 0.13, true, 0.5, true, 0, false, cands, out _);
            DetectTexture(fr, 0.2, true, 0.4, true, 0, false, cands, out _);
            var ded = new List<double[,]>();
            for (int i = 0; i < cands.Count; i++)
            {
                bool dup = false;
                for (int j = 0; j < i && !dup; j++)
                    for (int rr = 0; rr < 4 && !dup; rr++)
                    {
                        double s = 0;
                        for (int k = 0; k < 4; k++)
                            s += (cands[i][k, 0] - cands[j][(k + rr) % 4, 0]) * (cands[i][k, 0] - cands[j][(k + rr) % 4, 0]) +
                                 (cands[i][k, 1] - cands[j][(k + rr) % 4, 1]) * (cands[i][k, 1] - cands[j][(k + rr) % 4, 1]);
                        if (s < 100) dup = true;
                    }
                if (!dup) ded.Add(cands[i]);
            }
            var vars = new List<double[,]>();
            double[] sc3 = { 1, 1.04, 1.08 };
            for (int i = 0; i < ded.Count; i++)
            {
                double cx = 0, cy = 0;
                for (int k = 0; k < 4; k++) { cx += ded[i][k, 0]; cy += ded[i][k, 1]; }
                cx /= 4; cy /= 4;
                for (int s2 = 0; s2 < 3; s2++)
                {
                    double[,] q = new double[4, 2];
                    for (int k = 0; k < 4; k++)
                    {
                        q[k, 0] = cx + (ded[i][k, 0] - cx) * sc3[s2];
                        q[k, 1] = cy + (ded[i][k, 1] - cy) * sc3[s2];
                    }
                    vars.Add(q);
                }
            }
            var hyps = new List<DFHyp>();
            double[] S1 = { -6, 0, 6 }, S2 = { 0, 6 }, S3 = { 0, 3 }, T2 = { 0, -3 };
            for (int ci = 0; ci < vars.Count; ci++)
                for (int Q = 0; Q < 6; Q++)
                {
                    PrismLayout E = Foundations.LayoutGet(Q);
                    double[,] src = new double[4, 2];
                    Image.CornersOf(E, src);
                    for (int B = 0; B < 4; B++)
                    {
                        double[,] f = new double[4, 2];
                        for (int k = 0; k < 4; k++) { f[k, 0] = vars[ci][(k + B) % 4, 0]; f[k, 1] = vars[ci][(k + B) % 4, 1]; }
                        PrismMap c = new PrismMap();
                        if (Image.Homography(src, f, c) != 0)
                        {
                            outR.Err = new PrismErr { Stage = "undefined", Msg = "Singular geometry" };
                            return -1;
                        }
                        DfRank(F, c, E, out double wcost, out double wscore);
                        double[] u = new double[10];
                        for (int d = 0; d < 3; d++)
                            for (int y = 0; y < 3; y++)
                                for (int M = 0; M < 2; M++)
                                    for (int D = 0; D < 2; D++)
                                    {
                                        double[] p = { S1[d], 0, 0, 0, 0, S1[y], S2[M], S3[D], 0, 0 };
                                        SetWarp(c, E, p);
                                        DfRank(F, c, E, out double pc, out double ps);
                                        if (ps > wscore || (ps == wscore && pc < wcost)) { wscore = ps; wcost = pc; Array.Copy(p, u, 10); }
                                    }
                        for (int F2 = 0; F2 < 3; F2++)
                            for (int k2 = 0; k2 < 3; k2++)
                                for (int G = 0; G < 2; G++)
                                {
                                    double[] p = { 0, 0, S1[F2], S1[k2], 0, 0, 0, 0, T2[G], T2[G] };
                                    SetWarp(c, E, p);
                                    DfRank(F, c, E, out double pc, out double ps);
                                    if (ps > wscore) { wscore = ps; wcost = pc; Array.Copy(p, u, 10); }
                                }
                        SetWarp(c, E, u);
                        DFHyp H = new DFHyp { H = c, L = E, Score = wscore, Cost = wcost, Seq = hyps.Count };
                        Array.Copy(f, H.Quad, 8);
                        hyps.Add(H);
                    }
                }
            hyps.Sort((A, e) =>
            {
                if (A.Score != e.Score) return A.Score < e.Score ? 1 : -1;
                if (A.Cost != e.Cost) return A.Cost > e.Cost ? 1 : -1;
                return A.Seq - e.Seq;
            });
            var kept = new List<DFHyp>();
            for (int i = 0; i < hyps.Count; i++)
            {
                bool dup = false;
                for (int j = 0; j < kept.Count && !dup; j++)
                {
                    if (kept[j].L.Size != hyps[i].L.Size) continue;
                    double s = 0;
                    for (int k = 0; k < 4; k++)
                        s += (hyps[i].Quad[k, 0] - kept[j].Quad[k, 0]) * (hyps[i].Quad[k, 0] - kept[j].Quad[k, 0]) +
                             (hyps[i].Quad[k, 1] - kept[j].Quad[k, 1]) * (hyps[i].Quad[k, 1] - kept[j].Quad[k, 1]);
                    if (s >= 2) continue;
                    bool all = true;
                    for (int k = 0; k < 10; k++) if (Math.Abs(hyps[i].H.WarpP[k] - kept[j].H.WarpP[k]) >= 0.1) { all = false; break; }
                    if (all) dup = true;
                }
                if (!dup) kept.Add(hyps[i]);
            }
            outR.Err = new PrismErr { Stage = "undefined", Msg = "Nonlinear geometry did not decode" };
            double[] XS = { -8, -4, 0, 4, 8 }, OS = { -2, 0, 3, 6, 9 };
            double[] SCALES = { 2, 1, 0.5, 0.25, 0.125 };
            for (int Li = 0; Li < kept.Count && Li < 20; Li++)
            {
                if (Budget.FastDeadlineHit()) break;
                if (Budget.Now() - dfT0 > 15.0) break;
                PrismMap R = CloneMap(kept[Li].H);
                PrismLayout S = kept[Li].L;
                double[,] N = (double[,])kept[Li].Quad.Clone();
                double[] q = new double[3];
                Image.WhiteBalance(fr, R, S, q);
                int step = S.Known.Length / 160; if (step < 1) step = 1;
                PrismCell[] J = new PrismCell[S.Known.Length / step + 2]; int nj = 0;
                for (int k = 0; k < S.Known.Length; k++) if (k % step == 0) J[nj++] = S.Known[k];
                double W = DfScore(F, R, S, J, nj);
                double[] K = R.WarpP, P = new double[10];
                Array.Copy(K, P, 10);
                for (int xi = 0; xi < 5; xi++)
                    for (int oi = 0; oi < 5; oi++)
                    {
                        bool V = Math.Abs(K[2]) + Math.Abs(K[3]) > Math.Abs(K[0]) + Math.Abs(K[5]);
                        int j2 = V ? 8 : 6;
                        K[V ? 2 : 0] = XS[xi];
                        K[j2] = V ? -OS[oi] : OS[oi];
                        double sc = DfScore(F, R, S, J, nj);
                        if (sc < W) { W = sc; Array.Copy(K, P, 10); }
                    }
                Array.Copy(P, K, 10);
                bool nextCand = false;
                for (int si = 0; si < 5 && !nextCand; si++)
                {
                    double sc = SCALES[si];
                    for (int pass = 0; pass < 3 && !nextCand; pass++)
                    {
                        bool improved = false;
                        K = R.WarpP; /* C: double *K = R.warpp aliases R's inline array across struct copies;
                                        corner loop reassigns R to new objects, so re-sync each pass */
                        for (int oi = 0; oi < 10; oi++)
                        {
                            double aA2 = K[oi], iA2 = aA2;
                            for (int gi = 0; gi < 2; gi++)
                            {
                                double gA2 = gi != 0 ? 1 : -1;
                                K[oi] = aA2 + gA2 * sc;
                                if (Math.Abs(K[oi]) > 12) continue;
                                double lA2 = DfScore(F, R, S, J, nj);
                                if (lA2 < W) { W = lA2; iA2 = K[oi]; improved = true; }
                            }
                            K[oi] = iA2;
                        }
                        double rA2 = JsMath.Hypot2(N[1, 0] - N[0, 0], N[1, 1] - N[0, 1]) / S.W;
                        double[,] src = new double[4, 2];
                        Image.CornersOf(S, src);
                        for (int IA = 0; IA < 4 && !nextCand; IA++)
                            for (int hA = 0; hA < 2 && !nextCand; hA++)
                            {
                                double nA = N[IA, hA], sA2 = nA;
                                for (int ci = 0; ci < 2; ci++)
                                {
                                    double CA = ci != 0 ? 1 : -1;
                                    N[IA, hA] = nA + CA * sc * rA2 * 0.35;
                                    PrismMap QA = new PrismMap();
                                    if (Image.Homography(src, N, QA) != 0)
                                    {
                                        outR.Err = new PrismErr { Stage = "undefined", Msg = "Singular geometry" };
                                        nextCand = true; break;
                                    }
                                    QA.HasWarp = R.HasWarp; QA.WarpW = R.WarpW; QA.WarpH = R.WarpH;
                                    Array.Copy(R.WarpP, QA.WarpP, 10);
                                    PrismMap EA2 = R;
                                    R = QA;
                                    double BA2 = DfScore(F, R, S, J, nj);
                                    if (BA2 < W) { W = BA2; sA2 = N[IA, hA]; improved = true; }
                                    else R = EA2;
                                }
                                if (nextCand) break;
                                N[IA, hA] = sA2;
                                {
                                    PrismMap tmp = new PrismMap();
                                    if (Image.Homography(src, N, tmp) != 0)
                                    {
                                        outR.Err = new PrismErr { Stage = "undefined", Msg = "Singular geometry" };
                                        nextCand = true; break;
                                    }
                                    tmp.HasWarp = R.HasWarp; tmp.WarpW = R.WarpW; tmp.WarpH = R.WarpH;
                                    Array.Copy(R.WarpP, tmp.WarpP, 10);
                                    R = tmp;
                                }
                            }
                        if (!improved) break;
                    }
                }
                if (nextCand) continue;
                Image.WhiteBalance(fr, R, S, q);
                PrismErr g2 = new PrismErr { Stage = "undefined", Msg = "" };
                bool success = false;
                if (Classify.UA(fr, R, S, 0, q, null, out PrismClassify cA, out string uerr) != 0)
                {
                    DfSplitErr(uerr, g2);
                    outR.Err = g2;
                    continue;
                }
                PrismPayload fA = new PrismPayload(); bool haveFA = false;
                bool denseRetry = false, closeNow = false;
                if (cA.KnownMatch < 0.65)
                {
                    if (cA.KnownMatch < 0.5 || W > 3.5) g2.Msg = "Weak known-cell support";
                    else denseRetry = true;
                }
                else
                {
                    PrismClassify c3 = ShallowHeaders(cA);
                    PrismErr pe = new PrismErr();
                    if (Decode.DecodeClass(c3, fA, pe) == 0) haveFA = true;
                    else if (cA.KnownMatch < 0.5 || W > 3.5) g2 = pe;
                    else denseRetry = true;
                }
                if (denseRetry)
                {
                    PrismMesh m1 = Classify.QaBuildDenseMesh(fr, R, S, 0, q, null);
                    PrismMesh m2 = Classify.QaBuildDenseMesh(fr, R, S, 0, q, m1);
                    if (Classify.UA(fr, R, S, 0, q, m2, out cA, out uerr) != 0)
                    {
                        DfSplitErr(uerr, g2);
                        closeNow = true;
                    }
                    else if (cA.KnownMatch < 0.7)
                    {
                        g2.Msg = "Weak mesh known-cell support";
                        closeNow = true;
                    }
                    else
                    {
                        PrismClassify c4 = ShallowHeaders(cA);
                        PrismErr pe2 = new PrismErr();
                        if (Decode.DecodeClass(c4, fA, pe2) == 0) haveFA = true; else g2 = pe2;
                    }
                }
                if (!closeNow && haveFA)
                {
                    if (fA.NBytes == 0)
                    {
                        g2.Stage = "undefined";
                        g2.Msg = "Nonlinear recovery does not accept empty payload hypotheses";
                    }
                    else
                    {
                        outR.Ok = true; outR.Payload = fA; outR.Quality = cA.KnownMatch;
                        Array.Copy(N, outR.Quad, 8); Array.Copy(R.H, outR.H, 8);
                        outR.LayoutSize = S.Size; outR.Sigma = cA.Sigma;
                        outR.Radius = JsMath.Hypot2(N[1, 0] - N[0, 0], N[1, 1] - N[0, 1]) / S.W;
                        Array.Copy(R.WarpP, outR.Warp, 10);
                        outR.Reader = "original cells + fitted nonlinear surface";
                        success = true;
                    }
                }
                if (success) return 0;
                outR.Err = g2;
            }
            return -1;
        }

        private static PrismClassify ShallowHeaders(PrismClassify a)
        {
            PrismClassify c = (PrismClassify)typeof(PrismClassify).GetMethod("MemberwiseClone", System.Reflection.BindingFlags.Instance | System.Reflection.BindingFlags.NonPublic).Invoke(a, null);
            if (c.NHeaders > 3) c.NHeaders = 3;
            return c;
        }

        public static double FbMs { get => Flags.FbMs; set => Flags.FbMs = value; }

        private static void SetErr(PrismRead o, string stage, string msg) { o.Err = new PrismErr { Stage = stage, Msg = msg }; }

        public static int FastRead(byte[] rgba, int w, int h, PrismRead outR)
        {
            double fb = Flags.FbMs;
            double t = Budget.Now();
            if (Flags.PageCapS > 0 && t > Flags.PageCapS)
            {
                Flags.CapStopped = 1;
                SetErr(outR, "fast", "Read stopped: six-second limit reached");
                return -1;
            }
            double r = t + (fb > 0 ? fb : 950) / 1000.0;
            bool capBinding = false;
            if (Flags.PageCapS > 0 && Flags.PageCapS < r) { r = Flags.PageCapS; capBinding = true; }
            Budget.OverallDeadlineSet(r);
            Budget.FastDeadlineSet(t + (fb > 0 ? Math.Floor(fb * 0.66 + 0.5) : 700) / 1000.0);
            int rc = -1;
            void Fill(PrismMixResult z)
            {
                outR.Ok = true; outR.Payload = z.Payload; outR.Quality = z.Quality;
                Array.Copy(z.H, outR.H, 8); outR.Radius = z.Radius; outR.Sigma = z.Sigma;
                for (int k = 0; k < 4; k++) outR.Quad[k, 0] = outR.Quad[k, 1] = double.NaN;
            }
            if (Flags.Direct != 0)
            {
                PrismMixResult z = Mix.MixDirect(rgba, w, h);
                if (z != null && Budget.Now() <= r) { Fill(z); rc = 0; }
                else if (capBinding && Budget.Now() > r) { Flags.CapStopped = 1; SetErr(outR, "fast", "Read stopped: six-second limit reached"); }
                else SetErr(outR, "fast", "No direct mixing read");
                Budget.FastDeadlineSet(0); Budget.OverallDeadlineSet(0);
                return rc;
            }
            if (Flags.Mix != 0)
            {
                PrismMixResult z = Mix.MixDirect(rgba, w, h);
                if (z != null) { Fill(z); rc = 0; }
            }
            if (rc != 0)
            {
                PrismRead tmp = new PrismRead();
                if (ReadLayer.ReadImage(rgba, w, h, false, tmp) == 0) { ReadLayer.CopyRead(tmp, outR); rc = 0; }
                else ReadLayer.CopyRead(tmp, outR);
            }
            if (rc == 0 && Budget.Now() > r)
            {
                outR.Ok = false; outR.Payload = new PrismPayload();
                if (capBinding) { Flags.CapStopped = 1; SetErr(outR, "fast", "Read stopped: six-second limit reached"); }
                else SetErr(outR, "fast", "No verified read within one second");
                rc = -1;
            }
            if (rc != 0)
            {
                Budget.FastDeadlineSet(r);
                byte[] norm = new byte[w * h * 4];
                LocalNormalize(rgba, w, h, norm);
                if (Budget.Now() > r)
                {
                    if (capBinding) { Flags.CapStopped = 1; SetErr(outR, "fast", "Read stopped: six-second limit reached"); }
                    else SetErr(outR, "fast", "Fast read budget reached");
                }
                else
                {
                    PrismRead d = new PrismRead();
                    rc = Read(norm, w, h, d);
                    ReadLayer.CopyRead(d, outR);
                    if (rc == 0 && Budget.Now() > r)
                    {
                        outR.Ok = false; outR.Payload = new PrismPayload();
                        if (capBinding) { Flags.CapStopped = 1; SetErr(outR, "fast", "Read stopped: six-second limit reached"); }
                        else SetErr(outR, "fast", "No verified read within one second");
                        rc = -1;
                    }
                }
            }
            Budget.FastDeadlineSet(0); Budget.OverallDeadlineSet(0);
            return rc;
        }
    }
}
