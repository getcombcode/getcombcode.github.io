// PrismDetect.cs - exact port of detect: lApq (quad detect), lA (legacy
// boundary). Transliterated from the verified C port
// (ports/c/reader/prism_detect.c). All float32/double semantics replicated.
using System;
using System.Collections.Generic;

namespace Prism.Reader
{
    internal sealed class PrismCand
    {
        public double[,] P = new double[4, 2];
        public int Sz;   // -1: unknown (legacy lA)
        public int R0;
    }

    internal static class Detect
    {
        private static double Clampd(double v, double lo, double hi) { return v < lo ? lo : (v > hi ? hi : v); }

        /* ---- dynamic int-point list ---- */
        private sealed class IPts
        {
            public List<int> X = new List<int>();
            public List<int> Y = new List<int>();
            public int N => X.Count;
            public void Push(int x, int y) { X.Add(x); Y.Add(y); }
            public void Pop() { X.RemoveAt(X.Count - 1); Y.RemoveAt(Y.Count - 1); }
            public void RemoveAt(int i) { X.RemoveAt(i); Y.RemoveAt(i); }
        }
        private sealed class DPts
        {
            public List<double> X = new List<double>();
            public List<double> Y = new List<double>();
            public int N => X.Count;
            public void Push(double x, double y) { X.Add(x); Y.Add(y); }
            public void RemoveAt(int i) { X.RemoveAt(i); Y.RemoveAt(i); }
        }

        /* cross product eA on int points */
        private static long ICr(long ax, long ay, long bx, long by, long cx, long cy)
        {
            return (bx - ax) * (cy - ay) - (by - ay) * (cx - ax);
        }
        private static double DCr(double ax, double ay, double bx, double by, double cx, double cy)
        {
            return (bx - ax) * (cy - ay) - (by - ay) * (cx - ax);
        }

        /* tA: convex hull of int points (monotone chain), JS semantics */
        private static void HullOf(List<int> xs, List<int> ys, IPts outPts)
        {
            int n = xs.Count;
            int[] ix = new int[n];
            for (int i = 0; i < n; i++) ix[i] = i;
            /* stable sort by (x,y) */
            for (int i = 1; i < n; i++)
            {
                int k = ix[i], j = i - 1;
                while (j >= 0 && (xs[ix[j]] > xs[k] || (xs[ix[j]] == xs[k] && ys[ix[j]] > ys[k]))) { ix[j + 1] = ix[j]; j--; }
                ix[j + 1] = k;
            }
            IPts lo = new IPts(), up = new IPts();
            for (int i = 0; i < n; i++)
            {
                int p = ix[i];
                while (lo.N >= 2 && ICr(lo.X[lo.N - 2], lo.Y[lo.N - 2], lo.X[lo.N - 1], lo.Y[lo.N - 1], xs[p], ys[p]) <= 0) lo.Pop();
                lo.Push(xs[p], ys[p]);
            }
            for (int i = n - 1; i >= 0; i--)
            {
                int p = ix[i];
                while (up.N >= 2 && ICr(up.X[up.N - 2], up.Y[up.N - 2], up.X[up.N - 1], up.Y[up.N - 1], xs[p], ys[p]) <= 0) up.Pop();
                up.Push(xs[p], ys[p]);
            }
            lo.Pop(); up.Pop();
            for (int i = 0; i < lo.N; i++) outPts.Push(lo.X[i], lo.Y[i]);
            for (int i = 0; i < up.N; i++) outPts.Push(up.X[i], up.Y[i]);
        }

        /* rA: polygon area (int points) */
        private static double PolyAreaI(List<int> xs, List<int> ys)
        {
            int n = xs.Count;
            double a = 0;
            for (int i = 0; i < n; i++)
            {
                int j = (i + 1) % n;
                a += (double)xs[i] * ys[j] - (double)ys[i] * xs[j];
            }
            return Math.Abs(a) / 2;
        }

        /* iA: line fit -> out[3] = {g=-sin(t), l=cos(t), c=g*mx+l*my} */
        private static void LineFit(List<double> xs, List<double> ys, double[] outBuf)
        {
            int n = xs.Count;
            double e = 0, t = 0;
            for (int i = 0; i < n; i++) { e += xs[i]; t += ys[i]; }
            e /= n; t /= n;
            double r = 0, o = 0, a = 0;
            for (int i = 0; i < n; i++)
            {
                double A = xs[i] - e, g = ys[i] - t;
                r += A * A; o += A * g; a += g * g;
            }
            double i2 = 0.5 * JsMath.Atan2(2 * o, r - a);
            double g2 = -JsMath.Sin(i2), l = JsMath.Cos(i2);
            outBuf[0] = g2; outBuf[1] = l; outBuf[2] = g2 * e + l * t;
        }

        /* gA: line intersection; returns 0 ok, -1 parallel */
        private static int LineIsect(double[] A, double[] B, out double x, out double y)
        {
            double t = A[0] * B[1] - A[1] * B[0];
            if (Math.Abs(t) < 1e-6) { x = 0; y = 0; return -1; }
            x = (A[2] * B[1] - A[1] * B[2]) / t;
            y = (A[0] * B[2] - A[2] * B[0]) / t;
            return 0;
        }

        /* oA: separable morphology with clamped window. o=1 dilate(or), 0 erode(and). */
        private static void MorphU8(byte[] A, int e, int t, int r, int o, byte[] outBuf)
        {
            byte[] a = new byte[e * t];
            for (int i = 0; i < t; i++)
                for (int x = 0; x < e; x++)
                {
                    int g = o != 0 ? 0 : 1;
                    for (int d = -r; d <= r; d++)
                    {
                        int rr = (int)Clampd(x + d, 0, e - 1);
                        if (o != 0) g |= A[i * e + rr]; else g &= A[i * e + rr];
                    }
                    a[i * e + x] = (byte)g;
                }
            for (int i = 0; i < t; i++)
                for (int x = 0; x < e; x++)
                {
                    int g = o != 0 ? 0 : 1;
                    for (int d = -r; d <= r; d++)
                    {
                        int rr = (int)Clampd(i + d, 0, t - 1);
                        if (o != 0) g |= a[rr * e + x]; else g &= a[rr * e + x];
                    }
                    outBuf[i * e + x] = (byte)g;
                }
        }

        /* aA: separable smooth (box mean, o=0) or sliding max (o=1), radius r,
           clamped window. Float32 in/out; sums in double; deque max exactly as JS. */
        private static void SmoothF32(float[] A, int e, int t, int r, int o, float[] outBuf)
        {
            float[] a = new float[e * t];
            for (int i = 0; i < t; i++)
            {
                /* horizontal */
                double l = 0;
                int g = 0, tn = 0;
                int[] qx = new int[e + 2 * r + 2]; float[] qv = new float[e + 2 * r + 2];
                for (int h = -r; h < e + r; h++)
                {
                    float n = A[i * e + (int)Clampd(h, 0, e - 1)];
                    if (o != 0)
                    {
                        while (tn > g && qv[tn - 1] <= n) tn--;
                        qx[tn] = h; qv[tn] = n; tn++;
                        while (qx[g] < h - 2 * r) g++;
                    }
                    else
                    {
                        l += n;
                        if (h > r) l -= A[i * e + (int)Clampd(h - 2 * r - 1, 0, e - 1)];
                    }
                    if (h >= r) a[i * e + h - r] = o != 0 ? qv[g] : (float)(l / (2 * r + 1));
                }
            }
            for (int x = 0; x < e; x++)
            {
                /* vertical */
                double l = 0;
                int g = 0, tn = 0;
                int[] qy = new int[t + 2 * r + 2]; float[] qv = new float[t + 2 * r + 2];
                for (int n2 = -r; n2 < t + r; n2++)
                {
                    float s = a[(int)Clampd(n2, 0, t - 1) * e + x];
                    if (o != 0)
                    {
                        while (tn > g && qv[tn - 1] <= s) tn--;
                        qy[tn] = n2; qv[tn] = s; tn++;
                        while (qy[g] < n2 - 2 * r) g++;
                    }
                    else
                    {
                        l += s;
                        if (n2 > r) l -= a[(int)Clampd(n2 - 2 * r - 1, 0, t - 1) * e + x];
                    }
                    if (n2 >= r) outBuf[(n2 - r) * e + x] = o != 0 ? qv[g] : (float)(l / (2 * r + 1));
                }
            }
        }

        /* lApq-local box: edge-aware mean, radius r; Float32 in/out, double sums */
        private static float[] BoxLocal(float[] a, int w, int h, int r)
        {
            int n = w * h;
            float[] t = new float[n], o = new float[n];
            for (int y = 0; y < h; y++)
                for (int x = 0; x < w; x++)
                {
                    double s = 0; int c = 0;
                    for (int d = -r; d <= r; d++)
                    {
                        int xx = x + d;
                        if (xx >= 0 && xx < w) { s += a[y * w + xx]; c++; }
                    }
                    t[y * w + x] = (float)(s / c);
                }
            for (int y = 0; y < h; y++)
                for (int x = 0; x < w; x++)
                {
                    double s = 0; int c = 0;
                    for (int d = -r; d <= r; d++)
                    {
                        int yy = y + d;
                        if (yy >= 0 && yy < h) { s += t[yy * w + x]; c++; }
                    }
                    o[y * w + x] = (float)(s / c);
                }
            return o;
        }

        /* ---- lApq: quad detection ---- */
        public static int DetectLapq(PrismFrame f, List<PrismCand> outList)
        {
            int sc = (int)Math.Max(1, Math.Floor(Math.Max(f.W, f.H) / 360.0 + 0.5)); /* Math.round */
            int w = f.W / sc, h = f.H / sc;
            int n = w * h;
            float[] S = new float[n];
            for (int y = 0; y < h; y++)
                for (int x = 0; x < w; x++)
                {
                    int i = ((y * sc + (sc >> 1)) * f.W + x * sc + (sc >> 1)) * 3;
                    float m = f.P[i];
                    if (f.P[i + 1] < m) m = f.P[i + 1];
                    if (f.P[i + 2] < m) m = f.P[i + 2];
                    S[y * w + x] = (float)JsMath.Pow(m, 0.4545);
                }
            S = BoxLocal(S, w, h, 2);
            /* Otsu */
            double[] hist = new double[256];
            for (int i = 0; i < n; i++)
            {
                int b = (int)Math.Floor((double)S[i] * 255 + 0.5);
                if (b < 0) b = 0; if (b > 255) b = 255;
                hist[b]++;
            }
            double sum = 0;
            for (int i = 0; i < 256; i++) sum += i * hist[i];
            double wb = 0, sb = 0, bt = 0;
            int th0 = 128;
            for (int i = 0; i < 256; i++)
            {
                wb += hist[i];
                if (wb == 0) continue;
                double wf = n - wb;
                if (wf == 0) break;
                sb += i * hist[i];
                double mb = sb / wb, mf = (sum - sb) / wf, v = wb * wf * (mb - mf) * (mb - mf);
                if (v > bt) { bt = v; th0 = i; }
            }
            const double mg = 5.196;
            int[] dths = { 0, 14, 28, -14 };
            for (int di = 0; di < 4; di++)
            {
                int th = th0 + dths[di];
                float[] m = new float[n];
                for (int i = 0; i < n; i++) m[i] = (double)S[i] * 255 > th ? 1 : 0;
                m = BoxLocal(m, w, h, 2);
                float[] m2 = new float[n];
                for (int i = 0; i < n; i++) m2[i] = (double)m[i] > 0.01 ? 1 : 0;
                m2 = BoxLocal(m2, w, h, 2);
                byte[] mk = new byte[n];
                for (int i = 0; i < n; i++) mk[i] = (double)m2[i] > 0.99 ? (byte)1 : (byte)0;
                byte[] seen = new byte[n];
                int[] qu = new int[n];
                double bestA = 0;
                IPts bestHull = new IPts();
                for (int k = 0; k < n; k++)
                {
                    if (mk[k] == 0 || seen[k] != 0) continue;
                    int hd = 0, tl = 1;
                    IPts bd = new IPts();
                    qu[0] = k; seen[k] = 1;
                    while (hd < tl)
                    {
                        int p = qu[hd++], x = p % w, y = (p - x) / w;
                        bool ed = false;
                        int[] qs = new int[4];
                        qs[0] = x > 0 ? p - 1 : -1;
                        qs[1] = x < w - 1 ? p + 1 : -1;
                        qs[2] = y > 0 ? p - w : -1;
                        qs[3] = y < h - 1 ? p + w : -1;
                        for (int qi = 0; qi < 4; qi++)
                        {
                            int q = qs[qi];
                            if (q < 0 || mk[q] == 0) { ed = true; continue; }
                            if (seen[q] == 0) { seen[q] = 1; qu[tl++] = q; }
                        }
                        if (ed) bd.Push(x, y);
                    }
                    if (tl < 0.03 * (double)n || tl > 0.9 * (double)n) continue;
                    /* sort bd by (x,y) - stable insertion sort */
                    for (int i = 1; i < bd.N; i++)
                    {
                        int kx = bd.X[i], ky = bd.Y[i], j = i - 1;
                        while (j >= 0 && (bd.X[j] > kx || (bd.X[j] == kx && bd.Y[j] > ky))) { bd.X[j + 1] = bd.X[j]; bd.Y[j + 1] = bd.Y[j]; j--; }
                        bd.X[j + 1] = kx; bd.Y[j + 1] = ky;
                    }
                    /* hull */
                    IPts hl = new IPts();
                    {
                        IPts lo = new IPts(), up = new IPts();
                        for (int i = 0; i < bd.N; i++)
                        {
                            while (lo.N >= 2 && ICr(lo.X[lo.N - 2], lo.Y[lo.N - 2], lo.X[lo.N - 1], lo.Y[lo.N - 1], bd.X[i], bd.Y[i]) <= 0) lo.Pop();
                            lo.Push(bd.X[i], bd.Y[i]);
                        }
                        for (int i = bd.N - 1; i >= 0; i--)
                        {
                            while (up.N >= 2 && ICr(up.X[up.N - 2], up.Y[up.N - 2], up.X[up.N - 1], up.Y[up.N - 1], bd.X[i], bd.Y[i]) <= 0) up.Pop();
                            up.Push(bd.X[i], bd.Y[i]);
                        }
                        lo.Pop(); up.Pop();
                        for (int i = 0; i < lo.N; i++) hl.Push(lo.X[i], lo.Y[i]);
                        for (int i = 0; i < up.N; i++) hl.Push(up.X[i], up.Y[i]);
                    }
                    if (hl.N < 4) continue;
                    double ar = PolyAreaI(hl.X, hl.Y);
                    if (ar > bestA)
                    {
                        bestA = ar;
                        bestHull = hl;
                    }
                }
                if (bestHull.N == 0) continue;
                /* polygon simplify to 4 (int arithmetic) */
                IPts po = new IPts();
                for (int i = 0; i < bestHull.N; i++) po.Push(bestHull.X[i], bestHull.Y[i]);
                while (po.N > 4)
                {
                    long mn = (long)1e18; int at = 0;
                    for (int i = 0; i < po.N; i++)
                    {
                        int ai = (i + po.N - 1) % po.N, bi = (i + 1) % po.N;
                        long v = Math.Abs(ICr(po.X[ai], po.Y[ai], po.X[bi], po.Y[bi], po.X[i], po.Y[i]));
                        if (v < mn) { mn = v; at = i; }
                    }
                    po.RemoveAt(at);
                }
                long sa = 0;
                for (int i = 0; i < 4; i++)
                {
                    int j = (i + 1) % 4;
                    sa += (long)po.X[i] * po.Y[j] - (long)po.X[j] * po.Y[i];
                }
                if (sa < 0)
                {
                    for (int i = 0; i < 2; i++)
                    {
                        int tx = po.X[i], ty = po.Y[i];
                        po.X[i] = po.X[3 - i]; po.Y[i] = po.Y[3 - i];
                        po.X[3 - i] = tx; po.Y[3 - i] = ty;
                    }
                }
                /* scale to full res */
                DPts P = new DPts();
                for (int i = 0; i < 4; i++) P.Push((po.X[i] + 0.5) * sc, (po.Y[i] + 0.5) * sc);
                /* edge refinement */
                {
                    double[,] ln = new double[4, 4];
                    bool[] lok = new bool[4];
                    for (int i = 0; i < 4; i++)
                    {
                        double ax = P.X[i], ay = P.Y[i], bx = P.X[(i + 1) % 4], by = P.Y[(i + 1) % 4];
                        double dx = bx - ax, dy = by - ay;
                        double L = JsMath.Hypot2(dx, dy);
                        double nx = dy / L, ny = -dx / L;
                        DPts pts = new DPts();
                        for (double t = 0.15; t <= 0.851; t += 0.035)
                        {
                            double px = ax + t * dx, py = ay + t * dy;
                            double vi = 0, vo = 0; int ci = 0, co = 0; bool bad = false;
                            for (double d = -3 * sc - 2; d <= -2 * sc; d += 1)
                            {
                                double v = DetectGx(f, px + nx * d, py + ny * d);
                                if (v < 0) { bad = true; break; }
                                vi += v; ci++;
                            }
                            if (!bad) for (double d = 2 * sc; d <= 3 * sc + 2; d += 1)
                                {
                                    double v = DetectGx(f, px + nx * d, py + ny * d);
                                    if (v < 0) { bad = true; break; }
                                    vo += v; co++;
                                }
                            if (bad) continue;
                            vi /= ci; vo /= co;
                            if (vi - vo < 0.06) continue;
                            double mid = (vi + vo) / 2;
                            double prev = DetectGx(f, px - nx * 5 * sc, py - ny * 5 * sc), pd = -5 * sc;
                            if (prev < 0) continue;
                            double hit = 0; bool have = false;
                            for (double d = -5 * sc + 0.5; d <= 5 * sc; d += 0.5)
                            {
                                double v = DetectGx(f, px + nx * d, py + ny * d);
                                if (v < 0) break;
                                if (prev >= mid && v < mid) { hit = pd + ((prev - mid) / (prev - v)) * (d - pd); have = true; break; }
                                prev = v; pd = d;
                            }
                            if (have) pts.Push(px + nx * hit, py + ny * hit);
                        }
                        if (pts.N < 6) continue;
                        double[] fl = { 0, 0, 0, 0 };
                        for (int it = 0; it < 3; it++)
                        {
                            double mx = 0, my = 0;
                            for (int p2 = 0; p2 < pts.N; p2++) { mx += pts.X[p2]; my += pts.Y[p2]; }
                            mx /= pts.N; my /= pts.N;
                            double sxx = 0, sxy = 0, syy = 0;
                            for (int p2 = 0; p2 < pts.N; p2++)
                            {
                                double u = pts.X[p2] - mx, v = pts.Y[p2] - my;
                                sxx += u * u; sxy += u * v; syy += v * v;
                            }
                            double tt = 0.5 * JsMath.Atan2(2 * sxy, sxx - syy);
                            double cx = JsMath.Cos(tt), cy = JsMath.Sin(tt);
                            fl[0] = mx; fl[1] = my; fl[2] = cx; fl[3] = cy;
                            /* filter */
                            DPts kept = new DPts();
                            for (int p2 = 0; p2 < pts.N; p2++)
                                if (Math.Abs((pts.X[p2] - mx) * cy - (pts.Y[p2] - my) * cx) < 2) kept.Push(pts.X[p2], pts.Y[p2]);
                            if (kept.N < 6 || kept.N == pts.N) break;
                            pts = kept;
                        }
                        for (int q4 = 0; q4 < 4; q4++) ln[i, q4] = fl[q4];
                        lok[i] = true;
                    }
                    /* new corners */
                    double[,] np = new double[4, 2];
                    for (int i = 0; i < 4; i++)
                    {
                        int i1 = (i + 3) % 4, i2 = i;
                        if (!lok[i1] || !lok[i2]) { np[i, 0] = P.X[i]; np[i, 1] = P.Y[i]; continue; }
                        double l10 = ln[i1, 0], l11 = ln[i1, 1], l12 = ln[i1, 2], l13 = ln[i1, 3];
                        double l20 = ln[i2, 0], l21 = ln[i2, 1], l22 = ln[i2, 2], l23 = ln[i2, 3];
                        double det = l12 * l23 - l13 * l22;
                        if (Math.Abs(det) < 0.1) { np[i, 0] = P.X[i]; np[i, 1] = P.Y[i]; continue; }
                        double t = ((l20 - l10) * l23 - (l21 - l11) * l22) / det;
                        double x = l10 + t * l12, y = l11 + t * l13;
                        if (JsMath.Hypot2(x - P.X[i], y - P.Y[i]) < 14 * sc) { np[i, 0] = x; np[i, 1] = y; }
                        else { np[i, 0] = P.X[i]; np[i, 1] = P.Y[i]; }
                    }
                    for (int i = 0; i < 4; i++) { P.X[i] = np[i, 0]; P.Y[i] = np[i, 1]; }
                }
                /* candidates for each size and rotation */
                for (int sz = 0; sz < 6; sz++)
                {
                    PrismLayout l = Foundations.LayoutGet(sz);
                    double PW = l.W + 2 * mg, PH = l.H + 2 * mg;
                    for (int r = 0; r < 4; r++)
                    {
                        double[,] q = new double[4, 2];
                        for (int i = 0; i < 4; i++) { q[i, 0] = P.X[(i + r) % 4]; q[i, 1] = P.Y[(i + r) % 4]; }
                        double[,] src = { { 0, 0 }, { PW, 0 }, { PW, PH }, { 0, PH } };
                        PrismMap hh = new PrismMap();
                        if (Image.Homography(src, q, hh) != 0) continue;
                        PrismCand cand = new PrismCand { Sz = sz, R0 = 1 };
                        double[,] cc = { { mg, mg }, { l.W + mg, mg }, { l.W + mg, l.H + mg }, { mg, l.H + mg } };
                        for (int i = 0; i < 4; i++)
                        {
                            Image.MapPoint(hh, cc[i, 0], cc[i, 1], out double cx2, out double cy2);
                            cand.P[i, 0] = cx2; cand.P[i, 1] = cy2;
                        }
                        outList.Add(cand);
                    }
                }
            }
            return 0;
        }

        /* gx used by lApq edge refinement: min-channel bilinear, pow 0.4545; -1 if out of bounds */
        public static double DetectGx(PrismFrame f, double x, double y)
        {
            if (x < 0 || y < 0 || x > f.W - 1.001 || y > f.H - 1.001) return -1;
            int x0 = (int)x, y0 = (int)y;
            double tx = x - x0, ty = y - y0;
            int i = (y0 * f.W + x0) * 3, j = i + f.W * 3;
            double mni = f.P[i]; if (f.P[i + 1] < mni) mni = f.P[i + 1]; if (f.P[i + 2] < mni) mni = f.P[i + 2];
            double mni3 = f.P[i + 3]; if (f.P[i + 4] < mni3) mni3 = f.P[i + 4]; if (f.P[i + 5] < mni3) mni3 = f.P[i + 5];
            double mnj = f.P[j]; if (f.P[j + 1] < mnj) mnj = f.P[j + 1]; if (f.P[j + 2] < mnj) mnj = f.P[j + 2];
            double mnj3 = f.P[j + 3]; if (f.P[j + 4] < mnj3) mnj3 = f.P[j + 4]; if (f.P[j + 5] < mnj3) mnj3 = f.P[j + 5];
            double v = (mni * (1 - tx) + mni3 * tx) * (1 - ty) + (mnj * (1 - tx) + mnj3 * tx) * ty;
            if (v < 0) v = 0;
            return JsMath.Pow(v, 0.4545);
        }

        /* ---- lA: legacy boundary detect. Returns 0 ok, -1 "no code", -2 "no edges". ---- */
        public static int DetectLa(PrismFrame A, List<PrismCand> outList)
        {
            const double detectionWidth = 320, saturation = 0.25, darkness = 0.55;
            double e = Math.Min(1, detectionWidth / Math.Max(A.W, A.H));
            int r = (int)Math.Floor(A.W * e + 0.5), o = (int)Math.Floor(A.H * e + 0.5);
            int n = r * o;
            float[] a = new float[n], i8 = new float[n];
            double[] QT = QtInit();
            {
                float[] Pf = A.P;
                int W3 = 3 * A.W;
                double XM = A.W - 1, YM = A.H - 1;
                for (int t = 0; t < o; t++)
                {
                    double Y = t / e;
                    for (int o2 = 0; o2 < r; o2++)
                    {
                        double X = o2 / e;
                        double l, Iv;
                        if (X < 0 || Y < 0 || X >= XM || Y >= YM) { l = 1; Iv = 1; }
                        else
                        {
                            int x0 = (int)Math.Floor(X), y0 = (int)Math.Floor(Y);
                            double fx = X - x0, fy = Y - y0;
                            int b = 3 * (y0 * A.W + x0);
                            double c0 = (Pf[b] * (1 - fx) + Pf[b + 3] * fx) * (1 - fy) + (Pf[b + W3] * (1 - fx) + Pf[b + W3 + 3] * fx) * fy;
                            double c1 = (Pf[b + 1] * (1 - fx) + Pf[b + 4] * fx) * (1 - fy) + (Pf[b + W3 + 1] * (1 - fx) + Pf[b + W3 + 4] * fx) * fy;
                            double c2 = (Pf[b + 2] * (1 - fx) + Pf[b + 5] * fx) * (1 - fy) + (Pf[b + W3 + 2] * (1 - fx) + Pf[b + W3 + 5] * fx) * fy;
                            l = c0 > c1 ? (c0 > c2 ? c0 : c2) : c1 > c2 ? c1 : c2;
                            Iv = c0 < c1 ? (c0 < c2 ? c0 : c2) : c1 < c2 ? c1 : c2;
                            double ql;
                            if (!(l < 1)) ql = Image.SrgbQ(l);
                            else { double u = l * 8192; int k = (int)u; ql = QT[k] + (QT[k + 1] - QT[k]) * (u - k); }
                            if (Iv == l) Iv = ql;
                            else if (!(Iv < 1)) Iv = Image.SrgbQ(Iv);
                            else { double u = Iv * 8192; int k = (int)u; Iv = QT[k] + (QT[k + 1] - QT[k]) * (u - k); }
                            l = ql;
                        }
                        a[t * r + o2] = (float)l;
                        i8[t * r + o2] = (float)(l != 0 ? (l - Iv) / l : 0);
                    }
                }
            }
            float[] g1 = new float[n];
            SmoothF32(a, r, o, 7, 1, g1);
            float[] g = new float[n];
            SmoothF32(g1, r, o, 15, 0, g);
            byte[] I = new byte[n];
            for (int i = 0; i < n; i++)
                I[i] = ((double)i8[i] > saturation && (double)a[i] > 0.15) || (double)a[i] < darkness * Math.Max((double)g[i], 0.4) ? (byte)1 : (byte)0;
            byte[] I2 = new byte[n];
            MorphU8(I, r, o, 2, 1, I2);
            byte[] I3 = new byte[n];
            MorphU8(I2, r, o, 2, 0, I3);
            I = I3;
            /* components */
            byte[] h8 = new byte[n];
            int[] nq = new int[n];
            var comps = new List<(IPts hu, int tail, double ar, IPts boundary)>();
            for (int Ai = 0; Ai < n; Ai++)
            {
                if (I[Ai] == 0 || h8[Ai] != 0) continue;
                int e2 = 0, t2 = 1;
                IPts bd = new IPts();
                nq[0] = Ai; h8[Ai] = 1;
                while (e2 < t2)
                {
                    int A2 = nq[e2++], ix = A2 % r, gy = A2 / r;
                    bool l2 = false;
                    int[] es = new int[4];
                    es[0] = ix > 0 ? A2 - 1 : -1;
                    es[1] = ix < r - 1 ? A2 + 1 : -1;
                    es[2] = gy > 0 ? A2 - r : -1;
                    es[3] = gy < o - 1 ? A2 + r : -1;
                    for (int q2 = 0; q2 < 4; q2++)
                    {
                        int e3 = es[q2];
                        if (e3 < 0 || I[e3] == 0) l2 = true;
                        else if (h8[e3] == 0) { h8[e3] = 1; nq[t2++] = e3; }
                    }
                    if (l2) bd.Push(ix, gy);
                }
                if (t2 < 100) continue;
                /* tA(a) sorts a in place; boundary stays sorted. Boundary pixels are
                   unique, so any correct sort gives the identical order. */
                for (int i = 1; i < bd.N; i++)
                {
                    int kx = bd.X[i], ky = bd.Y[i], j = i - 1;
                    while (j >= 0 && (bd.X[j] > kx || (bd.X[j] == kx && bd.Y[j] > ky))) { bd.X[j + 1] = bd.X[j]; bd.Y[j + 1] = bd.Y[j]; j--; }
                    bd.X[j + 1] = kx; bd.Y[j + 1] = ky;
                }
                IPts hu = new IPts();
                HullOf(bd.X, bd.Y, hu);
                if (hu.N == 0) continue;
                double ar = PolyAreaI(hu.X, hu.Y);
                int mnx = hu.X[0], mxx = hu.X[0], mny = hu.Y[0], mxy = hu.Y[0];
                for (int i2 = 1; i2 < hu.N; i2++)
                {
                    if (hu.X[i2] < mnx) mnx = hu.X[i2]; if (hu.X[i2] > mxx) mxx = hu.X[i2];
                    if (hu.Y[i2] < mny) mny = hu.Y[i2]; if (hu.Y[i2] > mxy) mxy = hu.Y[i2];
                }
                double Q = (double)(mxx - mnx) / (double)(mxy - mny);
                if ((double)t2 / ar < 0.04 || Q < 0.4 || Q > 2.5) continue;
                comps.Add((hu, t2, ar, bd));
            }
            if (comps.Count == 0) return -1;
            /* stable sort desc by ar */
            var compArr = comps.ToArray();
            for (int i = 1; i < compArr.Length; i++)
            {
                var c = compArr[i]; int j = i - 1;
                while (j >= 0 && compArr[j].ar < c.ar) { compArr[j + 1] = compArr[j]; j--; }
                compArr[j + 1] = c;
            }
            int found = 0;
            for (int ci = 0; ci < compArr.Length && ci < 3; ci++)
            {
                var cp = compArr[ci];
                /* simplify: t = hull as double points */
                DPts t = new DPts();
                for (int i = 0; i < cp.hu.N; i++) t.Push(cp.hu.X[i], cp.hu.Y[i]);
                while (t.N > 4)
                {
                    double best = double.PositiveInfinity; int at = 0;
                    for (int i = 0; i < t.N; i++)
                    {
                        int pi = (i + t.N - 1) % t.N, ni = (i + 1) % t.N;
                        double v = Math.Abs(DCr(t.X[pi], t.Y[pi], t.X[i], t.Y[i], t.X[ni], t.Y[ni])) / JsMath.Hypot2(t.X[ni] - t.X[pi], t.Y[ni] - t.Y[pi]);
                        if (v < best) { best = v; at = i; }
                    }
                    if (best > 0.7) break;
                    t.RemoveAt(at);
                }
                /* edges: 4 longest */
                var edges = new List<(int i, double ax, double ay, double bx, double by, double len)>();
                for (int i = 0; i < t.N; i++)
                {
                    int ni = (i + 1) % t.N;
                    edges.Add((i, t.X[i], t.Y[i], t.X[ni], t.Y[ni], JsMath.Hypot2(t.X[i] - t.X[ni], t.Y[i] - t.Y[ni])));
                }
                /* sort desc len (stable), take 4, sort asc i (stable) */
                var edgeArr = edges.ToArray();
                for (int i = 1; i < edgeArr.Length; i++)
                {
                    var c = edgeArr[i]; int j = i - 1;
                    while (j >= 0 && edgeArr[j].len < c.len) { edgeArr[j + 1] = edgeArr[j]; j--; }
                    edgeArr[j + 1] = c;
                }
                var four = new (int i, double ax, double ay, double bx, double by, double len)[4];
                for (int i = 0; i < 4; i++) four[i] = edgeArr[i];
                for (int i = 1; i < 4; i++)
                {
                    var c = four[i]; int j = i - 1;
                    while (j >= 0 && four[j].i > c.i) { four[j + 1] = four[j]; j--; }
                    four[j + 1] = c;
                }
                double[,] ls = new double[4, 3];
                bool ok = true;
                for (int i = 0; i < 4; i++)
                {
                    double dx = four[i].bx - four[i].ax, dy = four[i].by - four[i].ay;
                    double l = JsMath.Hypot2(dx, dy);
                    /* boundary filter |eA|/l < 2 */
                    var fx = new List<double>(); var fy = new List<double>();
                    for (int b = 0; b < cp.boundary.N; b++)
                        if (Math.Abs(DCr(four[i].ax, four[i].ay, four[i].bx, four[i].by, cp.boundary.X[b], cp.boundary.Y[b])) / l < 2)
                        {
                            fx.Add(cp.boundary.X[b]); fy.Add(cp.boundary.Y[b]);
                        }
                    double[] lsRow = new double[3];
                    if (fx.Count >= 2) LineFit(fx, fy, lsRow);
                    else
                    {
                        var ex = new List<double> { four[i].ax, four[i].bx };
                        var ey = new List<double> { four[i].ay, four[i].by };
                        LineFit(ex, ey, lsRow);
                    }
                    ls[i, 0] = lsRow[0]; ls[i, 1] = lsRow[1]; ls[i, 2] = lsRow[2];
                }
                /* corners */
                double[,] quad = new double[4, 2];
                for (int i = 0; i < 4; i++)
                {
                    double[] l1 = { ls[(i + 3) % 4, 0], ls[(i + 3) % 4, 1], ls[(i + 3) % 4, 2] };
                    double[] l2 = { ls[i, 0], ls[i, 1], ls[i, 2] };
                    if (LineIsect(l1, l2, out double qx, out double qy) != 0) { ok = false; break; }
                    quad[i, 0] = (qx + 0.5) / e;
                    quad[i, 1] = (qy + 0.5) / e;
                }
                if (ok)
                {
                    PrismCand cand = new PrismCand { Sz = -1, R0 = 0 };
                    for (int i = 0; i < 4; i++) { cand.P[i, 0] = quad[i, 0]; cand.P[i, 1] = quad[i, 1]; }
                    outList.Add(cand);
                    found++;
                }
            }
            if (found == 0) return -2;
            return 0;
        }

        /* lAp: lApq candidates + lA candidates (errors swallowed as in JS) */
        public static int DetectLap(PrismFrame f, List<PrismCand> outList, out string err)
        {
            err = null;
            int na = outList.Count;
            DetectLapq(f, outList); /* lApq never throws in JS except OOM */
            int ra = outList.Count - na;
            int rb = DetectLa(f, outList);
            if (rb != 0 && ra == 0)
            {
                err = rb == -1 ? "No code found. Use a plain background with a wide white margin." : "Could not fit four edges";
                return rb;
            }
            return 0;
        }

        private static double[] qtTable;
        private static double[] QtInit()
        {
            if (qtTable != null) return qtTable;
            qtTable = new double[8194];
            for (int k = 0; k < 8194; k++) qtTable[k] = Image.SrgbQ(k / 8192.0);
            return qtTable;
        }
    }
}
