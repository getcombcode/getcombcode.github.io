// PrismClassify.cs - worker classify layer: kdtree (sA), mesh (X, QA), calibrate (CA),
// llr (BA), header decode (fA), classify (uA incl. Veil and DD branches).
// Transliterated from ports/c/reader/prism_classify.c.
using System;
using System.Collections.Generic;

namespace Prism.Reader
{
    internal struct KdHit { public int Id; public double D; }

    internal sealed class KdTree
    {
        private sealed class Node { public int Id, Axis; public Node Left, Right; }
        private readonly double[] xs, ys;
        private readonly Node root;
        public KdTree(double[] xs, double[] ys, int n)
        {
            this.xs = xs; this.ys = ys;
            int[] ids = new int[n];
            for (int i = 0; i < n; i++) ids[i] = i;
            root = Build(ids, 0, n, 0);
        }
        private Node Build(int[] ids, int start, int n, int axis)
        {
            if (n == 0) return null;
            Array.Sort(ids, start, n, Comparer<int>.Create((a, b) =>
            {
                double d = axis != 0 ? ys[a] - ys[b] : xs[a] - xs[b];
                if (d != 0) return d < 0 ? -1 : 1;
                return a - b;
            }));
            int a2 = n >> 1;
            Node nd = new Node { Id = ids[start + a2], Axis = axis };
            nd.Left = Build(ids, start, a2, 1 - axis);
            nd.Right = Build(ids, start + a2 + 1, n - a2 - 1, 1 - axis);
            return nd;
        }
        private void QueryRec(Node l, double r, double o, int a, int excl, KdHit[] g, ref int gn)
        {
            if (l == null) return;
            double hx = xs[l.Id], hy = ys[l.Id];
            double n2 = hx - r, s = hy - o, C = n2 * n2 + s * s;
            if (l.Id != excl)
            {
                int A2 = 0;
                for (; A2 < gn && (g[A2].D < C || (g[A2].D == C && g[A2].Id < l.Id)); A2++) { }
                if (A2 < a)
                {
                    int newn = gn + 1; if (newn > a) newn = a;
                    for (int k = newn - 1; k > A2; k--) g[k] = g[k - 1];
                    g[A2].Id = l.Id; g[A2].D = C;
                    gn = newn;
                }
            }
            double Q = l.Axis != 0 ? o - hy : r - hx;
            Node E = Q < 0 ? l.Left : l.Right, B = Q < 0 ? l.Right : l.Left;
            QueryRec(E, r, o, a, excl, g, ref gn);
            if (gn < a || Q * Q <= g[gn - 1].D) QueryRec(B, r, o, a, excl, g, ref gn);
        }
        public int Query(double x, double y, int a, int excl, KdHit[] g)
        {
            int gn = 0;
            QueryRec(root, x, y, a, excl, g, ref gn);
            return gn;
        }
    }

    internal struct PrismMeshPt { public double X, Y, Dx, Dy; }

    internal sealed class PrismMesh
    {
        public int N;
        public PrismMeshPt[] Pts;
        public KdTree Tree;
    }

    internal sealed class PrismRef
    {
        public PrismCell C;
        public double[] O = new double[3];
        public double[] E = new double[3];
        public double[] Res = new double[3];
    }

    internal sealed class PrismCalib
    {
        public double[][] M = { new double[4], new double[4], new double[4] };
        public double Sigma;
        public PrismRef[] Refs; public int NRefs;
        public KdTree Tree;
    }

    internal static class Classify
    {
        private const string ErrSing = "geometry:Singular geometry";

        private static double MedianJs(double[] A, int n)
        {
            Array.Sort(A, 0, n);
            return A[n >> 1];
        }

        public static void MeshEval(PrismMesh m, double x, double y, double[] outBuf)
        {
            if (m == null || m.N == 0) { outBuf[0] = 0; outBuf[1] = 0; return; }
            KdHit[] g = new KdHit[4];
            int gn = m.Tree.Query(x, y, 4, -1, g);
            double a = 0, i2 = 0, s = 0;
            for (int k = 0; k < gn; k++)
            {
                double e = 1 / (g[k].D + 0.05);
                a += m.Pts[g[k].Id].Dx * e; i2 += m.Pts[g[k].Id].Dy * e; s += e;
            }
            outBuf[0] = a / s; outBuf[1] = i2 / s;
        }

        private static void EdgeVec(PrismMap A, double e, double t, double r, double o, double[] outBuf)
        {
            Image.MapPoint(A, e, t, out double ax, out double ay);
            Image.MapPoint(A, e + r, t + o, out double bx, out double by);
            outBuf[0] = bx - ax; outBuf[1] = by - ay;
        }

        private static PrismMesh QaBuild(PrismFrame A, PrismMap e, PrismLayout t, int r, double[] o, PrismMesh a, bool dense)
        {
            double[,] lab = new double[9, 3], pal = new double[9, 3];
            Image.PalDump(pal, lab);
            double[] ev = new double[2];
            EdgeVec(e, t.W / 2, t.H / 2, 1, 0, ev);
            double g = JsMath.Hypot2(ev[0], ev[1]);
            PrismMesh m = new PrismMesh();
            m.Pts = new PrismMeshPt[t.Known.Length];
            double[] i2 = new double[2], I2 = new double[2], C = new double[3], U2 = new double[3], labS = new double[3];
            for (int ci = 0; ci < t.Known.Length; ci++)
            {
                PrismCell tc = t.Known[ci];
                if (!dense && tc.Role != (int)Role.Pilot) continue;
                I2[0] = 0; I2[1] = 0;
                Image.MapPoint(e, tc.X, tc.Y, out i2[0], out i2[1]);
                if (a != null) MeshEval(a, tc.X, tc.Y, I2);
                double h = double.PositiveInfinity;
                double ndx = 0, ndy = 0;
                int s = Image.KnownSymbol(tc, r);
                for (int e2 = -2; e2 <= 2; e2++)
                    for (int r2 = -2; r2 <= 2; r2++)
                    {
                        double a2 = I2[0] + 0.3 * r2 * g, l2 = I2[1] + 0.3 * e2 * g;
                        Image.FrameSample(A, i2[0] + a2, i2[1] + l2, C);
                        C[0] /= o[0]; C[1] /= o[1]; C[2] /= o[2];
                        Image.LabOf(C, U2);
                        labS[0] = lab[s, 0]; labS[1] = lab[s, 1]; labS[2] = lab[s, 2];
                        double Q = Image.LabDist2(U2, labS);
                        double E = (0.2 * (a2 * a2 + l2 * l2)) / (g * g);
                        if (Q + E < h) { h = Q + E; ndx = a2; ndy = l2; }
                    }
                m.Pts[m.N].X = tc.X; m.Pts[m.N].Y = tc.Y;
                m.Pts[m.N].Dx = ndx; m.Pts[m.N].Dy = ndy;
                m.N++;
            }
            if (m.N != 0)
            {
                double[] xs = new double[m.N], ys = new double[m.N];
                for (int i = 0; i < m.N; i++) { xs[i] = m.Pts[i].X; ys[i] = m.Pts[i].Y; }
                KdTree tr = new KdTree(xs, ys, m.N);
                double gate = (dense ? 0.8 : 0.3) * g;
                bool[] keepf = new bool[m.N];
                KdHit[] hits = new KdHit[8];
                for (int i = 0; i < m.N; i++)
                {
                    int hn = tr.Query(m.Pts[i].X, m.Pts[i].Y, 8, i, hits);
                    bool keep = true;
                    if (hn != 0)
                    {
                        double[] dxs = new double[hn], dys = new double[hn];
                        for (int k = 0; k < hn; k++) { dxs[k] = m.Pts[hits[k].Id].Dx; dys[k] = m.Pts[hits[k].Id].Dy; }
                        double mx = MedianJs(dxs, hn), my = MedianJs(dys, hn);
                        keep = JsMath.Hypot2(m.Pts[i].Dx - mx, m.Pts[i].Dy - my) <= gate;
                    }
                    keepf[i] = keep;
                }
                int w = 0;
                for (int i = 0; i < m.N; i++) if (keepf[i]) m.Pts[w++] = m.Pts[i];
                m.N = w;
            }
            {
                double[] xs = new double[m.N], ys = new double[m.N];
                for (int i = 0; i < m.N; i++) { xs[i] = m.Pts[i].X; ys[i] = m.Pts[i].Y; }
                m.Tree = new KdTree(xs, ys, m.N);
            }
            return m;
        }
        public static PrismMesh QaBuildMesh(PrismFrame A, PrismMap e, PrismLayout t, int r, double[] o, PrismMesh a) => QaBuild(A, e, t, r, o, a, false);
        public static PrismMesh QaBuildDenseMesh(PrismFrame A, PrismMap e, PrismLayout t, int r, double[] o, PrismMesh a) => QaBuild(A, e, t, r, o, a, true);

        public static int Calibrate(PrismFrame A, PrismMap e, PrismLayout t, int r, double[] o, PrismMesh a, out PrismCalib outCb, out string err)
        {
            double[,] pal = new double[9, 3], lab = new double[9, 3];
            Image.PalDump(pal, lab);
            PrismCalib cb = new PrismCalib();
            outCb = cb; err = null;
            cb.Refs = new PrismRef[t.Known.Length];
            double[] smp = new double[3], mv = new double[2];
            for (int ci = 0; ci < t.Known.Length; ci++)
            {
                PrismCell tc = t.Known[ci];
                int s = Image.KnownSymbol(tc, r);
                double mdx = 0, mdy = 0;
                if (a != null) { MeshEval(a, tc.X, tc.Y, mv); mdx = mv[0]; mdy = mv[1]; }
                Image.SampleCellEx(A, e, tc, o, mdx, mdy, 0, smp);
                if (!(8 == s || !(smp[0] > 0.9 && smp[1] > 0.9 && smp[2] > 0.9))) continue;
                PrismRef rf = new PrismRef { C = tc };
                rf.O[0] = smp[0]; rf.O[1] = smp[1]; rf.O[2] = smp[2];
                rf.E[0] = pal[s, 0]; rf.E[1] = pal[s, 1]; rf.E[2] = pal[s, 2];
                cb.Refs[cb.NRefs++] = rf;
            }
            double[,] g = new double[4, 4]; double[,] h = new double[3, 4];
            for (int ri = 0; ri < cb.NRefs; ri++)
            {
                double[] e2 = { cb.Refs[ri].O[0], cb.Refs[ri].O[1], cb.Refs[ri].O[2], 1 };
                for (int t2 = 0; t2 < 4; t2++)
                {
                    for (int A2 = 0; A2 < 4; A2++) g[t2, A2] += e2[t2] * e2[A2];
                    for (int r2 = 0; r2 < 3; r2++) h[r2, t2] += e2[t2] * cb.Refs[ri].E[r2];
                }
            }
            for (int A2 = 0; A2 < 4; A2++) g[A2, A2] += 0.001;
            for (int c = 0; c < 3; c++)
            {
                double[] gflat = new double[16];
                for (int i2 = 0; i2 < 4; i2++) for (int j = 0; j < 4; j++) gflat[i2 * 4 + j] = g[i2, j];
                double[] hc = { h[c, 0], h[c, 1], h[c, 2], h[c, 3] };
                if (Image.SolveN(4, gflat, hc, cb.M[c]) != 0) { err = ErrSing; return -1; }
            }
            for (int ri = 0; ri < cb.NRefs; ri++)
            {
                double[] o2 = cb.Refs[ri].O, E2 = cb.Refs[ri].E;
                for (int c = 0; c < 3; c++)
                {
                    double v = cb.M[c][0] * o2[0] + cb.M[c][1] * o2[1] + cb.M[c][2] * o2[2] + cb.M[c][3];
                    cb.Refs[ri].Res[c] = E2[c] - v;
                }
            }
            {
                double[] xs = new double[cb.NRefs], ys = new double[cb.NRefs];
                for (int i = 0; i < cb.NRefs; i++) { xs[i] = cb.Refs[i].C.X; ys[i] = cb.Refs[i].C.Y; }
                cb.Tree = new KdTree(xs, ys, cb.NRefs);
            }
            double[] B = new double[Math.Max(cb.NRefs, 1)];
            int nb = 0;
            double[] cor = new double[3], u1 = new double[3], u2 = new double[3];
            for (int ri = 0; ri < cb.NRefs; ri++)
            {
                if (cb.Refs[ri].C.Role != (int)Role.Pilot) continue;
                CalibCorrection(cb, cb.Refs[ri].O, cb.Refs[ri].C, cor);
                Image.LabOf(cor, u1); Image.LabOf(cb.Refs[ri].E, u2);
                B[nb++] = Math.Sqrt(Image.LabDist2(u1, u2));
            }
            double med = nb != 0 ? MedianJs(B, nb) : 6;
            cb.Sigma = Cm.Fmax(6, 1.4 * med);
            return 0;
        }

        public static void CalibCorrection(PrismCalib cb, double[] rgb, PrismCell c, double[] outBuf)
        {
            double[] t2 = new double[3];
            for (int i = 0; i < 3; i++) t2[i] = cb.M[i][0] * rgb[0] + cb.M[i][1] * rgb[1] + cb.M[i][2] * rgb[2] + cb.M[i][3];
            if (Flags.Calmed != 0)
            {
                KdHit[] hits = new KdHit[10];
                int hn = cb.Tree.Query(c.X, c.Y, 10, -1, hits);
                for (int i = 0; i < 3; i++)
                {
                    double[] rr = new double[Math.Max(hn, 1)];
                    for (int k = 0; k < hn; k++) rr[k] = cb.Refs[hits[k].Id].Res[i];
                    double m2 = hn != 0 ? MedianJs(rr, hn) : 0;
                    outBuf[i] = Cm.Clamp01(t2[i] + m2);
                }
                return;
            }
            KdHit[] hits6 = new KdHit[6];
            int hn6 = cb.Tree.Query(c.X, c.Y, 6, -1, hits6);
            double o2 = 0; double[] a2 = new double[3];
            for (int k = 0; k < hn6; k++)
            {
                double w = 1 / (hits6[k].D + 0.05);
                o2 += w;
                for (int i = 0; i < 3; i++) a2[i] += w * cb.Refs[hits6[k].Id].Res[i];
            }
            for (int i = 0; i < 3; i++) outBuf[i] = Cm.Clamp01(t2[i] + a2[i] / o2);
        }

        public static void LlrBits(double[] rgb, int mode, double sigma, int glare, double[] outBuf)
        {
            if (glare != 0) { outBuf[0] = 0; outBuf[1] = 0; outBuf[2] = 0; return; }
            double[,] lab = new double[9, 3], pal = new double[9, 3];
            double[] o2 = new double[3], h2 = new double[8], i2 = new double[8], lr = new double[3];
            Image.PalDump(pal, lab);
            Image.LabOf(rgb, o2);
            int na = mode != 0 ? 2 : 8;
            for (int k = 0; k < na; k++)
            {
                int A2 = mode != 0 ? (k != 0 ? 8 : 0) : k;
                lr[0] = lab[A2, 0]; lr[1] = lab[A2, 1]; lr[2] = lab[A2, 2];
                i2[k] = -Image.LabDist2(o2, lr) / (2 * sigma * sigma);
            }
            double g2 = i2[0];
            for (int k = 1; k < na; k++) if (i2[k] > g2) g2 = i2[k];
            for (int k = 0; k < na; k++) h2[k] = JsMath.Exp(i2[k] - g2);
            int nvals = mode != 0 ? 1 : 3;
            for (int A2 = 0; A2 < nvals; A2++)
            {
                double t2 = 1e-6, r2 = 1e-6;
                for (int k = 0; k < na; k++)
                {
                    int v = mode != 0 ? (k != 0 ? 8 : 0) : k;
                    int bit = mode != 0 ? (0 == v ? 1 : 0) : ((v ^ (v >> 1)) >> (2 - A2)) & 1;
                    if (bit != 0) t2 += h2[k]; else r2 += h2[k];
                }
                outBuf[A2] = Cm.Fmax(-12, Cm.Fmin(12, JsMath.Log(r2 / t2)));
            }
        }

        public static int HeaderDecode24(float[] A, out PrismHeader outH, out string err)
        {
            outH = default; err = null;
            byte[] e = new byte[24];
            for (int i = 0; i < 24; i++) e[i] = (byte)(A[i] < 0 ? 1 : 0);
            int t2 = 0, o = 0, a = 0, i2, g, l = 0, I = 0;
            for (int k = 0; k < 3; k++) o = (o << 1) | e[t2++];
            for (int k = 0; k < 2; k++) a = (a << 1) | e[t2++];
            i2 = e[t2++]; g = e[t2++];
            for (int k = 0; k < 13; k++) l = (l << 1) | e[t2++];
            for (int k = 0; k < 4; k++) I = (I << 1) | e[t2++];
            if (Foundations.Crc4Bits(e, 20) != I || o > 5) { err = "header:Header checksum did not pass"; return -1; }
            PrismCapacity cap = new PrismCapacity();
            Foundations.CapacityGet(o, a, i2, cap);
            if (l > cap.Payload) { err = "header:Invalid length"; return -1; }
            outH = new PrismHeader { Size = o, Ecc = a, Mode = i2, Type = g, Length = l };
            return 0;
        }

        private static int[] cA; 
        private static void CaInit()
        {
            if (cA != null) return;
            int[] t = new int[24];
            for (int e = 0; e < 24; e++)
            {
                if (e >= 20) { t[e] = 1 << (23 - e); continue; }
                byte[] t2 = new byte[20]; t2[e] = 1;
                t[e] = Foundations.Crc4Bits(t2, 20);
            }
            cA = t;
        }

        private struct HCand { public PrismHeader H; public double Cost; }

        private static List<PrismHeader> HeaderCandidates(float[] h, int size, int mode)
        {
            CaInit();
            List<HCand> hc = new List<HCand>();
            float[] r2 = (float[])h.Clone();
            for (int A2 = 0; A2 < 3; A2++) r2[A2] = ((size >> (2 - A2)) & 1) != 0 ? -36f : 36f;
            r2[5] = mode != 0 ? -36f : 36f;
            void Try(int[] subset, int ns)
            {
                int i2;
                {
                    byte[] ib = new byte[24];
                    for (int k = 0; k < 24; k++) ib[k] = (byte)(r2[k] < 0 ? 1 : 0);
                    i2 = Foundations.Crc4Bits(ib, 20);
                    int tail = 0;
                    for (int k = 20; k < 24; k++) tail = (tail << 1) | ib[k];
                    i2 ^= tail;
                }
                for (int k = 0; k < ns; k++)
                {
                    int A3 = subset[k];
                    if ((r2[A3] < 0) != (-r2[A3] < 0)) i2 ^= cA[A3];
                }
                if (i2 != 0) return;
                float[] l2 = (float[])r2.Clone();
                double I2 = 0;
                for (int k = 0; k < ns; k++) { l2[subset[k]] = -l2[subset[k]]; I2 += Math.Abs((double)h[subset[k]]); }
                if (HeaderDecode24(l2, out PrismHeader hd, out _) == 0 && hd.Size == size && hd.Mode == mode && hc.Count < 600)
                    hc.Add(new HCand { H = hd, Cost = I2 });
            }
            int[] o2 = new int[20]; int no = 0;
            for (int k = 0; k < 24; k++) if (k != 0 && k != 1 && k != 2 && k != 5) o2[no++] = k;
            for (int i = 1; i < no; i++)
            {
                int c = o2[i], j = i - 1;
                while (j >= 0 && Math.Abs((double)h[o2[j]]) > Math.Abs((double)h[c])) { o2[j + 1] = o2[j]; j--; }
                o2[j + 1] = c;
            }
            if (no > 12) no = 12;
            Try(new int[0], 0);
            for (int A2 = 0; A2 < no; A2++)
            {
                Try(new[] { o2[A2] }, 1);
                for (int e2 = A2 + 1; e2 < no; e2++)
                {
                    Try(new[] { o2[A2], o2[e2] }, 2);
                    for (int t2 = e2 + 1; t2 < no; t2++) Try(new[] { o2[A2], o2[e2], o2[t2] }, 3);
                }
            }
            for (int i = 1; i < hc.Count; i++)
            {
                HCand c = hc[i]; int j = i - 1;
                while (j >= 0 && hc[j].Cost > c.Cost) { hc[j + 1] = hc[j]; j--; }
                hc[j + 1] = c;
            }
            List<PrismHeader> res = new List<PrismHeader>();
            for (int i = 0; i < hc.Count && res.Count < 12; i++)
            {
                bool dup = false;
                foreach (var x in res) if (x.Equals(hc[i].H)) { dup = true; break; }
                if (!dup) res.Add(hc[i].H);
            }
            return res;
        }

        private static void MeshOff(PrismMesh mesh, PrismCell tc, out double mdx, out double mdy)
        {
            mdx = 0; mdy = 0;
            if (mesh != null) { double[] mv = new double[2]; MeshEval(mesh, tc.X, tc.Y, mv); mdx = mv[0]; mdy = mv[1]; }
        }

        private static double G(double v) => JsMath.Pow(Cm.Fmax(0, Cm.Fmin(1, v)), 0.4545);

        private sealed class VPt
        {
            public double[] B = new double[28]; public double[] O = new double[3]; public int S; public double W;
            public VPt Clone() { VPt p = new VPt { S = S, W = W }; Array.Copy(B, p.B, 28); Array.Copy(O, p.O, 3); return p; }
        }

        private sealed class Gauss8 { public double[] M = new double[3], V = new double[9]; public double Dt; }

        public static int UA(PrismFrame A, PrismMap e, PrismLayout r, int o, double[] a, PrismMesh mesh, out PrismClassify outC, out string err)
        {
            PrismClassify oc = new PrismClassify();
            outC = oc; err = null;
            if (Flags.Mix != 0 && o == 0)
            {
                Budget.FastDeadlineSet(Budget.OverallDeadlineGet());
                double[] fit = Mix.MixFit(A, e.H, r);
                PrismPayload z = Mix.MixRecover(A, fit, r, null);
                if (z != null)
                {
                    oc.MixDecoded = z;
                    oc.Header = z.Header;
                    oc.Headers[0] = z.Header; oc.NHeaders = 1;
                    oc.Stream = null; oc.NStream = 0;
                    oc.KnownMatch = 1; oc.Sigma = 6;
                    return 0;
                }
            }
            if (Calibrate(A, e, r, o, a, mesh, out PrismCalib cb, out string cerr) != 0) { err = cerr; return -1; }
            float[] h = new float[24];
            double[] smp = new double[3], cor = new double[3], llr = new double[3];
            for (int hi = 0; hi < r.Headers.Length; hi++)
            {
                PrismCell tc = r.Headers[hi];
                MeshOff(mesh, tc, out double mdx, out double mdy);
                Image.SampleCellEx(A, e, tc, a, mdx, mdy, 0, smp);
                CalibCorrection(cb, smp, tc, cor);
                LlrBits(cor, 1, cb.Sigma, 0, llr);
                h[tc.Header % 24] = (float)((double)h[tc.Header % 24] + llr[0]);
            }
            Array.Copy(h, oc.Hb, 24);
            List<PrismHeader> n = HeaderCandidates(h, r.Size, o);
            List<PrismHeader> nf = new List<PrismHeader>();
            foreach (var hv in n)
            {
                if (hv.Length != 0) { nf.Add(hv); continue; }
                if (HeaderDecode24(h, out PrismHeader hd, out _) == 0 && hd.Equals(hv)) nf.Add(hv);
            }
            n = nf;
            if (n.Count == 0) { err = "header:Header checksum did not pass"; return -1; }
            PrismHeader s = n[0];
            if (s.Size != r.Size || s.Mode != o) { err = "header:Header conflicts with geometry"; return -1; }
            oc.Header = s;
            oc.NHeaders = n.Count;
            for (int i = 0; i < n.Count; i++) oc.Headers[i] = n[i];
            int nData = r.Data.Length;
            int stride = o != 0 ? 1 : 3;
            oc.NStream = nData * stride;
            oc.Stream = new float[oc.NStream];
            oc.Points = new PrismPointConf[nData];
            oc.NPoints = nData;
            oc.ExtGlare = new int[nData]; oc.NExtGlare = 0;
            oc.GlareSamples = new PrismGlareSample[nData]; oc.NGlare = 0;
            int f = 0;
            double[] I2 = new double[3], h2 = new double[3], s2 = new double[3];
            for (int di = 0; di < nData; di++)
            {
                PrismCell tc = r.Data[di];
                MeshOff(mesh, tc, out double mdx, out double mdy);
                Image.SampleCellEx(A, e, tc, a, mdx, mdy, 0, I2);
                CalibCorrection(cb, I2, tc, h2);
                bool n2 = o == 0 && I2[0] > 0.9 && I2[1] > 0.9 && I2[2] > 0.9;
                LlrBits(h2, o, cb.Sigma, n2 ? 1 : 0, s2);
                int ns = o != 0 ? 1 : 3;
                if (o == 0 && r.Size <= 1 && !n2 && I2[0] > 0.7 && I2[1] > 0.7 && I2[2] > 0.7)
                    oc.ExtGlare[oc.NExtGlare++] = f;
                if (n2 && r.Size <= 1)
                {
                    oc.GlareSamples[oc.NGlare].At = f;
                    oc.GlareSamples[oc.NGlare].Cv = new[] { h2[0], h2[1], h2[2] };
                    oc.NGlare++;
                }
                for (int A2 = 0; A2 < ns; A2++) oc.Stream[f++] = (float)s2[A2];
                double mn = Math.Abs(s2[0]);
                for (int A2 = 1; A2 < ns; A2++) if (Math.Abs(s2[A2]) < mn) mn = Math.Abs(s2[A2]);
                oc.Points[di].X = tc.X; oc.Points[di].Y = tc.Y;
                oc.Points[di].Confidence = mn / 12;
            }
            double[,] pal = new double[9, 3], lab = new double[9, 3];
            if (Flags.Veil != 0 && o == 0) Veil(A, e, r, o, a, mesh, oc, pal, lab);
            if (Flags.Dd != 0 && o == 0) Dd(A, e, r, o, a, mesh, oc, cb, pal, lab);
            {
                int c = 0;
                for (int ri = 0; ri < cb.NRefs; ri++)
                {
                    CalibCorrection(cb, cb.Refs[ri].O, cb.Refs[ri].C, cor);
                    if (Image.NearestSym(cor, o, out double d2) == Image.KnownSymbol(cb.Refs[ri].C, o)) c++;
                }
                oc.KnownMatch = cb.NRefs != 0 ? (double)c / cb.NRefs : double.NaN;
            }
            oc.Sigma = cb.Sigma;
            return 0;
        }

        private static void Veil(PrismFrame A, PrismMap e, PrismLayout r, int o, double[] a, PrismMesh mesh, PrismClassify oc, double[,] pal, double[,] lab)
        {
            Image.PalDump(pal, lab);
            double[][] vP = new double[8][];
            for (int s2 = 0; s2 < 8; s2++)
            {
                vP[s2] = new double[3];
                for (int c = 0; c < 3; c++) vP[s2][c] = JsMath.Pow(Cm.Fmax(0, Cm.Fmin(1, pal[s2, c])), 0.4545);
            }
            void VB(double x, double y, double[] q)
            {
                double u = (2.0 * x) / r.W - 1, w2 = (2.0 * y) / r.H - 1;
                int n_ = 0;
                for (int d = 0; d <= 6; d++) for (int k = 0; k <= d; k++)
                        q[n_++] = JsMath.Pow(u, d - k) * JsMath.Pow(w2, k);
            }
            List<VPt> vA = new List<VPt>();
            double[] smp = new double[3];
            for (int ci = 0; ci < r.Known.Length; ci++)
            {
                PrismCell tc = r.Known[ci];
                int s2 = Image.KnownSymbol(tc, o);
                if (s2 < 0 || s2 >= 8) continue;
                MeshOff(mesh, tc, out double mdx, out double mdy);
                Image.SampleCellEx(A, e, tc, a, mdx, mdy, 0, smp);
                VPt p = new VPt();
                VB(tc.X, tc.Y, p.B);
                for (int c = 0; c < 3; c++) p.O[c] = JsMath.Pow(Cm.Fmax(0, Cm.Fmin(1, smp[c])), 0.4545);
                p.S = s2; p.W = 1;
                vA.Add(p);
            }
            int nvA = vA.Count;
            int vNn = r.Data.Length;
            VPt[] vX = new VPt[vNn];
            for (int di = 0; di < vNn; di++)
            {
                PrismCell tc = r.Data[di];
                MeshOff(mesh, tc, out double mdx, out double mdy);
                Image.SampleCellEx(A, e, tc, a, mdx, mdy, 0, smp);
                VPt p = new VPt();
                VB(tc.X, tc.Y, p.B);
                for (int c = 0; c < 3; c++) p.O[c] = JsMath.Pow(Cm.Fmax(0, Cm.Fmin(1, smp[c])), 0.4545);
                p.S = 0; p.W = 1;
                vX[di] = p;
            }
            if (nvA < 40) return;
            const int vN = 28, vM = 56;
            void VS(double[][] Mx, double[] y, double[] z)
            {
                for (int c = 0; c < vM; c++)
                {
                    int p2 = c;
                    for (int k = c + 1; k < vM; k++) if (Math.Abs(Mx[k][c]) > Math.Abs(Mx[p2][c])) p2 = k;
                    double[] tm = Mx[c]; Mx[c] = Mx[p2]; Mx[p2] = tm;
                    double ty = y[c]; y[c] = y[p2]; y[p2] = ty;
                    double dv = Mx[c][c]; if (!(dv != 0.0)) dv = 1e-12;
                    for (int k = c + 1; k < vM; k++)
                    {
                        double f2 = Mx[k][c] / dv;
                        if (f2 != 0)
                        {
                            for (int j = c; j < vM; j++) Mx[k][j] -= f2 * Mx[c][j];
                            y[k] -= f2 * y[c];
                        }
                    }
                }
                for (int c = 0; c < vM; c++) z[c] = 0;
                for (int c = vM - 1; c >= 0; c--)
                {
                    double sm = y[c];
                    for (int j = c + 1; j < vM; j++) sm -= Mx[c][j] * z[j];
                    double dv = Mx[c][c]; if (!(dv != 0.0)) dv = 1e-12;
                    z[c] = sm / dv;
                }
            }
            double[][] cf = { new double[56], new double[56], new double[56] };
            void VF(List<VPt> pts2, int npts)
            {
                for (int c = 0; c < 3; c++)
                {
                    double[][] Mx = new double[vM][];
                    for (int k = 0; k < vM; k++) Mx[k] = new double[vM];
                    double[] y = new double[vM];
                    double[] f2 = new double[56];
                    for (int p2 = 0; p2 < npts; p2++)
                    {
                        VPt pp = pts2[p2];
                        if (!(pp.W > 0)) continue;
                        double pc = vP[pp.S][c];
                        for (int k = 0; k < vN; k++) { f2[k] = pp.B[k] * pc; f2[vN + k] = pp.B[k]; }
                        for (int k = 0; k < vM; k++)
                        {
                            double fk = pp.W * f2[k];
                            if (fk == 0) continue;
                            double[] row = Mx[k];
                            for (int j = 0; j <= k; j++) row[j] += fk * f2[j];
                            y[k] += fk * pp.O[c];
                        }
                    }
                    for (int k = 0; k < vM; k++)
                    {
                        for (int j = k + 1; j < vM; j++) Mx[k][j] = Mx[j][k];
                        Mx[k][k] += 1e-6;
                    }
                    double[] z = new double[56];
                    VS(Mx, y, z);
                    Array.Copy(z, cf[c], 56);
                }
            }
            double[] vDs = new double[vNn * 8];
            int[] vPr = new int[vNn];
            double[] vMg = new double[vNn];
            void VC(VPt p2, int off)
            {
                for (int s2 = 0; s2 < 8; s2++)
                {
                    double d = 0;
                    for (int c = 0; c < 3; c++)
                    {
                        double av = 0, bv = 0;
                        for (int k = 0; k < vN; k++) { av += cf[c][k] * p2.B[k]; bv += cf[c][vN + k] * p2.B[k]; }
                        double df = vP[s2][c] * av + bv - p2.O[c];
                        d += df * df;
                    }
                    vDs[off + s2] = Math.Sqrt(d);
                }
            }
            void VCl()
            {
                for (int k = 0; k < vNn; k++)
                {
                    int off = k * 8;
                    VC(vX[k], off);
                    int b0 = 0, b1 = -1;
                    for (int s2 = 1; s2 < 8; s2++)
                    {
                        if (vDs[off + s2] < vDs[off + b0]) { b1 = b0; b0 = s2; }
                        else if (b1 < 0 || vDs[off + s2] < vDs[off + b1]) b1 = s2;
                    }
                    vPr[k] = b0; vMg[k] = vDs[off + b1] - vDs[off + b0];
                }
            }
            List<VPt> pts = new List<VPt>();
            for (int i = 0; i < nvA; i++) pts.Add(vA[i]);
            VF(pts, nvA);
            VCl();
            for (int it = 0; it < 3; it++)
            {
                pts = new List<VPt>();
                for (int i = 0; i < nvA; i++) { VPt q = vA[i].Clone(); q.W = 1; pts.Add(q); }
                for (int k = 0; k < vNn; k++)
                {
                    VPt q = vX[k].Clone();
                    q.S = vPr[k];
                    q.W = Cm.Fmin(1, vMg[k] / 0.078);
                    pts.Add(q);
                }
                VF(pts, pts.Count);
                VCl();
            }
            double[] vBest = new double[Math.Max(vNn, 1)];
            for (int k = 0; k < vNn; k++) vBest[k] = vDs[k * 8 + vPr[k]];
            double vSg = 0.015;
            if (vNn != 0)
            {
                double med = MedianJs(vBest, vNn);
                vSg = Cm.Fmax(0.015, (1.3 * med) / 1.54);
            }
            double[] pp8 = new double[8];
            for (int k = 0; k < vNn; k++)
            {
                int off = k * 8;
                double mn = vDs[off];
                for (int s2 = 1; s2 < 8; s2++) if (vDs[off + s2] < mn) mn = vDs[off + s2];
                for (int s2 = 0; s2 < 8; s2++) pp8[s2] = JsMath.Exp(-(vDs[off + s2] * vDs[off + s2] - mn * mn) / (2 * vSg * vSg));
                for (int b = 0; b < 3; b++)
                {
                    double n0 = 1e-9, n1 = 1e-9;
                    for (int s2 = 0; s2 < 8; s2++)
                    {
                        if ((((s2 ^ (s2 >> 1)) >> (2 - b)) & 1) != 0) n1 += pp8[s2]; else n0 += pp8[s2];
                    }
                    oc.Stream[k * 3 + b] = (float)Cm.Fmax(-12, Cm.Fmin(12, JsMath.Log(n0 / n1)));
                }
                double mnc = Math.Abs((double)oc.Stream[k * 3]);
                if (Math.Abs((double)oc.Stream[k * 3 + 1]) < mnc) mnc = Math.Abs((double)oc.Stream[k * 3 + 1]);
                if (Math.Abs((double)oc.Stream[k * 3 + 2]) < mnc) mnc = Math.Abs((double)oc.Stream[k * 3 + 2]);
                oc.Points[k].Confidence = mnc / 12;
            }
        }

        private static void Est(List<double[]> P2, double[] W2, int n2, Gauss8 g2)
        {
            double sw = 0; double[] m2 = new double[3];
            for (int j = 0; j < n2; j++) { sw += W2[j]; for (int k = 0; k < 3; k++) m2[k] += W2[j] * P2[j][k]; }
            for (int k = 0; k < 3; k++) m2[k] /= sw;
            double[] cm = new double[9];
            for (int j = 0; j < n2; j++)
                for (int x = 0; x < 3; x++)
                    for (int y = 0; y < 3; y++)
                        cm[x * 3 + y] += W2[j] * (P2[j][x] - m2[x]) * (P2[j][y] - m2[y]);
            for (int k = 0; k < 9; k++) cm[k] = cm[k] / sw + (k % 4 == 0 ? 3e-4 : 0);
            double p0 = cm[0], p1 = cm[1], p2 = cm[2], p3 = cm[3], p4 = cm[4], p5 = cm[5], p6 = cm[6], p7 = cm[7], p8 = cm[8];
            double A1 = p4 * p8 - p5 * p7, B1 = -(p3 * p8 - p5 * p6), C1 = p3 * p7 - p4 * p6;
            double dt = p0 * A1 + p1 * B1 + p2 * C1;
            g2.Dt = dt;
            g2.M[0] = m2[0]; g2.M[1] = m2[1]; g2.M[2] = m2[2];
            g2.V[0] = A1 / dt;
            g2.V[1] = -(p1 * p8 - p2 * p7) / dt;
            g2.V[2] = (p1 * p5 - p2 * p4) / dt;
            g2.V[3] = B1 / dt;
            g2.V[4] = (p0 * p8 - p2 * p6) / dt;
            g2.V[5] = -(p0 * p5 - p2 * p3) / dt;
            g2.V[6] = C1 / dt;
            g2.V[7] = -(p0 * p7 - p1 * p6) / dt;
            g2.V[8] = (p0 * p4 - p1 * p3) / dt;
        }

        private static void Dd(PrismFrame A, PrismMap e, PrismLayout r, int o, double[] a, PrismMesh mesh, PrismClassify oc, PrismCalib cb, double[,] pal, double[,] lab)
        {
            Image.PalDump(pal, lab);
            List<double[]>[] K2 = new List<double[]>[8];
            for (int s2 = 0; s2 < 8; s2++) K2[s2] = new List<double[]>();
            for (int ri = 0; ri < cb.NRefs; ri++)
            {
                int s2 = Image.KnownSymbol(cb.Refs[ri].C, o);
                if (s2 < 0 || s2 > 7) continue;
                double[] v = new double[3];
                for (int c = 0; c < 3; c++) v[c] = G(cb.Refs[ri].O[c]);
                K2[s2].Add(v);
            }
            bool okk = true;
            for (int s2 = 0; s2 < 8; s2++) if (K2[s2].Count < 6) okk = false;
            if (!(okk && K2[0].Count != 0 && !double.IsNaN(K2[0][0][0]) && !double.IsInfinity(K2[0][0][0]))) return;
            Gauss8[] M = new Gauss8[8];
            for (int s2 = 0; s2 < 8; s2++)
            {
                double[] ones = new double[K2[s2].Count];
                for (int i = 0; i < ones.Length; i++) ones[i] = 1;
                M[s2] = new Gauss8();
                Est(K2[s2], ones, K2[s2].Count, M[s2]);
            }
            int nData = r.Data.Length;
            List<double[]> DU = new List<double[]>();
            List<int> DK = new List<int>();
            int ddf = 0, ddk = 0;
            double[] smp = new double[3];
            for (int di = 0; di < nData; di++)
            {
                if (!((double)oc.Stream[ddf] == 0 && (double)oc.Stream[ddf + 1] == 0 && (double)oc.Stream[ddf + 2] == 0))
                {
                    PrismCell tc = r.Data[di];
                    MeshOff(mesh, tc, out double mdx, out double mdy);
                    Image.SampleCellEx(A, e, tc, a, mdx, mdy, 0, smp);
                    double[] v = new double[3];
                    for (int c = 0; c < 3; c++) v[c] = G(smp[c]);
                    DU.Add(v); DK.Add(ddk);
                }
                ddf += 3; ddk++;
            }
            int nDU = DU.Count;
            void PO(double[] u, double[] pp)
            {
                double[] ll = new double[8];
                for (int s2 = 0; s2 < 8; s2++)
                {
                    double d0 = u[0] - M[s2].M[0], d1 = u[1] - M[s2].M[1], d2 = u[2] - M[s2].M[2];
                    double[] v = M[s2].V;
                    ll[s2] = -0.5 * (d0 * (v[0] * d0 + v[1] * d1 + v[2] * d2) +
                                     d1 * (v[3] * d0 + v[4] * d1 + v[5] * d2) +
                                     d2 * (v[6] * d0 + v[7] * d1 + v[8] * d2)) -
                             0.5 * JsMath.Log(Cm.Fmax(1e-12, M[s2].Dt));
                }
                double mx = ll[0];
                for (int s2 = 1; s2 < 8; s2++) if (ll[s2] > mx) mx = ll[s2];
                double sm = 0;
                for (int s2 = 0; s2 < 8; s2++) { pp[s2] = JsMath.Exp(ll[s2] - mx); sm += pp[s2]; }
                for (int s2 = 0; s2 < 8; s2++) pp[s2] /= sm;
            }
            for (int it = 0; it < 3; it++)
            {
                double[][] PS = new double[nDU][];
                for (int j = 0; j < nDU; j++) { PS[j] = new double[8]; PO(DU[j], PS[j]); }
                for (int s2 = 0; s2 < 8; s2++)
                {
                    int n2 = nDU + K2[s2].Count;
                    List<double[]> P2 = new List<double[]>(n2);
                    double[] W2 = new double[n2];
                    for (int j = 0; j < nDU; j++) { P2.Add(DU[j]); W2[j] = PS[j][s2] + 1e-9; }
                    for (int j = 0; j < K2[s2].Count; j++) { P2.Add(K2[s2][j]); W2[nDU + j] = 1; }
                    Est(P2, W2, n2, M[s2]);
                }
            }
            double[] ppv = new double[8];
            for (int j = 0; j < nDU; j++)
            {
                PO(DU[j], ppv);
                int f2 = DK[j] * 3;
                for (int b = 0; b < 3; b++)
                {
                    double n0 = 1e-6, n1 = 1e-6;
                    for (int s2 = 0; s2 < 8; s2++)
                    {
                        if ((((s2 ^ (s2 >> 1)) >> (2 - b)) & 1) != 0) n1 += ppv[s2]; else n0 += ppv[s2];
                    }
                    oc.Stream[f2 + b] = (float)Cm.Fmax(-12, Cm.Fmin(12, JsMath.Log(n0 / n1)));
                }
                double mnc = Math.Abs((double)oc.Stream[DK[j] * 3]);
                if (Math.Abs((double)oc.Stream[DK[j] * 3 + 1]) < mnc) mnc = Math.Abs((double)oc.Stream[DK[j] * 3 + 1]);
                if (Math.Abs((double)oc.Stream[DK[j] * 3 + 2]) < mnc) mnc = Math.Abs((double)oc.Stream[DK[j] * 3 + 2]);
                oc.Points[DK[j]].Confidence = mnc / 12;
            }
        }
    }
}
