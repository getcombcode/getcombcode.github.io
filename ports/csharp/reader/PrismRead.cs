// PrismRead.cs - readImage legacy hypothesis flow + yA full-canvas generator export.
// Transliterated from ports/c/reader/prism_read.c.
using System;
using System.Collections.Generic;

namespace Prism.Reader
{
    internal sealed class PrismRead
    {
        public bool Ok;
        public PrismPayload Payload = new PrismPayload();
        public double Quality, Radius, Sigma;
        public double[,] Quad = new double[4, 2];
        public double[] H = new double[8];
        public int LayoutSize;
        public string Fallback;
        public double FitSkew, FitCurve, FitLoss;
        public double[] Warp = new double[10];
        public string Reader;
        public PrismErr Err = new PrismErr();
    }

    internal static class ReadLayer
    {
        public static int StageRank(string s)
        {
            if (s == "hypothesis" || s == "too small") return 1;
            if (s == "header") return 2;
            if (s == "RS") return 3;
            if (s == "CRC") return 4;
            return 0;
        }
        private static PrismErr Mk(string st, string m) => new PrismErr { Stage = st, Msg = m };
        private static PrismErr Cp(PrismErr e) => new PrismErr { Stage = e.Stage, Msg = e.Msg };
        public static void SplitErr(string s, PrismErr e)
        {
            int c = s.IndexOf(':');
            if (c >= 0) { e.Stage = s.Substring(0, Math.Min(c, 23)); e.Msg = s.Substring(c + 1); }
            else { e.Stage = ""; e.Msg = s; }
        }

        private sealed class ReadHyp
        {
            public PrismMap H; public PrismLayout L; public int Mode;
            public double[,] Quad = new double[4, 2];
            public double[] White = new double[3];
            public int Rot, Pp; public double Score, Cost; public int Seq;
        }

        private static void FillResult(PrismRead o, PrismPayload w, double quality, double radius, double[,] quad, PrismMap h, PrismLayout l, double sigma)
        {
            o.Ok = true; o.Payload = w; o.Quality = quality; o.Radius = radius; o.Sigma = sigma;
            Array.Copy(quad, o.Quad, 8);
            Array.Copy(h.H, o.H, 8);
            o.LayoutSize = l.Size; o.Fallback = null;
        }

        private static int ReadInner(PrismFrame I, PrismRead outR)
        {
            var cands = new List<PrismCand>();
            int dr;
            string dummy;
            dr = Flags.Pq != 0 ? Detect.DetectLap(I, cands, out dummy) : Detect.DetectLa(I, cands);
            if (dr != 0) { outR.Err = Mk("detect", "Could not fit four edges"); return -1; }
            var hyps = new List<ReadHyp>();
            for (int ci = 0; ci < cands.Count; ci++)
            {
                if (Budget.FastDeadlineHit()) { outR.Err = Mk("fast", "Fast read budget reached"); return -1; }
                PrismCand e = cands[ci];
                int sz0 = e.Sz >= 0 ? e.Sz : 0, sz1 = e.Sz >= 0 ? e.Sz + 1 : 6;
                for (int A = sz0; A < sz1; A++)
                {
                    PrismLayout r = Foundations.LayoutGet(A);
                    double[,] src = new double[4, 2];
                    Image.CornersOf(r, src);
                    for (int o = 0; o < (e.R0 != 0 ? 1 : 4); o++)
                    {
                        double[,] iq = new double[4, 2];
                        for (int t = 0; t < 4; t++) { iq[t, 0] = e.P[(t + o) % 4, 0]; iq[t, 1] = e.P[(t + o) % 4, 1]; }
                        PrismMap a = new PrismMap();
                        if (Image.Homography(src, iq, a) != 0) continue;
                        double[] g = new double[3];
                        Image.WhiteBalance(I, a, r, g);
                        for (int m = 0; m < 2; m++)
                        {
                            Image.HypothesisScore(I, a, r, m, g, 1, out double cost, out double score);
                            ReadHyp H = new ReadHyp { L = r, Mode = m, Rot = o, Pp = e.R0 != 0 ? 1 : 0, Score = score, Cost = cost, Seq = hyps.Count };
                            H.H = new PrismMap(); H.H.CopyFrom(a);
                            Array.Copy(iq, H.Quad, 8);
                            Array.Copy(g, H.White, 3);
                            hyps.Add(H);
                        }
                    }
                }
            }
            hyps.Sort((A, e) =>
            {
                if (A.Score != e.Score) return A.Score < e.Score ? 1 : -1;
                if (A.Cost != e.Cost) return A.Cost > e.Cost ? 1 : -1;
                return A.Seq - e.Seq;
            });
            if (Flags.Pq != 0)
            {
                var re = new List<ReadHyp>();
                int nr = 0;
                for (int i = 0; i < hyps.Count && nr < 4; i++) if (hyps[i].Pp == 0) { re.Add(hyps[i]); nr++; }
                for (int i = 0, k = 0; i < hyps.Count && k < 4; i++) if (hyps[i].Pp != 0) { re.Add(hyps[i]); k++; }
                hyps = re;
            }
            else if (hyps.Count > 4) hyps = hyps.GetRange(0, 4);

            PrismErr best = Mk("", ""); bool haveBest = false;
            PrismErr Q = Mk("hypothesis", "Code pattern not recognized. Try better light or a closer photo.");
            for (int hi = 0; hi < hyps.Count; hi++)
            {
                ReadHyp A = hyps[hi];
                PrismMap h = new PrismMap(); h.CopyFrom(A.H);
                PrismLayout n = A.L;
                int s = A.Mode;
                double[,] C = (double[,])A.Quad.Clone();
                double[] E = (double[])A.White.Clone();
                PrismErr e = Mk("", "");
                PrismPayload w = new PrismPayload(); bool haveW = false;
                if (A.Score > 0.92)
                {
                    double e0 = Budget.FastDeadlineGet();
                    if (e0 != 0)
                    {
                        double od = Budget.OverallDeadlineGet();
                        if (od == 0) od = e0;
                        double lim = Budget.Now() + (n.Size >= 4 ? 0.850 : 0.450);
                        if (lim > od) lim = od;
                        if (lim > e0) Budget.FastDeadlineSet(lim);
                    }
                }
                if (A.Score > 0.92 && s == 0 && n.Size < 4)
                {
                    if (Classify.UA(I, h, n, s, E, null, out PrismClassify c0, out _) == 0)
                    {
                        PrismErr pe = new PrismErr();
                        if (Decode.DecodeClass(c0, w, pe) == 0)
                        {
                            FillResult(outR, w, A.Score, JsMath.Hypot2(C[1, 0] - C[0, 0], C[1, 1] - C[0, 1]) / n.W, C, h, n, c0.Sigma);
                            return 0;
                        }
                    }
                }
                {
                    int rerr = 0;
                    Image.RefineQuad(I, h, n, s, C, E, ref rerr);
                    Image.WhiteBalance(I, h, n, E);
                }
                Image.HypothesisScore(I, h, n, s, E, 0, out double cost2, out double B);
                bool rejected = false;
                if (B < (s != 0 ? 0.75 : 0.5)) { e = Mk("hypothesis", "Known cells do not match"); rejected = true; }
                double f = 0;
                if (!rejected)
                {
                    Image.MapPoint(h, n.W / 2, n.H / 2, out double ax, out double ay);
                    Image.MapPoint(h, n.W / 2 + 1, n.H / 2, out double bx, out double by);
                    Image.MapPoint(h, n.W / 2, n.H / 2 + 1, out double cx, out double cy);
                    double f1 = JsMath.Hypot2(bx - ax, by - ay), f2 = JsMath.Hypot2(cx - ax, cy - ay);
                    f = f1 < f2 ? f1 : f2;
                    if (f < (n.Size >= 4 ? 2 : Flags.CfgMinRadius)) { e = Mk("too small", "Too small. Move closer or use a larger image."); rejected = true; }
                }
                if (!rejected)
                {
                    bool haveC = false;
                    PrismClassify c = null;
                    if (Classify.UA(I, h, n, s, E, null, out c, out string uerr) == 0) haveC = true;
                    else SplitErr(uerr, Q);
                    if (haveC)
                    {
                        PrismErr pe = new PrismErr();
                        if (Decode.DecodeClass(c, w, pe) == 0) haveW = true; else Q = pe;
                    }
                    if (!haveW)
                    {
                        PrismMesh m1 = Classify.QaBuildMesh(I, h, n, s, E, null);
                        PrismMesh m2 = Classify.QaBuildMesh(I, h, n, s, E, m1);
                        if (Classify.UA(I, h, n, s, E, m2, out c, out uerr) == 0) haveC = true;
                        else { SplitErr(uerr, Q); haveC = false; }
                        if (haveC)
                        {
                            PrismErr pe = new PrismErr();
                            if (Decode.DecodeClass(c, w, pe) == 0) haveW = true; else Q = pe;
                        }
                    }
                    if (haveW)
                    {
                        FillResult(outR, w, B, f, C, h, n, c.Sigma);
                        return 0;
                    }
                    e = Cp(Q);
                }
                if (!haveBest || StageRank(e.Stage) > StageRank(best.Stage)) { best = Cp(e); haveBest = true; }
                if (!((e.Stage != "RS" && e.Stage != "CRC") && (Q.Stage == "RS" || Q.Stage == "CRC")))
                    Q = Cp(e);
            }
            outR.Err = haveBest ? best : Q;
            return -1;
        }

        public static int ReadImage(byte[] rgba, int w, int h, bool exportFallback, PrismRead outR)
        {
            Budget.BudgetSet(2.5);
            PrismFrame I = Image.FrameCreate(w, h, rgba);
            int r = ReadInner(I, outR);
            if (r == 0)
            {
                if (outR.Payload.NBytes == 0 && outR.Quality < 0.8)
                {
                    outR.Payload = new PrismPayload();
                    outR.Ok = false;
                    outR.Err = Mk("hypothesis", "Empty result lacks a strong code-pattern match");
                    r = -1;
                }
                else return 0;
            }
            if (exportFallback)
            {
                PrismRead g = new PrismRead();
                if (ReadGenerator(rgba, w, h, g) == 0) { CopyRead(g, outR); return 0; }
            }
            return -1;
        }

        public static void CopyRead(PrismRead s, PrismRead d)
        {
            d.Ok = s.Ok; d.Payload = s.Payload; d.Quality = s.Quality; d.Radius = s.Radius; d.Sigma = s.Sigma;
            Array.Copy(s.Quad, d.Quad, 8); Array.Copy(s.H, d.H, 8); d.LayoutSize = s.LayoutSize; d.Fallback = s.Fallback;
            d.FitSkew = s.FitSkew; d.FitCurve = s.FitCurve; d.FitLoss = s.FitLoss; Array.Copy(s.Warp, d.Warp, 10); d.Reader = s.Reader; d.Err = s.Err;
        }

        private static double Clamp01(double A) => A < 0 ? 0 : A > 1 ? 1 : A;

        private sealed class GenCand
        {
            public int Size; public PrismLayout L; public double R; public double[] H = new double[8];
            public double Loss, Skew, Curve; public int Seq;
        }

        private static double GenLoss(PrismFrame r, PrismLayout s, double C, PrismCell[] Q, int nq, double skew, double curve)
        {
            double[][][] t = new double[9][][];
            for (int i = 0; i < 9; i++) { t[i] = new double[1024][]; }
            int[] nt = new int[9];
            double a = Math.Tan(skew * Math.PI / 180);
            double[] v = new double[3];
            for (int qi = 0; qi < nq; qi++)
            {
                PrismCell A = Q[qi];
                double i = (A.Y + Foundations.Q) * C;
                double g = a * (i / r.H - 0.5) * i + Math.Sin(i / r.H * Math.PI) * curve * r.W * 0.08;
                Image.FrameSample(r, (A.X + Foundations.Q) * C + g, i, v);
                int b = A.Symbol;
                t[b][nt[b]] = new[] { Image.SrgbQ(v[0]), Image.SrgbQ(v[1]), Image.SrgbQ(v[2]) };
                nt[b]++;
            }
            double[][] mean = new double[9][]; double[] I = new double[3];
            int h = 0;
            for (int A = 0; A < 9; A++)
            {
                mean[A] = new double[3];
                if (nt[A] != 0)
                {
                    for (int k = 0; k < nt[A]; k++) for (int e = 0; e < 3; e++) mean[A][e] += t[A][k][e];
                    for (int e = 0; e < 3; e++) { mean[A][e] /= nt[A]; I[e] += mean[A][e]; }
                    h++;
                }
            }
            for (int e = 0; e < 3; e++) I[e] /= h;
            double l = 0, g2 = 0;
            for (int A = 0; A < 9; A++)
                if (nt[A] != 0)
                {
                    for (int e = 0; e < 3; e++) l += (mean[A][e] - I[e]) * (mean[A][e] - I[e]);
                    for (int k = 0; k < nt[A]; k++) for (int e = 0; e < 3; e++) g2 += (t[A][k][e] - mean[A][e]) * (t[A][k][e] - mean[A][e]);
                }
            if (l < 0.02) return 1e6;
            return g2 / nq / (l / h);
        }

        public static int ReadGenerator(byte[] rgba, int w, int h, PrismRead outR)
        {
            outR.Ok = false;
            PrismFrame r = Image.FrameCreate(w, h, rgba);
            var cands = new List<GenCand>();
            for (int n = 0; n < 6; n++)
            {
                PrismLayout s = Foundations.LayoutGet(n);
                double C = (r.W / (s.W + 2 * Foundations.Q) + r.H / (s.H + 2 * Foundations.Q)) / 2;
                if (C < Flags.CfgMinRadius) continue;
                if (Math.Abs((s.W + 2 * Foundations.Q) * C - r.W) > 2) continue;
                if (Math.Abs((s.H + 2 * Foundations.Q) * C - r.H) > 2) continue;
                int nq0 = s.Known.Length;
                int E = nq0 / 180; if (E < 1) E = 1;
                PrismCell[] Q = new PrismCell[1024]; int nq = 0;
                for (int i = 0; i < nq0; i++) if (i % E == 0) Q[nq++] = s.Known[i];
                GenCand F = new GenCand { Size = n, L = s, R = C, Seq = cands.Count };
                F.H[0] = C; F.H[1] = 0; F.H[2] = Foundations.Q * C; F.H[3] = 0;
                F.H[4] = C; F.H[5] = Foundations.Q * C; F.H[6] = 0; F.H[7] = 0;
                F.Loss = double.PositiveInfinity; F.Skew = 0; F.Curve = 0;
                for (double m = -18; m <= 18; m += 3)
                    for (double w2 = 0; w2 <= 1.001; w2 += 0.1)
                    {
                        double u = GenLoss(r, s, C, Q, nq, m, w2);
                        if (u < F.Loss) { F.Loss = u; F.Skew = m; F.Curve = w2; }
                    }
                double csk = F.Skew, ccv = F.Curve;
                for (double d = -3; d <= 3.001; d += 0.3)
                    for (double y = -0.1; y <= 0.1001; y += 0.01)
                    {
                        double M = csk + d, D = ccv + y;
                        double p = GenLoss(r, s, C, Q, nq, M, D);
                        if (p < F.Loss) { F.Loss = p; F.Skew = M; F.Curve = D; }
                    }
                cands.Add(F);
            }
            cands.Sort((A, e) => A.Loss != e.Loss ? (A.Loss > e.Loss ? 1 : -1) : A.Seq - e.Seq);
            outR.Err = Mk("hypothesis", "Full-canvas export geometry did not match");
            for (int ci = 0; ci < cands.Count && ci < 2; ci++)
            {
                GenCand F = cands[ci];
                if (F.Loss > 0.45) continue;
                byte[] N = new byte[w * h * 4];
                double U = Math.Tan(F.Skew * Math.PI / 180);
                double[] v = new double[3];
                for (int H = 0; H < h; H++)
                    for (int W = 0; W < w; W++)
                    {
                        double K = U * ((double)H / h - 0.5) * H + Math.Sin((double)H / h * Math.PI) * F.Curve * w * 0.08;
                        Image.FrameSample(r, W + K, H, v);
                        int z = 4 * (H * w + W);
                        for (int X = 0; X < 3; X++)
                        {
                            double d = 255 * Clamp01(Image.SrgbQ(v[X]));
                            N[z + X] = (byte)Math.Round(d, MidpointRounding.ToEven);
                        }
                        N[z + 3] = 255;
                    }
                PrismFrame J = Image.FrameCreate(w, h, N);
                PrismMap L = new PrismMap(); Array.Copy(F.H, L.H, 8);
                double[] x = new double[3];
                Image.WhiteBalance(J, L, F.L, x);
                if (Classify.UA(J, L, F.L, 0, x, null, out PrismClassify O, out string uerr) == 0)
                {
                    PrismPayload V = new PrismPayload(); PrismErr pe = new PrismErr();
                    if (Decode.DecodeClass(O, V, pe) == 0)
                    {
                        if (V.NBytes == 0)
                        {
                            outR.Err = Mk("header", "Empty payload needs a direct high-confidence header");
                            continue;
                        }
                        outR.Ok = true; outR.Payload = V; outR.Quality = O.KnownMatch; outR.Radius = F.R; outR.Sigma = O.Sigma;
                        double[,] src = new double[4, 2];
                        Image.CornersOf(F.L, src);
                        for (int k = 0; k < 4; k++) { Image.MapPoint(L, src[k, 0], src[k, 1], out double qx, out double qy); outR.Quad[k, 0] = qx; outR.Quad[k, 1] = qy; }
                        Array.Copy(F.H, outR.H, 8);
                        outR.LayoutSize = F.Size;
                        outR.Fallback = "full-canvas generator curve model";
                        outR.FitSkew = F.Skew; outR.FitCurve = F.Curve; outR.FitLoss = F.Loss;
                        return 0;
                    }
                    outR.Err = pe;
                }
                else SplitErr(uerr, outR.Err);
            }
            return -1;
        }
    }
}
