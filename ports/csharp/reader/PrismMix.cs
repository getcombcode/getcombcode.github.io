// PrismMix.cs - palette-mixing layer: mixFit, mixRecover, mixAlternate (returns H, the worker's
// OffscreenCanvas-less fallback), mixDirect. Transliterated from ports/c/reader/prism_mix.c.
using System;
using System.Collections.Generic;

namespace Prism.Reader
{
    internal struct PrismMixCand { public int Size; public double[] H; public double Score; }

    internal sealed class PrismMixResult
    {
        public PrismPayload Payload;
        public int Quality;
        public double[] H = new double[8];
        public double Radius, Sigma;
    }

    internal static class Mix
    {
        private static readonly string[] MixHex = { "#1B1B1B", "#2E5BFF", "#00B8D9", "#2DB35A", "#F5C518", "#F77F00", "#D7263D", "#B5179E", "#FFFFFF" };
        private static int HexByte(string h, int off)
        {
            int v = 0;
            for (int i = 0; i < 2; i++)
            {
                char c = h[off + i]; int d;
                if (c >= '0' && c <= '9') d = c - '0';
                else if (c >= 'a' && c <= 'f') d = c - 'a' + 10;
                else d = c - 'A' + 10;
                v = v * 16 + d;
            }
            return v;
        }
        private static double MjRound(double x) => Math.Floor(x + 0.5);

        private static double[,] MixOffsets()
        {
            double[,] v = new double[7, 2];
            for (int k = 0; k < 6; k++)
            {
                v[k + 1, 0] = 0.45 * JsMath.Cos((double)k * Math.PI / 3);
                v[k + 1, 1] = 0.45 * JsMath.Sin((double)k * Math.PI / 3);
            }
            return v;
        }

        public static double[] MixFit(PrismFrame A, double[] H, PrismLayout L)
        {
            byte[] d = A.Image;
            int W = A.W, Ht = A.H;
            double[] bas = (double[])H.Clone();
            double[] pal = new double[9];
            for (int s = 0; s < 9; s++)
            {
                int r = HexByte(MixHex[s], 1), g = HexByte(MixHex[s], 3), b = HexByte(MixHex[s], 5);
                pal[s] = 0.299 * r + 0.587 * g + 0.114 * b;
            }
            double[,] v = MixOffsets();
            int nKnown = L.Known.Length;
            double[] Cand(double[] p)
            {
                double[] h = (double[])bas.Clone();
                h[2] += p[0]; h[5] += p[1];
                h[0] *= 1 + p[2]; h[4] *= 1 + p[3];
                h[1] += p[4]; h[3] += p[5];
                return h;
            }
            double Lum(double x_, double y_)
            {
                int xi = (int)Math.Floor(x_), yi = (int)Math.Floor(y_);
                double fx = x_ - xi, fy = y_ - yi;
                if (xi < 0 || yi < 0 || xi >= W - 1 || yi >= Ht - 1) return 255;
                double val = 0;
                for (int dy = 0; dy < 2; dy++) for (int dx = 0; dx < 2; dx++)
                    {
                        int q = ((yi + dy) * W + xi + dx) * 4;
                        val += (0.299 * d[q] + 0.587 * d[q + 1] + 0.114 * d[q + 2]) * (dx != 0 ? fx : 1 - fx) * (dy != 0 ? fy : 1 - fy);
                    }
                return val;
            }
            PrismMap mm = new PrismMap();
            double Loss(double[] p)
            {
                double[] h = Cand(p);
                Array.Copy(h, mm.H, 8);
                double sum = 0;
                for (int ki = 0; ki < nKnown; ki++)
                {
                    PrismCell c = L.Known[ki];
                    for (int oi = 0; oi < 7; oi++)
                    {
                        Image.MapPoint(mm, c.X + v[oi, 0], c.Y + v[oi, 1], out double qx, out double qy);
                        double lv = Lum(qx, qy);
                        double err = lv - pal[c.Symbol];
                        sum += err * err < 2500 ? err * err : 2500;
                    }
                }
                return sum;
            }
            double[] pp = new double[6];
            double[] sc = { 1, 1, 1 / L.W, 1 / L.H, 1 / L.H, 1 / L.W };
            double best = Loss(pp);
            double[] steps = { 0.8, 0.4, 0.2, 0.1, 0.05 };
            for (int si = 0; si < 5; si++)
                for (int it = 0; it < 4; it++)
                {
                    bool changed = false;
                    for (int k = 0; k < 6; k++)
                    {
                        double bk = pp[k];
                        for (int sg = 0; sg < 2; sg++)
                        {
                            double[] q = (double[])pp.Clone();
                            q[k] += (sg != 0 ? 1.0 : -1.0) * steps[si] * sc[k];
                            double ls = Loss(q);
                            if (ls < best) { best = ls; bk = q[k]; changed = true; }
                        }
                        pp[k] = bk;
                    }
                    if (!changed) break;
                }
            return Cand(pp);
        }

        private sealed class MixRow
        {
            public List<int> N = new List<int>(); public List<double> Wt = new List<double>();
            public int Count => N.Count;
            public void Add(int n, double wt)
            {
                for (int i = 0; i < N.Count; i++) if (N[i] == n) { Wt[i] += wt; return; }
                N.Add(n); Wt.Add(wt);
            }
        }
        private sealed class Col { public List<int> R = new List<int>(); public List<double> Wt = new List<double>(); }

        private static bool mixSymbolsValid;

        public static PrismPayload MixRecover(PrismFrame A, double[] h, PrismLayout L, int[] symbolsOut)
        {
            byte[] d = A.Image;
            int W = A.W, H = A.H;
            double pitch = JsMath.Hypot2(h[0], h[3]) * Math.Sqrt(3);
            if (pitch < 1 || pitch > 4.5) return null;
            int N = L.Cells.Length;
            double[][] pal = new double[9][];
            for (int s = 0; s < 9; s++)
            {
                double pr = HexByte(MixHex[s], 1), pg = HexByte(MixHex[s], 3), pb = HexByte(MixHex[s], 5);
                pal[s] = new[] { 0.299 * pr + 0.587 * pg + 0.114 * pb, 128 - 0.168736 * pr - 0.331264 * pg + 0.5 * pb, 128 + 0.5 * pr - 0.418688 * pg - 0.081312 * pb };
            }
            PrismMap mm = new PrismMap(); Array.Copy(h, mm.H, 8);
            double minx = 1e30, miny = 1e30, maxx = -1e30, maxy = -1e30;
            for (int i = 0; i < N; i++)
            {
                Image.MapPoint(mm, L.Cells[i].X, L.Cells[i].Y, out double px, out double py);
                if (px < minx) minx = px; if (px > maxx) maxx = px;
                if (py < miny) miny = py; if (py > maxy) maxy = py;
            }
            int x0 = (int)Cm.Fmax(0, Math.Floor(minx - 6)), y0 = (int)Cm.Fmax(0, Math.Floor(miny - 6));
            int x1 = (int)Cm.Fmin(W, Math.Ceiling(maxx + 8)), y1 = (int)Cm.Fmin(H, Math.Ceiling(maxy + 8));
            x0 -= x0 % 2; y0 -= y0 % 2; x1 -= x1 % 2; y1 -= y1 % 2;
            int w = x1 - x0, ht = y1 - y0;
            long Mq = (long)w * ht;
            if (Mq <= 0 || Mq > 50000) return null;
            int M = (int)Mq;
            double a = h[0], b = h[1], c = h[2], dd = h[3], ee = h[4], f = h[5], g = h[6], hh = h[7];
            double[] inv = {
                ee - f * hh, c * hh - b, b * f - c * ee,
                f * g - dd, a - c * g, c * dd - a * f,
                dd * hh - ee * g, b * dd - a * hh, a * ee - b * dd,
            };
            double[][] obs = { new double[M], new double[M], new double[M] };
            MixRow[] rows = new MixRow[M];
            for (int i = 0; i < M; i++) rows[i] = new MixRow();
            double S3 = Math.Sqrt(3);
            int[,] tap = { { 0, 0 }, { 1, 0 }, { 0, 1 }, { 1, 1 } };
            for (int y = 0; y < ht; y++)
                for (int x = 0; x < w; x++)
                {
                    int ix = x + x0, iy = y + y0;
                    int k = y * w + x;
                    int q = (iy * W + ix) * 4;
                    double r = d[q], gg = d[q + 1], bb = d[q + 2];
                    obs[0][k] = 0.299 * r + 0.587 * gg + 0.114 * bb;
                    obs[1][k] = 128 - 0.168736 * r - 0.331264 * gg + 0.5 * bb;
                    obs[2][k] = 128 + 0.5 * r - 0.418688 * gg - 0.081312 * bb;
                    double z = inv[6] * ix + inv[7] * iy + inv[8];
                    double u = (inv[0] * ix + inv[1] * iy + inv[2]) / z;
                    double vv = (inv[3] * ix + inv[4] * iy + inv[5]) / z;
                    double tx = (u + 3 * S3) * 10, ty = (vv + 3 * S3) * 10;
                    int ux = (int)Math.Floor(tx), vy = (int)Math.Floor(ty);
                    double fx = tx - ux, fy = ty - vy;
                    MixRow row = rows[k];
                    for (int t = 0; t < 4; t++)
                    {
                        int dx = tap[t, 0], dy = tap[t, 1];
                        double wt = (dx != 0 ? fx : 1 - fx) * (dy != 0 ? fy : 1 - fy);
                        for (int sy = 0; sy < 4; sy++)
                            for (int sx = 0; sx < 4; sx++)
                            {
                                double uu = (ux + dx + (sx + 0.5) / 4) / 10 - 3 * S3;
                                double v2 = (vy + dy + (sy + 0.5) / 4) / 10 - 3 * S3;
                                int jr = (int)MjRound((v2 - 1) / 1.5);
                                int n = N;
                                for (int j = jr - 1; j <= jr + 1; j++)
                                {
                                    int ii = (int)MjRound(uu / S3 - 0.5 - 0.5 * (j & 1));
                                    if (ii < 0 || ii >= L.C || j < 0 || j >= L.R) continue;
                                    double hx = Math.Abs(uu - S3 * (ii + 0.5 + 0.5 * (j & 1)));
                                    double hy = Math.Abs(v2 - 1 - 1.5 * j);
                                    if (hx <= (1.03 * S3) / 2 && hy <= 1.03 - hx / S3)
                                        n = (int)Cm.Fmax(n == N ? -1 : n, (double)(j * L.C + ii));
                                }
                                row.Add(n, wt / 16);
                            }
                    }
                }
            MixRow[] chrom = new MixRow[M];
            for (int i = 0; i < M; i++) chrom[i] = new MixRow();
            for (int y = 0; y < ht; y++)
                for (int x = 0; x < w; x++)
                {
                    MixRow row = chrom[y * w + x];
                    for (int ky_ = 0; ky_ < 2; ky_++)
                    {
                        int ky = ky_ == 0 ? y >> 1 : (y >> 1) + (y % 2 != 0 ? 1 : -1);
                        int kymax = (ht >> 1) - 1;
                        if (ky < 0) ky = 0; if (ky > kymax) ky = kymax;
                        double wy = ky_ == 0 ? 0.75 : 0.25;
                        for (int kx_ = 0; kx_ < 2; kx_++)
                        {
                            int kx = kx_ == 0 ? x >> 1 : (x >> 1) + (x % 2 != 0 ? 1 : -1);
                            int kxmax = (w >> 1) - 1;
                            if (kx < 0) kx = 0; if (kx > kxmax) kx = kxmax;
                            double wx = kx_ == 0 ? 0.75 : 0.25;
                            for (int oy = 0; oy < 2; oy++)
                                for (int ox = 0; ox < 2; ox++)
                                {
                                    MixRow src = rows[(ky * 2 + oy) * w + kx * 2 + ox];
                                    for (int i = 0; i < src.Count; i++)
                                        row.Add(src.N[i], src.Wt[i] * wy * wx * 0.25);
                                }
                        }
                    }
                }
            bool[] known = new bool[N + 1];
            int[] symbols = new int[N + 1];
            for (int i = 0; i < N; i++)
            {
                int rl = L.Cells[i].Role;
                known[i] = (rl == (int)Role.Ring || rl == (int)Role.Pilot || rl == (int)Role.Gap);
                symbols[i] = known[i] ? L.Cells[i].Symbol : 0;
            }
            known[N] = true; symbols[N] = 8;
            List<int> unknownL = new List<int>();
            for (int k = 0; k < N; k++) if (!known[k]) unknownL.Add(k);
            int[] unknown = unknownL.ToArray(); int nUnknown = unknown.Length;
            double[][] X = new double[N + 1][];
            for (int k = 0; k <= N; k++) X[k] = (double[])pal[symbols[k]].Clone();
            MixRow[][] mats = { rows, chrom, chrom };
            Col[][] links = new Col[3][];
            for (int ch = 0; ch < 3; ch++)
            {
                MixRow[] mat = mats[ch];
                Col[] col = new Col[N + 1];
                for (int n = 0; n <= N; n++) col[n] = new Col();
                double[] rhs = (double[])obs[ch].Clone();
                for (int r = 0; r < M; r++)
                    for (int i = 0; i < mat[r].Count; i++)
                    {
                        int n = mat[r].N[i]; double wt = mat[r].Wt[i];
                        col[n].R.Add(r); col[n].Wt.Add(wt);
                        if (known[n]) rhs[r] -= wt * X[n][ch];
                    }
                double[] vecOut = new double[N + 1];
                double[] rr = new double[N + 1];
                for (int ui = 0; ui < nUnknown; ui++)
                {
                    int n = unknown[ui];
                    for (int i = 0; i < col[n].R.Count; i++) rr[n] += col[n].Wt[i] * rhs[col[n].R[i]];
                }
                double[] p = (double[])rr.Clone();
                double[] sol = new double[N + 1];
                double rs = 0;
                for (int ui = 0; ui < nUnknown; ui++) rs += rr[unknown[ui]] * rr[unknown[ui]];
                for (int it = 0; it < 150 && rs > 1e-8; it++)
                {
                    Array.Clear(vecOut, 0, N + 1);
                    for (int r = 0; r < M; r++)
                    {
                        MixRow mr = mat[r];
                        double v = 0;
                        for (int i = 0; i < mr.Count; i++) if (!known[mr.N[i]]) v += mr.Wt[i] * p[mr.N[i]];
                        for (int i = 0; i < mr.Count; i++) if (!known[mr.N[i]]) vecOut[mr.N[i]] += mr.Wt[i] * v;
                    }
                    for (int ui = 0; ui < nUnknown; ui++) vecOut[unknown[ui]] += 0.0625 * p[unknown[ui]];
                    double den = 0;
                    for (int ui = 0; ui < nUnknown; ui++) den += p[unknown[ui]] * vecOut[unknown[ui]];
                    if (den <= 0) break;
                    double alpha = rs / den;
                    for (int ui = 0; ui < nUnknown; ui++)
                    {
                        int n = unknown[ui];
                        sol[n] += alpha * p[n];
                        rr[n] -= alpha * vecOut[n];
                    }
                    double ns = 0;
                    for (int ui = 0; ui < nUnknown; ui++) ns += rr[unknown[ui]] * rr[unknown[ui]];
                    double beta = ns / rs;
                    for (int ui = 0; ui < nUnknown; ui++) { int n = unknown[ui]; p[n] = rr[n] + beta * p[n]; }
                    rs = ns;
                }
                for (int ui = 0; ui < nUnknown; ui++) X[unknown[ui]][ch] = sol[unknown[ui]];
                links[ch] = col;
            }
            for (int ui = 0; ui < nUnknown; ui++)
            {
                int n = unknown[ui];
                int bs = 0; double bc = double.PositiveInfinity;
                for (int s = 0; s < 9; s++)
                {
                    int role = L.Cells[n].Role;
                    if ((role == (int)Role.Data && s == 8) || (role == (int)Role.Header && s > 0 && s < 8)) continue;
                    double cost = 0;
                    for (int ch = 0; ch < 3; ch++)
                    {
                        double dlt = X[n][ch] - pal[s][ch];
                        cost += (ch == 0 ? 8 : 1) * dlt * dlt;
                    }
                    if (cost < bc) { bc = cost; bs = s; }
                }
                symbols[n] = bs;
                X[n] = (double[])pal[bs].Clone();
            }
            double[][] resid = new double[3][];
            for (int ch = 0; ch < 3; ch++)
            {
                resid[ch] = new double[M];
                MixRow[] mat = mats[ch];
                for (int r = 0; r < M; r++)
                {
                    double s = 0;
                    for (int i = 0; i < mat[r].Count; i++) s += mat[r].Wt[i] * X[mat[r].N[i]][ch];
                    resid[ch][r] = obs[ch][r] - s;
                }
            }
            void Costs(int n_, double[] outc)
            {
                for (int s_ = 0; s_ < 9; s_++) outc[s_] = 0;
                for (int ch_ = 0; ch_ < 3; ch_++)
                {
                    double sq_ = 0, rv_ = 0;
                    Col cl = links[ch_][n_];
                    for (int i_ = 0; i_ < cl.R.Count; i_++)
                    {
                        double wt_ = cl.Wt[i_];
                        sq_ += wt_ * wt_;
                        rv_ += wt_ * resid[ch_][cl.R[i_]];
                    }
                    for (int s_ = 0; s_ < 9; s_++)
                    {
                        double dlt_ = pal[s_][ch_] - X[n_][ch_];
                        outc[s_] += (ch_ == 0 ? 8 : 1) * (sq_ * dlt_ * dlt_ - 2 * rv_ * dlt_);
                    }
                }
                if (L.Cells[n_].Role == (int)Role.Data) outc[8] = 1e20;
                else if (L.Cells[n_].Role == (int)Role.Header) for (int s_ = 1; s_ < 8; s_++) outc[s_] = 1e20;
            }
            double[] cs = new double[9];
            for (int it = 0; it < 12; it++)
            {
                int changed = 0;
                for (int ui = 0; ui < nUnknown; ui++)
                {
                    int n = unknown[ui];
                    Costs(n, cs);
                    int bs = 0; double mn = cs[0];
                    for (int s = 1; s < 9; s++) if (cs[s] < mn) { mn = cs[s]; bs = s; }
                    if (bs == symbols[n]) continue;
                    changed++;
                    for (int ch = 0; ch < 3; ch++)
                    {
                        double dlt = pal[bs][ch] - X[n][ch];
                        Col cl = links[ch][n];
                        for (int i = 0; i < cl.R.Count; i++) resid[ch][cl.R[i]] -= cl.Wt[i] * dlt;
                    }
                    symbols[n] = bs;
                    X[n] = (double[])pal[bs].Clone();
                }
                if (changed == 0) break;
            }
            if (symbolsOut != null) Array.Copy(symbols, symbolsOut, N + 1);
            mixSymbolsValid = true;
            float[] hb = new float[24];
            double[][] csAll = new double[N][];
            for (int n = 0; n < N; n++)
            {
                if (known[n]) continue;
                csAll[n] = new double[9];
                Costs(n, csAll[n]);
            }
            for (int i = 0; i < L.Headers.Length; i++)
            {
                PrismCell cc = L.Headers[i];
                if (known[cc.Index]) continue;
                hb[cc.Header % 24] = (float)(hb[cc.Header % 24] + (csAll[cc.Index][0] - csAll[cc.Index][8]));
            }
            if (Classify.HeaderDecode24(hb, out PrismHeader header, out _) != 0) return null;
            if (header.Size != L.Size || header.Mode != 0) return null;
            double[] temps = { 80, 300, 1200 };
            for (int ti = 0; ti < 3; ti++)
            {
                int nstream = L.Data.Length * 3;
                float[] stream = new float[nstream];
                int sp = 0;
                double[] pp = new double[9];
                for (int i = 0; i < L.Data.Length; i++)
                {
                    PrismCell cc = L.Data[i];
                    double[] dd2 = csAll[cc.Index];
                    double mn = dd2[0];
                    for (int s = 1; s < 9; s++) if (dd2[s] < mn) mn = dd2[s];
                    for (int s = 0; s < 9; s++) pp[s] = JsMath.Exp(-(dd2[s] - mn) / temps[ti]);
                    for (int bb2 = 0; bb2 < 3; bb2++)
                    {
                        double n0 = 1e-12, n1 = 1e-12;
                        for (int s = 0; s < 8; s++)
                            if ((((s ^ (s >> 1)) >> (2 - bb2)) & 1) != 0) n1 += pp[s]; else n0 += pp[s];
                        double lv = JsMath.Log(n0 / n1);
                        if (lv < -12) lv = -12; else if (lv > 12) lv = 12;
                        stream[sp++] = (float)lv;
                    }
                }
                PrismPayload outP = new PrismPayload();
                PrismErr perr = new PrismErr();
                if (Decode.DecodeStream(header, stream, outP, perr) == 0)
                {
                    outP.Variant = "palette mixing";
                    return outP;
                }
            }
            return null;
        }

        /* Software reproduction of the browser canvas rasterization used by
         * mixAlternate (validated vs captured browser output: 0 diff in fill
         * regions, ~4 luma on AA edge pixels). See the C port's prism_mix.c. */
        /* Fast coverage for the convex hexagon: corner tests against the 6 edge
         * half-planes (CCW vertices). All-inside -> 1 and all-outside of one
         * edge -> 0, both numerically identical to running the clip; only edge
         * pixels pay for Sutherland-Hodgman. */
        private static double HexClipArea(double[] vx, double[] vy, int n, int px, int py)
        {
            int nin = 0;
            for (int e = 0; e < n; e++)
            {
                double ex = vx[(e + 1) % n] - vx[e], ey = vy[(e + 1) % n] - vy[e];
                bool anyIn = false;
                for (int cnr = 0; cnr < 4; cnr++)
                {
                    double cxp = px + (cnr & 1), cyp = py + (cnr >> 1);
                    if (ex * (cyp - vy[e]) - ey * (cxp - vx[e]) >= 0) { anyIn = true; if (e == 0) nin++; }
                }
                if (!anyIn) return 0.0;
            }
            if (nin == 4)
            {
                /* all corners inside edge 0; check remaining edges for full containment */
                bool all = true;
                for (int e = 1; e < n && all; e++)
                {
                    double ex = vx[(e + 1) % n] - vx[e], ey = vy[(e + 1) % n] - vy[e];
                    for (int cnr = 0; cnr < 4; cnr++)
                    {
                        double cxp = px + (cnr & 1), cyp = py + (cnr >> 1);
                        if (ex * (cyp - vy[e]) - ey * (cxp - vx[e]) < 0) { all = false; break; }
                    }
                }
                if (all) return 1.0;
            }
            double[] cx = new double[16], cy = new double[16];
            int cn = n;
            for (int i = 0; i < n; i++) { cx[i] = vx[i]; cy[i] = vy[i]; }
            double[] nx_ = { 1, -1, 0, 0 }, ny_ = { 0, 0, 1, -1 };
            double[] d_ = { px, -(double)(px + 1), py, -(double)(py + 1) };
            for (int h = 0; h < 4 && cn > 0; h++)
            {
                double nx = nx_[h], ny = ny_[h], dd = d_[h];
                double[] ox = new double[16], oy = new double[16];
                int on = 0;
                for (int i = 0; i < cn; i++)
                {
                    double ax = cx[i], ay = cy[i], bx = cx[(i + 1) % cn], by = cy[(i + 1) % cn];
                    double fa = nx * ax + ny * ay - dd, fb = nx * bx + ny * by - dd;
                    if (fa >= 0) { ox[on] = ax; oy[on] = ay; on++; }
                    if ((fa >= 0) != (fb >= 0))
                    {
                        double t = fa / (fa - fb);
                        ox[on] = ax + t * (bx - ax); oy[on] = ay + t * (by - ay); on++;
                    }
                }
                for (int i = 0; i < on; i++) { cx[i] = ox[i]; cy[i] = oy[i]; }
                cn = on;
            }
            if (cn == 0) return 0.0;
            double a = 0.0;
            for (int i = 0; i < cn; i++)
            {
                double ax = cx[i], ay = cy[i], bx = cx[(i + 1) % cn], by = cy[(i + 1) % cn];
                a += ax * by - bx * ay;
            }
            return Math.Abs(a) / 2;
        }

        private static void MaltCand(double[] baseH, double[] p, double[] h)
        {
            Array.Copy(baseH, h, 8);
            h[2] += p[0]; h[5] += p[1]; h[0] *= 1 + p[2]; h[4] *= 1 + p[3];
        }

        private static double MaltLoss(float[] yy, int yw, int yh, int x0, int x1, int y0, int y1,
                                       PrismFrame A, double[] baseH, double[] p, double Q)
        {
            double[] h = new double[8]; MaltCand(baseH, p, h);
            double a = h[0], b = h[1], c = h[2], d0 = h[3], e = h[4], f = h[5], g = h[6], hh = h[7];
            double i0 = e - f * hh, i1 = c * hh - b, i2 = b * f - c * e,
                   i3 = f * g - d0, i4 = a - c * g, i5 = c * d0 - a * f,
                   i6 = d0 * hh - e * g, i7 = b * d0 - a * hh, i8 = a * e - b * d0;
            byte[] d = A.Image; int AW = A.W;
            double sum = 0; long n = 0;
            for (int y = y0; y <= y1; y++) for (int x = x0; x <= x1; x++)
            {
                double z = i6 * x + i7 * y + i8;
                double u = ((i0 * x + i1 * y + i2) / z + Q) * 10;
                double v = ((i3 * x + i4 * y + i5) / z + Q) * 10;
                int ux = (int)Math.Floor(u), vy = (int)Math.Floor(v);
                double fx = u - ux, fy = v - vy;
                if (ux < 0 || vy < 0 || ux >= yw - 1 || vy >= yh - 1) continue;
                long j = (long)vy * yw + ux;
                double pred = (yy[j] * (1 - fx) + yy[j + 1] * fx) * (1 - fy)
                            + (yy[j + yw] * (1 - fx) + yy[j + yw + 1] * fx) * fy;
                long k = ((long)y * AW + x) * 4;
                double ob = .299 * d[k] + .587 * d[k + 1] + .114 * d[k + 2];
                double df = ob - pred; sum += df * df > 2000 ? 2000 : df * df; n++;
            }
            return sum / (n > 1 ? n : 1);
        }

        public static double[] MixAlternate(PrismFrame A, double[] H, PrismLayout L, int[] symbols)
        {
            double Q = Foundations.Q;
            int W = (int)Math.Ceiling((L.W + 2 * Q) * 10);
            int Ht = (int)Math.Ceiling((L.H + 2 * Q) * 10);
            const int scale = 4;
            int BW = W * scale, BH = Ht * scale;
            byte[] big = new byte[(long)BW * BH * 3];
            for (long i = 0; i < big.Length; i++) big[i] = 255;
            /* rasterize hexagons in cell order, src-over with per-fill byte rounding */
            foreach (var c in L.Cells)
            {
                int s = symbols[c.Index];
                if (s == 8) continue;
                int pr = HexByte(MixHex[s], 1), pg = HexByte(MixHex[s], 3), pb = HexByte(MixHex[s], 5);
                double[] vx = new double[6], vy = new double[6];
                double x0 = 1e300, x1 = -1e300, y0 = 1e300, y1 = -1e300;
                for (int k = 0; k < 6; k++)
                {
                    double ang = (30 + 60 * k) * Math.PI / 180;
                    vx[k] = (c.X + Q + 1.03 * JsMath.Cos(ang)) * 10 * scale;
                    vy[k] = (c.Y + Q + 1.03 * JsMath.Sin(ang)) * 10 * scale;
                    if (vx[k] < x0) x0 = vx[k]; if (vx[k] > x1) x1 = vx[k];
                    if (vy[k] < y0) y0 = vy[k]; if (vy[k] > y1) y1 = vy[k];
                }
                int px0 = Math.Max(0, (int)Math.Floor(x0)), px1 = Math.Min(BW - 1, (int)Math.Ceiling(x1));
                int py0 = Math.Max(0, (int)Math.Floor(y0)), py1 = Math.Min(BH - 1, (int)Math.Ceiling(y1));
                for (int py = py0; py <= py1; py++) for (int px = px0; px <= px1; px++)
                {
                    double cov = HexClipArea(vx, vy, 6, px, py);
                    if (cov <= 0) continue;
                    if (cov > 1) cov = 1;
                    long o = ((long)py * BW + px) * 3;
                    big[o] = (byte)Math.Floor(pr * cov + big[o] * (1 - cov) + 0.5);
                    big[o + 1] = (byte)Math.Floor(pg * cov + big[o + 1] * (1 - cov) + 0.5);
                    big[o + 2] = (byte)Math.Floor(pb * cov + big[o + 2] * (1 - cov) + 0.5);
                }
            }
            /* 4x drawImage downscale: bilinear bytes at (4*dst+1.5), byte-rounded, luma */
            float[] yy = new float[(long)W * Ht];
            for (int dy = 0; dy < Ht; dy++) for (int dx = 0; dx < W; dx++)
            {
                double u = 4 * dx + 1.5, v = 4 * dy + 1.5;
                int x0 = (int)Math.Floor(u), y0 = (int)Math.Floor(v);
                double fx = u - x0, fy = v - y0;
                long b00 = ((long)y0 * BW + x0) * 3, b01 = ((long)(y0 + 1) * BW + x0) * 3;
                int[] o = new int[3];
                for (int ch = 0; ch < 3; ch++)
                {
                    double val = (big[b00 + ch] * (1 - fx) + big[b00 + 3 + ch] * fx) * (1 - fy)
                               + (big[b01 + ch] * (1 - fx) + big[b01 + 3 + ch] * fx) * fy;
                    o[ch] = (int)Math.Floor(val + 0.5);
                }
                yy[(long)dy * W + dx] = (float)(.299 * o[0] + .587 * o[1] + .114 * o[2]);
            }
            big = null;
            /* loss window: P(H, cell) bbox clamped to the image */
            int wx0, wx1, wy0, wy1;
            {
                double mnx = 1e300, mxx = -1e300, mny = 1e300, mxy = -1e300;
                foreach (var c in L.Cells)
                {
                    double o = H[6] * c.X + H[7] * c.Y + 1;
                    double px = (H[0] * c.X + H[1] * c.Y + H[2]) / o;
                    double py = (H[3] * c.X + H[4] * c.Y + H[5]) / o;
                    if (px < mnx) mnx = px; if (px > mxx) mxx = px;
                    if (py < mny) mny = py; if (py > mxy) mxy = py;
                }
                wx0 = Math.Max(0, (int)Math.Floor(mnx)); wx1 = Math.Min(A.W - 1, (int)Math.Ceiling(mxx));
                wy0 = Math.Max(0, (int)Math.Floor(mny)); wy1 = Math.Min(A.H - 1, (int)Math.Ceiling(mxy));
            }
            /* coordinate descent, exact JS ordering */
            double[] p = { 0, 0, 0, 0 };
            double[] sc = { 1, 1, 1 / L.W, 1 / L.H };
            double best = MaltLoss(yy, W, Ht, wx0, wx1, wy0, wy1, A, H, p, Q);
            double[] steps = { .15, .075, .035, .015 };
            for (int si = 0; si < 4; si++) for (int it = 0; it < 3; it++) for (int k = 0; k < 4; k++)
            {
                double bk = p[k];
                for (int sg = 0; sg < 2; sg++)
                {
                    double sign = sg == 0 ? -1 : 1;
                    double[] q = (double[])p.Clone();
                    q[k] += sign * steps[si] * sc[k];
                    double ls = MaltLoss(yy, W, Ht, wx0, wx1, wy0, wy1, A, H, q, Q);
                    if (ls < best) { best = ls; bk = q[k]; }
                }
                p[k] = bk;
            }
            double[] outH = new double[8];
            MaltCand(H, p, outH);
            return outH;
        }

        public static int LastN;
        public static PrismMixCand[] Last = new PrismMixCand[8];

        public static PrismMixResult MixDirect(byte[] rgba, int W, int H)
        {
            if ((long)W * H > 800000) return null;
            byte[] d = rgba;
            byte[] seen = new byte[W * H];
            var blobs = new List<(int x0, int y0, int w, int h, long n)>();
            int[] qq = new int[W * H];
            for (int k = 0; k < W * H; k++)
            {
                if (seen[k] != 0) continue;
                int m3 = Math.Min((int)d[k * 4], (int)d[k * 4 + 1]);
                if (d[k * 4 + 2] < m3) m3 = d[k * 4 + 2];
                if (m3 < 232) continue;
                int qn = 0;
                qq[qn++] = k;
                seen[k] = 1;
                int x0 = W, y0 = H, x1 = 0, y1 = 0;
                int[] ns = new int[4];
                for (int j = 0; j < qn; j++)
                {
                    int p = qq[j], x = p % W, y = p / W;
                    if (x < x0) x0 = x; if (x > x1) x1 = x;
                    if (y < y0) y0 = y; if (y > y1) y1 = y;
                    ns[0] = p - 1; ns[1] = p + 1; ns[2] = p - W; ns[3] = p + W;
                    for (int t = 0; t < 4; t++)
                    {
                        int n = ns[t];
                        if (n < 0 || n >= W * H || seen[n] != 0 || Math.Abs((n % W) - x) > 1) continue;
                        seen[n] = 1;
                        int m2 = Math.Min((int)d[n * 4], (int)d[n * 4 + 1]);
                        if (d[n * 4 + 2] < m2) m2 = d[n * 4 + 2];
                        if (m2 >= 232) qq[qn++] = n;
                    }
                }
                int w = x1 - x0 + 1, h = y1 - y0 + 1;
                if (w >= 30 && h >= 30 && w < 200 && h < 200 && (double)w / h > 0.85 && (double)w / h < 1.15 && qn > (long)w * h * 0.12)
                    blobs.Add((x0, y0, w, h, qn));
            }
            for (int i = 1; i < blobs.Count; i++)
            {
                var v = blobs[i]; int j = i - 1;
                while (j >= 0 && blobs[j].n < v.n) { blobs[j + 1] = blobs[j]; j--; }
                blobs[j + 1] = v;
            }
            PrismFrame A = Image.FrameCreate(W, H, rgba);
            var cands = new List<(double[] fit, int size, double score)>();
            double q3 = 3 * Math.Sqrt(3);
            double[] one3 = { 1, 1, 1 };
            for (int bi = 0; bi < blobs.Count && bi < 2; bi++)
            {
                var b = blobs[bi];
                for (int size = 0; size < 4; size++)
                {
                    PrismLayout L = Foundations.LayoutGet(size);
                    double sx = (double)b.w / (L.W + 2 * q3), sy = (double)b.h / (L.H + 2 * q3);
                    double[] h = { sx, 0, b.x0 + sx * q3, 0, sy, b.y0 + sy * q3, 0, 0 };
                    double[] fit = MixFit(A, h, L);
                    double score = 0; int count = 0;
                    PrismMap fm = new PrismMap(); Array.Copy(fit, fm.H, 8);
                    double[] v = new double[3];
                    for (int ki = 0; ki < L.Known.Length; ki++)
                    {
                        PrismCell c = L.Known[ki];
                        Image.SampleCellEx(A, fm, c, one3, 0, 0, 1, v);
                        for (int z = 0; z < 3; z++)
                        {
                            double gq = v[z] <= 0.0031308 ? 12.92 * v[z] : 1.055 * JsMath.Pow(v[z], 1 / 2.4) - 0.055;
                            v[z] = 255 * gq;
                        }
                        double yy = 0.299 * v[0] + 0.587 * v[1] + 0.114 * v[2];
                        int r = HexByte(MixHex[c.Symbol], 1), g2 = HexByte(MixHex[c.Symbol], 3), bb = HexByte(MixHex[c.Symbol], 5);
                        double ey = 0.299 * r + 0.587 * g2 + 0.114 * bb;
                        double df = yy - ey;
                        score += df * df < 2500 ? df * df : 2500;
                        count++;
                    }
                    cands.Add((fit, size, score / count));
                }
            }
            for (int i = 1; i < cands.Count; i++)
            {
                var t = cands[i]; int j = i - 1;
                while (j >= 0 && cands[j].score > t.score) { cands[j + 1] = cands[j]; j--; }
                cands[j + 1] = t;
            }
            LastN = cands.Count;
            for (int i = 0; i < cands.Count && i < 8; i++)
                Last[i] = new PrismMixCand { Size = cands[i].size, H = (double[])cands[i].fit.Clone(), Score = cands[i].score };
            for (int ci = 0; ci < cands.Count && ci < 3; ci++)
            {
                if (cands[ci].score > 700) continue;
                PrismLayout L = Foundations.LayoutGet(cands[ci].size);
                int[] symbols = new int[L.Cells.Length + 1];
                PrismPayload r = MixRecover(A, cands[ci].fit, L, symbols);
                double[] hh = (double[])cands[ci].fit.Clone();
                for (int it = 0; r == null && mixSymbolsValid && it < 3; it++)
                {
                    hh = MixAlternate(A, hh, L, symbols);
                    r = MixRecover(A, hh, L, symbols);
                }
                if (r != null)
                {
                    PrismMixResult result = new PrismMixResult { Payload = r, Quality = 1 };
                    Array.Copy(cands[ci].fit, result.H, 8);
                    result.Radius = JsMath.Hypot2(cands[ci].fit[0], cands[ci].fit[3]);
                    result.Sigma = 6;
                    return result;
                }
            }
            return null;
        }
    }
}
