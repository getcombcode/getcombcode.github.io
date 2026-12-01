/* prism_distfit.c - PrismLocal.normalize + PrismDistance.fields +
 * detectTexture + PrismDistFit.read, bit-exact port of the readable JS
 * fallbacks in the r721 worker (Build 136, commit 362c870d). The WASM
 * implementations were verified bit-identical to these fallbacks (fields,
 * normalize, morph, cost) on clean/blur/small/bent scenes.
 *
 * Skipped as dead code: the 19x19 sample grid in DistFit.read (its result
 * is discarded in the JS). Budget checks inert (oracle freezes the clock).
 */
#include "prism_reader.h"
#include "prism_detect.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

extern double js_hypot2(double x, double y);
extern double js_atan2(double y, double x);
extern double js_sin(double x);
extern double js_cos(double x);

static double clamp01(double A) { return A < 0 ? 0 : A > 1 ? 1 : A; }
static double eA_(const double A[2], const double e[2], const double t[2]) {
    return (e[0] - A[0]) * (t[1] - A[1]) - (e[1] - A[1]) * (t[0] - A[0]);
}
static int js_round(double x) { return (int)floor(x + 0.5); } /* positive x */

/* oA: separable morphology, clamped window. o=1 dilate, 0 erode. */
static void morph_u8(const uint8_t *A, int e, int t, int r, int o, uint8_t *out) {
    uint8_t *a = malloc((size_t)e * t);
    for (int i = 0; i < t; i++)
        for (int tt = 0; tt < e; tt++) {
            int g = o ? 0 : 1;
            for (int da = -r; da <= r; da++) {
                int rr = tt + da; if (rr < 0) rr = 0; if (rr > e - 1) rr = e - 1;
                if (o) g |= A[i * e + rr]; else g &= A[i * e + rr];
            }
            a[i * e + tt] = (uint8_t)g;
        }
    for (int A2 = 0; A2 < t; A2++)
        for (int g2 = 0; g2 < e; g2++) {
            int l = o ? 0 : 1;
            for (int di = -r; di <= r; di++) {
                int rr = A2 + di; if (rr < 0) rr = 0; if (rr > t - 1) rr = t - 1;
                if (o) l |= a[rr * e + g2]; else l &= a[rr * e + g2];
            }
            out[A2 * e + g2] = (uint8_t)l;
        }
    free(a);
}

/* ---- PrismLocal.normalize ---- */
void prism_local_normalize(const uint8_t *rgba, int w, int h, uint8_t *out) {
    size_t n = (size_t)w * h;
    uint32_t hist[3][256] = {{0}};
    float *ch[3];
    for (int e = 0; e < 3; e++) ch[e] = malloc(n * sizeof(float));
    for (size_t A = 0; A < n * 4; A += 4)
        for (int e = 0; e < 3; e++) { hist[e][rgba[A + e]]++; ch[e][A / 4] = (float)rgba[A + e]; }
    int blk[3];
    for (int e = 0; e < 3; e++) {
        uint32_t r = 0; blk[e] = 0;
        for (int o = 0; o < 256; o++)
            if ((r += hist[e][o], r > (double)w * h * 0.02)) { blk[e] = o; break; }
    }
    int rp = js_round(0.035 * (w < h ? w : h));
    float *mn[3];
    for (int e = 0; e < 3; e++) {
        /* moving-min, separable, deque */
        float *o = malloc(n * sizeof(float)), *a2 = malloc(n * sizeof(float));
        int i2 = (w > h ? w : h) + 2 * rp + 1;
        int *gq = malloc(i2 * sizeof(int));
        float *lq = malloc(i2 * sizeof(float));
        for (int yy = 0; yy < h; yy++) {
            int t = 0, i3 = 0;
            size_t I = (size_t)yy * w;
            for (int a = -rp; a < w + rp; a++) {
                int ci = a < 0 ? 0 : a > w - 1 ? w - 1 : a;
                float hv = ch[e][I + ci];
                for (; i3 > t && lq[i3 - 1] <= hv;) i3--;
                gq[i3] = a; lq[i3++] = hv;
                for (; gq[t] < a - 2 * rp;) t++;
                if (a >= rp) o[I + a - rp] = lq[t];
            }
        }
        for (int xx = 0; xx < w; xx++) {
            int i3 = 0, I3 = 0;
            for (int hh = -rp; hh < h + rp; hh++) {
                int ci = hh < 0 ? 0 : hh > h - 1 ? h - 1 : hh;
                float nv = o[(size_t)ci * w + xx];
                for (; I3 > i3 && lq[I3 - 1] <= nv;) I3--;
                gq[I3] = hh; lq[I3++] = nv;
                for (; gq[i3] < hh - 2 * rp;) i3++;
                if (hh >= rp) a2[(size_t)(hh - rp) * w + xx] = lq[i3];
            }
        }
        mn[e] = a2;
        free(o); free(gq); free(lq);
    }
    for (size_t A = 0; A < n; A++) {
        for (int e = 0; e < 3; e++) {
            double d = (255.0 * (ch[e][A] - blk[e])) / fmax(30, mn[e][A] - blk[e]);
            if (d < 0) d = 0; if (d > 255) d = 255;
            out[4 * A + e] = (uint8_t)nearbyint(d); /* Uint8ClampedArray ties-to-even */
        }
        out[4 * A + 3] = 255;
    }
    for (int e = 0; e < 3; e++) { free(ch[e]); free(mn[e]); }
}

/* ---- PrismDistance.fields ---- */
typedef struct {
    float *maps[9];
    int w, h;
    double scale;
} DFields;

static void fields_free(DFields *f) { for (int k = 0; k < 9; k++) free(f->maps[k]); }

static void chamfer(float *A, int t, int r) {
    for (int e = 0; e < r; e++)
        for (int rr = 0; rr < t; rr++) {
            size_t o = (size_t)e * t + rr;
            double a = A[o];
            if (rr) { double v = A[o - 1] + 1; if (v < a) a = v; }
            if (e) { double v = A[o - t] + 1; if (v < a) a = v; }
            if (rr && e) { double v = A[o - t - 1] + 1.414; if (v < a) a = v; }
            if (rr < t - 1 && e) { double v = A[o - t + 1] + 1.414; if (v < a) a = v; }
            A[o] = (float)a;
        }
    for (int e = r - 1; e >= 0; e--)
        for (int o2 = t - 1; o2 >= 0; o2--) {
            size_t a2 = (size_t)e * t + o2;
            double i = A[a2];
            if (o2 < t - 1) { double v = A[a2 + 1] + 1; if (v < i) i = v; }
            if (e < r - 1) { double v = A[a2 + t] + 1; if (v < i) i = v; }
            if (o2 < t - 1 && e < r - 1) { double v = A[a2 + t + 1] + 1.414; if (v < i) i = v; }
            if (o2 && e < r - 1) { double v = A[a2 + t - 1] + 1.414; if (v < i) i = v; }
            A[a2] = (float)i;
        }
}

static void fields_compute(const uint8_t *rgba, int W, int H, DFields *F) {
    double e = fmin(1, 240.0 / (W > H ? W : H));
    int t = js_round(W * e), r = js_round(H * e);
    uint32_t o[3][256] = {{0}};
    for (size_t e2 = 0; e2 < (size_t)W * H * 4; e2 += 16)
        for (int tt = 0; tt < 3; tt++) o[tt][rgba[e2 + tt]]++;
    double a = ceil((double)W * H * 4 / 16);
    double lo[3], hi[3];
    for (int c = 0; c < 3; c++) {
        uint32_t rr = 0;
        double elo = 0, ehi = 255;
        for (int tt = 0; tt < 256; tt++)
            if ((rr += o[c][tt], rr >= 0.02 * a)) { elo = tt; break; }
        rr = 0;
        for (int e2 = 0; e2 < 256; e2++)
            if ((rr += o[c][e2], rr >= 0.98 * a)) { ehi = e2; break; }
        lo[c] = elo; hi[c] = ehi;
    }
    size_t n = (size_t)t * r;
    for (int k = 0; k < 9; k++) {
        F->maps[k] = malloc(n * sizeof(float));
        for (size_t i = 0; i < n; i++) F->maps[k][i] = 1e3f;
    }
    /* memoized nearest on quantized normalized color */
    int memo_cap = 32768 * 4, memo_n = 0;
    uint32_t *memo_k = malloc(memo_cap * sizeof(uint32_t));
    int *memo_v = malloc(memo_cap * sizeof(int));
    for (int yy = 0; yy < r; yy++)
        for (int xx = 0; xx < t; xx++) {
            size_t a2 = 4 * ((size_t)(int)(yy / e) * W + (int)(xx / e));
            double I[3];
            for (int c = 0; c < 3; c++)
                I[c] = clamp01((rgba[a2 + c] - lo[c]) / fmax(20, hi[c] - lo[c]));
            uint32_t key = 32 * (32 * (uint32_t)js_round(31 * I[0]) + (uint32_t)js_round(31 * I[1])) + (uint32_t)js_round(31 * I[2]);
            int sym = -1;
            for (int m = 0; m < memo_n; m++) if (memo_k[m] == key) { sym = memo_v[m]; break; }
            if (sym < 0) {
                double lin[3] = { prism_lin_s(I[0]), prism_lin_s(I[1]), prism_lin_s(I[2]) };
                double d;
                sym = nearest_sym(lin, 0, &d);
                if (memo_n == memo_cap) { memo_cap *= 2; memo_k = realloc(memo_k, memo_cap * 4); memo_v = realloc(memo_v, memo_cap * 4); }
                memo_k[memo_n] = key; memo_v[memo_n] = sym; memo_n++;
            }
            F->maps[sym][(size_t)yy * t + xx] = 0;
        }
    free(memo_k); free(memo_v);
    for (int k = 0; k < 9; k++) chamfer(F->maps[k], t, r);
    for (int k = 0; k < 9; k++) {
        float *ef = malloc(n * sizeof(float));
        for (size_t i = 0; i < n; i++) ef[i] = F->maps[k][i] == 0 ? 1e3f : 0;
        chamfer(ef, t, r);
        for (size_t i = 0; i < n; i++)
            F->maps[k][i] = (float)(F->maps[k][i] / 0.6 + 0.7 * fmax(0, 1.7 - ef[i] / 0.6));
        free(ef);
    }
    F->w = t; F->h = r; F->scale = e;
}

static double fields_at(const DFields *F, int sym, double o, double a) {
    a *= F->scale; o *= F->scale;
    if (o < 0 || a < 0 || o >= F->w - 1 || a >= F->h - 1) return 12;
    int i = (int)floor(o), l = (int)floor(a);
    double I = o - i, h = a - l;
    const float *n = F->maps[sym];
    size_t s = (size_t)l * F->w + i;
    return (n[s] * (1 - I) + n[s + 1] * I) * (1 - h) +
           (n[s + F->w] * (1 - I) + n[s + F->w + 1] * I) * h;
}

/* ---- detectTexture ---- */
typedef struct { double p[4][2]; } DTQuad;
typedef struct { DTQuad *v; int n, cap; } DTQuadList;
static void dtq_push(DTQuadList *l, const double q[4][2]) {
    if (l->n == l->cap) { l->cap = l->cap ? l->cap * 2 : 16; l->v = realloc(l->v, l->cap * sizeof(DTQuad)); }
    memcpy(l->v[l->n++].p, q, sizeof l->v[0].p);
}

/* convex hull (tA): sorts pts in place; returns hull in out (max n), count */
static int hull_tA(double (*A)[2], int n, double (*out)[2]) {
    for (int i = 0; i < n - 1; i++) /* stable not needed: JS sort by x||y; use insertion on doubles */
        for (int j = i + 1; j < n; j++)
            if (A[j][0] < A[i][0] || (A[j][0] == A[i][0] && A[j][1] < A[i][1])) {
                double t0 = A[i][0], t1 = A[i][1];
                A[i][0] = A[j][0]; A[i][1] = A[j][1]; A[j][0] = t0; A[j][1] = t1;
            }
    double (*e)[2] = malloc(2 * (n + 1) * sizeof *e);
    double (*t)[2] = malloc(2 * (n + 1) * sizeof *t);
    int ne = 0, nt = 0;
    for (int i = 0; i < n; i++) {
        for (; ne > 1 && eA_(e[ne - 2], e[ne - 1], A[i]) <= 0;) ne--;
        e[ne][0] = A[i][0]; e[ne][1] = A[i][1]; ne++;
    }
    for (int i = n - 1; i >= 0; i--) {
        for (; nt > 1 && eA_(t[nt - 2], t[nt - 1], A[i]) <= 0;) nt--;
        t[nt][0] = A[i][0]; t[nt][1] = A[i][1]; nt++;
    }
    ne--; nt--; /* pop both */
    int k = 0;
    for (int i = 0; i < ne; i++) { out[k][0] = e[i][0]; out[k][1] = e[i][1]; k++; }
    for (int i = 0; i < nt; i++) { out[k][0] = t[i][0]; out[k][1] = t[i][1]; k++; }
    free(e); free(t);
    return k;
}

static double area_rA(const double (*A)[2], int n) {
    double s = 0;
    for (int i = 0; i < n; i++) {
        int j = (i + 1) % n;
        s += A[i][0] * A[j][1] - A[i][1] * A[j][0];
    }
    return fabs(s) / 2;
}

/* iA: total-least-squares line -> [g, l, c] with g*x + l*y = c */
static void line_iA(const double (*A)[2], int n, double out[3]) {
    double e = 0, t = 0;
    for (int i = 0; i < n; i++) { e += A[i][0]; t += A[i][1]; }
    e /= n; t /= n;
    double r = 0, o = 0, a = 0;
    for (int i = 0; i < n; i++) {
        double dx = A[i][0] - e, dy = A[i][1] - t;
        r += dx * dx; o += dx * dy; a += dy * dy;
    }
    double i2 = 0.5 * js_atan2(2 * o, r - a);
    double g = -js_sin(i2), l = js_cos(i2);
    out[0] = g; out[1] = l; out[2] = g * e + l * t;
}

/* gA: intersect normal-form lines; -1 if parallel (JS throws "Parallel edges") */
static int isect_gA(const double A[3], const double e[3], double out[2]) {
    double t = A[0] * e[1] - A[1] * e[0];
    if (fabs(t) < 1e-6) return -1;
    out[0] = (A[2] * e[1] - A[1] * e[2]) / t;
    out[1] = (A[0] * e[2] - A[2] * e[0]) / t;
    return 0;
}

/* detectTexture: edge map at <=320px, texture box filter, morph close,
 * 4-conn components, hull + quad fits. cfg: edge/threshold/radius with
 * defaults 0.13 / 0.33 / 4 (use_<flag>=0 -> default). */
static int detect_texture(const PrismFrame *A, double edge, int use_edge,
                          double thresh, int use_thresh, int radius, int use_radius,
                          DTQuadList *out, char *err, size_t errlen) {
    double r_edge = use_edge ? edge : 0.13;
    double t = fmin(1, 320.0 / (A->w > A->h ? A->w : A->h));
    int i = js_round(A->w * t), g = js_round(A->h * t);
    /* resampled gamma image l (float32 storage) */
    float *l = malloc((size_t)i * g * 3 * sizeof(float));
    for (int rr = 0; rr < g; rr++)
        for (int oo = 0; oo < i; oo++) {
            double a = oo / t, gg = rr / t;
            size_t I = 3 * ((size_t)rr * i + oo);
            if (a < 0 || gg < 0 || a >= A->w - 1 || gg >= A->h - 1) {
                l[I] = l[I + 1] = l[I + 2] = (float)srgb_q(1);
                continue;
            }
            int hh = (int)floor(a), nn = (int)floor(gg);
            double s = a - hh, C = gg - nn;
            size_t Q = 3 * ((size_t)nn * A->w + hh);
            for (int e = 0; e < 3; e++)
                l[I + e] = (float)srgb_q(
                    (A->p[Q + e] * (1 - s) + A->p[Q + 3 + e] * s) * (1 - C) +
                    (A->p[3 * A->w + Q + e] * (1 - s) + A->p[3 * A->w + 3 + Q + e] * s) * C);
        }
    /* edge map */
    float *Ie = calloc((size_t)i * g, sizeof(float));
    for (int A2 = 1; A2 < g - 1; A2++)
        for (int e2 = 1; e2 < i - 1; e2++) {
            size_t tt = 3 * ((size_t)A2 * i + e2);
            double r = 0;
            for (int A3 = 0; A3 < 2; A3++) {
                size_t e3 = tt + (A3 ? 3 * i : 3);
                double o = 0;
                for (int A4 = 0; A4 < 3; A4++) o += (l[tt + A4] - l[e3 + A4]) * (l[tt + A4] - l[e3 + A4]);
                double sq = sqrt(o);
                if (sq > r) r = sq;
            }
            Ie[(size_t)A2 * i + e2] = r > r_edge ? 1 : 0;
        }
    free(l);
    /* integral (float32 storage, double row accumulator) */
    float *hI = calloc((size_t)(i + 1) * (g + 1), sizeof(float));
    for (int A2 = 0; A2 < g; A2++) {
        double e2 = 0;
        for (int t2 = 0; t2 < i; t2++) {
            e2 += Ie[(size_t)A2 * i + t2];
            hI[(size_t)(A2 + 1) * (i + 1) + t2 + 1] = (float)(hI[(size_t)A2 * (i + 1) + t2 + 1] + e2);
        }
    }
    free(Ie);
    /* texture box filter */
    uint8_t *hb = malloc((size_t)g * i);
    int n2 = use_radius ? radius : 4;
    double thr = use_thresh ? thresh : 0.33;
    for (int A2 = 0; A2 < g; A2++)
        for (int e2 = 0; e2 < i; e2++) {
            int tt = e2 - n2 > 0 ? e2 - n2 : 0;
            int rr = e2 + n2 + 1 < i ? e2 + n2 + 1 : i;
            int oo = A2 - n2 > 0 ? A2 - n2 : 0;
            int aa = A2 + n2 + 1 < g ? A2 + n2 + 1 : g;
            double iv = hI[(size_t)aa * (i + 1) + rr] - hI[(size_t)oo * (i + 1) + rr] -
                        hI[(size_t)aa * (i + 1) + tt] + hI[(size_t)oo * (i + 1) + tt];
            hb[(size_t)A2 * i + e2] = iv / ((rr - tt) * (aa - oo)) > thr ? 1 : 0;
        }
    free(hI);
    /* morph close r=1 */
    uint8_t *h2 = malloc((size_t)g * i);
    morph_u8(hb, i, g, 1, 1, h2);
    morph_u8(h2, i, g, 1, 0, hb);
    free(h2);
    /* connected components */
    uint8_t *seen = calloc((size_t)g * i, 1);
    int *queue = malloc((size_t)g * i * sizeof(int));
    double (*boundary)[2] = malloc((size_t)g * i * sizeof *boundary);
    double (*hull)[2] = malloc((size_t)g * i * sizeof *hull);
    typedef struct { double (*hu)[2]; int nhu; int tail; double (*bnd)[2]; int nbnd; double ar; } Region;
    Region regs[64]; int nreg = 0;
    for (size_t A2 = 0; A2 < (size_t)g * i; A2++) {
        if (!hb[A2] || seen[A2]) continue;
        int e2 = 0, t2 = 1, nb = 0;
        queue[0] = (int)A2; seen[A2] = 1;
        while (e2 < t2) {
            int cur = queue[e2++];
            int oo = cur % i, aa = cur / i;
            int isb = 0;
            for (int e3 = 0; e3 < 4; e3++) {
                int rr = e3 == 0 ? (oo > 0 ? cur - 1 : -1)
                       : e3 == 1 ? (oo < i - 1 ? cur + 1 : -1)
                       : e3 == 2 ? (aa > 0 ? cur - i : -1)
                       : (aa < g - 1 ? cur + i : -1);
                if (rr < 0 || !hb[rr]) isb = 1;
                else if (!seen[rr]) { seen[rr] = 1; queue[t2++] = rr; }
            }
            if (isb) { boundary[nb][0] = oo; boundary[nb][1] = aa; nb++; }
        }
        if (t2 < 100) continue;
        memcpy(hull, boundary, nb * sizeof *hull);
        int nhu = hull_tA(hull, nb, hull); /* sorts in place, hull in front */
        /* JS tA sorts the boundary array itself in place; later boundary
         * filters (iA fits) iterate it in that sorted order. Match it. */
        for (int a4 = 0; a4 < nb - 1; a4++)
            for (int b4 = a4 + 1; b4 < nb; b4++)
                if (boundary[b4][0] < boundary[a4][0] ||
                    (boundary[b4][0] == boundary[a4][0] && boundary[b4][1] < boundary[a4][1])) {
                    double tx = boundary[a4][0], ty = boundary[a4][1];
                    boundary[a4][0] = boundary[b4][0]; boundary[a4][1] = boundary[b4][1];
                    boundary[b4][0] = tx; boundary[b4][1] = ty;
                }
        double ar = area_rA(hull, nhu);
        double minx = 1e300, maxx = -1e300, miny = 1e300, maxy = -1e300;
        for (int k = 0; k < nhu; k++) {
            if (hull[k][0] < minx) minx = hull[k][0]; if (hull[k][0] > maxx) maxx = hull[k][0];
            if (hull[k][1] < miny) miny = hull[k][1]; if (hull[k][1] > maxy) maxy = hull[k][1];
        }
        double asp = (maxx - minx) / (maxy - miny);
        if (t2 / ar < 0.04 || asp < 0.4 || asp > 2.5) continue;
        if (nreg < 64) {
            regs[nreg].hu = malloc(nhu * sizeof *regs[nreg].hu);
            memcpy(regs[nreg].hu, hull, nhu * sizeof *regs[nreg].hu);
            regs[nreg].nhu = nhu; regs[nreg].tail = t2; regs[nreg].ar = ar;
            regs[nreg].bnd = malloc(nb * sizeof *regs[nreg].bnd);
            memcpy(regs[nreg].bnd, boundary, nb * sizeof *regs[nreg].bnd);
            regs[nreg].nbnd = nb;
            nreg++;
        }
    }
    free(boundary); free(hull); free(queue); free(seen); free(hb);
    /* sort regions by area desc (stable) */
    for (int a2 = 0; a2 < nreg - 1; a2++)
        for (int b2 = a2 + 1; b2 < nreg; b2++)
            if (regs[b2].ar > regs[a2].ar) { Region tmp = regs[a2]; regs[a2] = regs[b2]; regs[b2] = tmp; }
    if (!nreg) {
        snprintf(err, errlen, "No code found. Use a plain background with a wide white margin.");
        return -1;
    }
    for (int ri = 0; ri < nreg && ri < 3; ri++) {
        Region *R = &regs[ri];
        int nhu = R->nhu;
        /* min-area rect (rotating calipers over hull edges) */
        double best = 1.0 / 0.0, bq[4][2]; int have = 0;
        for (int rr = 0; rr < nhu; rr++) {
            double *o = R->hu[rr], *a2 = R->hu[(rr + 1) % nhu];
            double g2 = a2[0] - o[0], l2 = a2[1] - o[1];
            double I2 = js_hypot2(g2, l2);
            g2 /= I2; l2 /= I2;
            double smin = 1e300, smax = -1e300, nmin = 1e300, nmax = -1e300;
            for (int k = 0; k < nhu; k++) {
                double hp = R->hu[k][0] * g2 + R->hu[k][1] * l2;
                double np = -R->hu[k][0] * l2 + R->hu[k][1] * g2;
                if (hp < smin) smin = hp; if (hp > smax) smax = hp;
                if (np < nmin) nmin = np; if (np > nmax) nmax = np;
            }
            double B = (smax - smin) * (nmax - nmin);
            if (B < best) {
                best = B; have = 1;
                double corners[4][2] = {{smin, nmin}, {smax, nmin}, {smax, nmax}, {smin, nmax}};
                for (int k = 0; k < 4; k++) {
                    bq[k][0] = (corners[k][0] * g2 - corners[k][1] * l2 + 0.5) / t;
                    bq[k][1] = (corners[k][0] * l2 + corners[k][1] * g2 + 0.5) / t;
                }
            }
        }
        if (have) dtq_push(out, (const double (*)[2])bq);
        /* simplify hull copy to 4 vertices (max(0.1, len) variant) */
        double (*r2)[2] = malloc(nhu * sizeof *r2);
        memcpy(r2, R->hu, nhu * sizeof *r2);
        int nr = nhu;
        while (nr > 4) {
            double bestc = 1.0 / 0.0; int be = 0;
            for (int tt = 0; tt < nr; tt++) {
                double *po = r2[(tt + nr - 1) % nr], *pa = r2[(tt + 1) % nr];
                double ic = fabs(eA_(po, r2[tt], pa)) / fmax(0.1, js_hypot2(pa[0] - po[0], pa[1] - po[1]));
                if (ic < bestc) { bestc = ic; be = tt; }
            }
            memmove(r2 + be, r2 + be + 1, (nr - be - 1) * sizeof *r2); nr--;
        }
        if (nr == 4) {
            double q4[4][2];
            for (int k = 0; k < 4; k++) { q4[k][0] = (r2[k][0] + 0.5) / t; q4[k][1] = (r2[k][1] + 0.5) / t; }
            dtq_push(out, (const double (*)[2])q4);
            /* edge-refined quad */
            double lines[4][3]; int ok = 1;
            for (int tt = 0; tt < 4 && ok; tt++) {
                double *o = r2[tt], *a2 = r2[(tt + 1) % 4];
                int ii = -1, gg = -1;
                for (int k = 0; k < nhu; k++) {
                    if (R->hu[k][0] == o[0] && R->hu[k][1] == o[1]) ii = k;
                    if (R->hu[k][0] == a2[0] && R->hu[k][1] == a2[1]) gg = k;
                }
                double bestg = 0; int bi = -1;
                for (int e2 = ii; e2 != gg; e2 = (e2 + 1) % nhu) {
                    double *t3 = R->hu[e2], *r3 = R->hu[(e2 + 1) % nhu];
                    double o2 = js_hypot2(t3[0] - r3[0], t3[1] - r3[1]);
                    if (o2 > bestg) { bestg = o2; bi = e2; }
                }
                double hh[2], nn[2];
                if (bi >= 0) { memcpy(hh, R->hu[bi], 16); memcpy(nn, R->hu[(bi + 1) % nhu], 16); }
                else { memcpy(hh, o, 16); memcpy(nn, a2, 16); }
                double (*spts)[2] = malloc(R->nbnd * sizeof *spts);
                int ns = 0;
                for (int k = 0; k < R->nbnd; k++)
                    if (fabs(eA_(hh, nn, R->bnd[k])) / fmax(1, bestg) < 2) { spts[ns][0] = R->bnd[k][0]; spts[ns][1] = R->bnd[k][1]; ns++; }
                if (ns > 2) line_iA(spts, ns, lines[tt]);
                else { double pts[2][2] = {{hh[0], hh[1]}, {nn[0], nn[1]}}; line_iA(pts, 2, lines[tt]); }
                free(spts);
            }
            double tq[4][2];
            for (int tt = 0; tt < 4 && ok; tt++)
                if (isect_gA(lines[(tt + 3) % 4], lines[tt], tq[tt]) != 0) ok = 0;
            if (ok) {
                double aq = area_rA(tq, 4);
                if (aq > 0.6 * R->ar && aq < 1.5 * R->ar) {
                    double q5[4][2];
                    for (int k = 0; k < 4; k++) { q5[k][0] = (tq[k][0] + 0.5) / t; q5[k][1] = (tq[k][1] + 0.5) / t; }
                    dtq_push(out, (const double (*)[2])q5);
                }
            }
        }
        free(r2);
        /* second simplify pass (plain len, break > 0.7), top-4 edges */
        double (*o2)[2] = malloc(nhu * sizeof *o2);
        memcpy(o2, R->hu, nhu * sizeof *o2);
        int no = nhu;
        while (no > 4) {
            double bestc = 1.0 / 0.0; int be = 0;
            for (int tt = 0; tt < no; tt++) {
                double *pr = o2[(tt + no - 1) % no], *pa = o2[(tt + 1) % no];
                double ic = fabs(eA_(pr, o2[tt], pa)) / js_hypot2(pa[0] - pr[0], pa[1] - pr[1]);
                if (ic < bestc) { bestc = ic; be = tt; }
            }
            if (bestc > 0.7) break;
            memmove(o2 + be, o2 + be + 1, (no - be - 1) * sizeof *o2); no--;
        }
        /* segments sorted len desc, top 4, re-sort by index */
        typedef struct { int idx; double len; } Seg;
        Seg *segs = malloc(no * sizeof *segs);
        for (int e2 = 0; e2 < no; e2++)
            segs[e2] = (Seg){ e2, js_hypot2(o2[e2][0] - o2[(e2 + 1) % no][0], o2[e2][1] - o2[(e2 + 1) % no][1]) };
        for (int a3 = 0; a3 < no - 1; a3++)
            for (int b3 = a3 + 1; b3 < no; b3++)
                if (segs[b3].len > segs[a3].len) { Seg tmp = segs[a3]; segs[a3] = segs[b3]; segs[b3] = tmp; }
        /* stable sort len desc (strict > keeps tie order) */
        Seg top[4];
        int ntake = no < 4 ? no : 4;
        for (int k = 0; k < ntake; k++) top[k] = segs[k];
        free(segs);
        for (int a3 = 0; a3 < ntake - 1; a3++)
            for (int b3 = a3 + 1; b3 < ntake; b3++)
                if (top[b3].idx < top[a3].idx) { Seg tmp = top[a3]; top[a3] = top[b3]; top[b3] = tmp; }
        if (ntake == 4) {
            double lines[4][3]; int ok = 1;
            for (int e2 = 0; e2 < 4 && ok; e2++) {
                double *t3 = o2[top[e2].idx], *r3 = o2[(top[e2].idx + 1) % no];
                double l3 = js_hypot2(t3[0] - r3[0], t3[1] - r3[1]);
                double (*spts)[2] = malloc(R->nbnd * sizeof *spts);
                int ns = 0;
                for (int k = 0; k < R->nbnd; k++)
                    if (fabs(eA_(t3, r3, R->bnd[k])) / l3 < 2) { spts[ns][0] = R->bnd[k][0]; spts[ns][1] = R->bnd[k][1]; ns++; }
                if (ns >= 2) line_iA(spts, ns, lines[e2]);
                else { double pts[2][2] = {{t3[0], t3[1]}, {r3[0], r3[1]}}; line_iA(pts, 2, lines[e2]); }
                free(spts);
            }
            double tq[4][2];
            for (int e2 = 0; e2 < 4 && ok; e2++)
                if (isect_gA(lines[(e2 + 3) % 4], lines[e2], tq[e2]) != 0) ok = 0;
            if (ok) {
                double q6[4][2];
                for (int k = 0; k < 4; k++) { q6[k][0] = (tq[k][0] + 0.5) / t; q6[k][1] = (tq[k][1] + 0.5) / t; }
                dtq_push(out, (const double (*)[2])q6);
            }
        }
        free(o2);
    }
    for (int ri = 0; ri < nreg; ri++) { free(regs[ri].hu); free(regs[ri].bnd); }
    if (!out->n) {
        snprintf(err, errlen, "Could not fit four edges");
        return -1;
    }
    return 0;
}


/* split uA's "stage:message" err string (local copy; prism_read.c's is static) */
static void df_split_err(const char *s, PrismErr *e) {
    const char *c = strchr(s, ':');
    if (c) {
        size_t n = (size_t)(c - s);
        if (n >= sizeof e->stage) n = sizeof e->stage - 1;
        memcpy(e->stage, s, n); e->stage[n] = 0;
        snprintf(e->msg, sizeof e->msg, "%s", c + 1);
    } else {
        snprintf(e->stage, sizeof e->stage, "undefined");
        snprintf(e->msg, sizeof e->msg, "%s", s);
    }
}

/* ---- PrismDistFit.read ---- */

typedef struct {
    PrismMap h;
    const PrismLayout *l;
    double quad[4][2];
    double score, cost;
    int seq;
} DFHyp;

static int df_cmp(const void *pa, const void *pb) {
    const DFHyp *A = pa, *e = pb;
    if (A->score != e->score) return A->score < e->score ? 1 : -1;
    if (A->cost != e->cost) return A->cost > e->cost ? 1 : -1;
    return A->seq - e->seq;
}

/* rank i(): 48-subsample cost/score (readable fallback) */
static void df_rank(const DFields *F, const PrismMap *c, const PrismLayout *t, double *cost, double *score) {
    int nk = t->n_known;
    int step = nk / 48; if (step < 1) step = 1;
    double r = 0; int o = 0;
    for (int a = 0; a < nk; a += step) {
        const PrismCell *cell = t->known[a];
        double gx, gy;
        map_point(c, cell->x, cell->y, &gx, &gy);
        double l2 = fields_at(F, known_symbol(cell, 0), gx, gy);
        double v = l2 * l2; if (v > 25) v = 25;
        r += v; o++;
    }
    *cost = r / o;
    *score = 1 / (1 + r / o);
}

/* score I(): 160-subsample known + header bits (readable fallback) */
static double df_score(const DFields *F, const PrismMap *R, const PrismLayout *S,
                       const PrismCell **J, int nj) {
    double *A = malloc(nj * sizeof(double));
    for (int k = 0; k < nj; k++) {
        double gx, gy;
        map_point(R, J[k]->x, J[k]->y, &gx, &gy);
        double o = fields_at(F, known_symbol(J[k], 0), gx, gy);
        double v = o * o; if (v > 64) v = 64;
        A[k] = v;
    }
    for (int a = 0; a < nj - 1; a++) /* stable ascending */
        for (int b = a + 1; b < nj; b++)
            if (A[b] < A[a]) { double t2 = A[a]; A[a] = A[b]; A[b] = t2; }
    int t = (int)floor(0.85 * nj);
    double r = 0;
    for (int k = 0; k < t; k++) r += A[k];
    r /= t;
    free(A);
    double o = 0;
    for (int A2 = 0; A2 < 24; A2++) {
        double t2 = 0, r2 = 0;
        for (int k = 0; k < S->n_headers; k++) {
            const PrismCell *hc = S->headers[k];
            if (hc->header % 24 != A2) continue;
            double gx, gy;
            map_point(R, hc->x, hc->y, &gx, &gy);
            double a3 = fields_at(F, 8, gx, gy), i3 = fields_at(F, 0, gx, gy);
            double v1 = a3 * a3; if (v1 > 36) v1 = 36;
            double v2 = i3 * i3; if (v2 > 36) v2 = 36;
            t2 += v1; r2 += v2;
        }
        o += t2 < r2 ? t2 : r2;
    }
    return r + (o / 72) * 0.35;
}

int prism_distfit_read(const uint8_t *rgba, int w, int h, PrismRead *out) {
    memset(out, 0, sizeof *out);
    prism_budget_set(15.0); /* JS DistFit.read: Prism.beginDecode(15e3) */
    const double df_t0 = prism_now_seconds();
    DFields F;
    fields_compute(rgba, w, h, &F);
    PrismFrame *fr = frame_create(w, h, rgba);
    /* texture candidates, 3 configs */
    DTQuadList cands = {0};
    char derr[160] = {0};
    detect_texture(fr, 0, 0, 0, 0, 0, 0, &cands, derr, sizeof derr); /* errors swallowed */
    /* config {threshold:0.5, edge:0.13}, then {threshold:0.4, edge:0.2} */
    detect_texture(fr, 0.13, 1, 0.5, 1, 0, 0, &cands, derr, sizeof derr);
    detect_texture(fr, 0.2, 1, 0.4, 1, 0, 0, &cands, derr, sizeof derr);
    /* dedup: drop quads within 100 sq of ANY earlier quad (any rotation) */
    DTQuadList ded = {0};
    for (int i = 0; i < cands.n; i++) {
        int dup = 0;
        for (int j = 0; j < i && !dup; j++)
            for (int rr = 0; rr < 4 && !dup; rr++) {
                double s = 0;
                for (int k = 0; k < 4; k++)
                    s += (cands.v[i].p[k][0] - cands.v[j].p[(k + rr) % 4][0]) * (cands.v[i].p[k][0] - cands.v[j].p[(k + rr) % 4][0]) +
                         (cands.v[i].p[k][1] - cands.v[j].p[(k + rr) % 4][1]) * (cands.v[i].p[k][1] - cands.v[j].p[(k + rr) % 4][1]);
                if (s < 100) dup = 1;
            }
        if (!dup) dtq_push(&ded, (const double (*)[2])cands.v[i].p);
    }
    /* scale variants x1, 1.04, 1.08 about centroid */
    DTQuadList vars = {0};
    for (int i = 0; i < ded.n; i++) {
        double cx = 0, cy = 0;
        for (int k = 0; k < 4; k++) { cx += ded.v[i].p[k][0]; cy += ded.v[i].p[k][1]; }
        cx /= 4; cy /= 4;
        for (int s2 = 0; s2 < 3; s2++) {
            static const double sc[3] = {1, 1.04, 1.08};
            double q[4][2];
            for (int k = 0; k < 4; k++) {
                q[k][0] = cx + (ded.v[i].p[k][0] - cx) * sc[s2];
                q[k][1] = cy + (ded.v[i].p[k][1] - cy) * sc[s2];
            }
            dtq_push(&vars, (const double (*)[2])q);
        }
    }
    /* hypotheses: per quad x size x rotation, warp pre-search */
    DFHyp *hyps = NULL; int nh = 0, cap = 0;
    static const double S1[3] = {-6, 0, 6}, S2[2] = {0, 6}, S3[2] = {0, 3};
    static const double T2[2] = {0, -3};
    for (int ci = 0; ci < vars.n; ci++)
        for (int Q = 0; Q < 6; Q++) {
            const PrismLayout *E = layout_get(Q);
            double src[4][2];
            corners_of(E, src);
            for (int B = 0; B < 4; B++) {
                double f[4][2];
                for (int k = 0; k < 4; k++) { f[k][0] = vars.v[ci].p[(k + B) % 4][0]; f[k][1] = vars.v[ci].p[(k + B) % 4][1]; }
                PrismMap c;
                if (homography(src, f, &c) != 0) {
                    /* JS: uncaught "Singular geometry" propagates out of read */
                    snprintf(out->err.stage, sizeof out->err.stage, "undefined");
                    snprintf(out->err.msg, sizeof out->err.msg, "Singular geometry");
                    free(hyps); free(vars.v); free(ded.v); free(cands.v);
                    fields_free(&F); frame_free(fr);
                    return -1;
                }
                double wcost, wscore;
                df_rank(&F, &c, E, &wcost, &wscore);
                double u[10] = {0};
                for (int d = 0; d < 3; d++)
                    for (int y = 0; y < 3; y++)
                        for (int M = 0; M < 2; M++)
                            for (int D = 0; D < 2; D++) {
                                double p[10] = {S1[d], 0, 0, 0, 0, S1[y], S2[M], S3[D], 0, 0};
                                c.has_warp = 1; c.warpW = E->W; c.warpH = E->H;
                                memcpy(c.warpp, p, sizeof p);
                                double pc, ps;
                                df_rank(&F, &c, E, &pc, &ps);
                                if (ps > wscore || (ps == wscore && pc < wcost)) {
                                    wscore = ps; wcost = pc; memcpy(u, p, sizeof u);
                                }
                            }
                for (int F2 = 0; F2 < 3; F2++)
                    for (int k2 = 0; k2 < 3; k2++)
                        for (int G = 0; G < 2; G++) {
                            double p[10] = {0, 0, S1[F2], S1[k2], 0, 0, 0, 0, T2[G], T2[G]};
                            c.has_warp = 1; c.warpW = E->W; c.warpH = E->H;
                            memcpy(c.warpp, p, sizeof p);
                            double pc, ps;
                            df_rank(&F, &c, E, &pc, &ps);
                            if (ps > wscore) { wscore = ps; wcost = pc; memcpy(u, p, sizeof u); }
                        }
                c.has_warp = 1; c.warpW = E->W; c.warpH = E->H;
                memcpy(c.warpp, u, sizeof c.warpp);
                if (nh == cap) { cap = cap ? cap * 2 : 128; hyps = realloc(hyps, cap * sizeof *hyps); }
                DFHyp *H = &hyps[nh++];
                H->h = c; H->l = E; H->score = wscore; H->cost = wcost; H->seq = nh - 1;
                memcpy(H->quad, f, sizeof H->quad);
            }
        }
    free(vars.v); free(ded.v); free(cands.v);
    qsort(hyps, nh, sizeof *hyps, df_cmp);
    /* dedup by size+quad(2)+warp(0.1) vs earlier */
    DFHyp *kept = malloc((nh ? nh : 1) * sizeof *kept);
    int nk2 = 0;
    for (int i = 0; i < nh; i++) {
        int dup = 0;
        for (int j = 0; j < nk2 && !dup; j++) {
            if (kept[j].l->size != hyps[i].l->size) continue;
            double s = 0;
            for (int k = 0; k < 4; k++)
                s += (hyps[i].quad[k][0] - kept[j].quad[k][0]) * (hyps[i].quad[k][0] - kept[j].quad[k][0]) +
                     (hyps[i].quad[k][1] - kept[j].quad[k][1]) * (hyps[i].quad[k][1] - kept[j].quad[k][1]);
            if (s >= 2) continue;
            int all = 1;
            for (int k = 0; k < 10; k++) if (fabs(hyps[i].h.warpp[k] - kept[j].h.warpp[k]) >= 0.1) { all = 0; break; }
            if (all) dup = 1;
        }
        if (!dup) kept[nk2++] = hyps[i];
    }
    free(hyps);
    snprintf(out->err.stage, sizeof out->err.stage, "undefined");
    snprintf(out->err.msg, sizeof out->err.msg, "Nonlinear geometry did not decode");
    static const double XS[5] = {-8, -4, 0, 4, 8}, OS[5] = {-2, 0, 3, 6, 9};
    static const double SCALES[5] = {2, 1, 0.5, 0.25, 0.125};
    for (int Li = 0; Li < nk2 && Li < 20; Li++) {
        if (prism_fast_deadline_hit()) break;         /* JS: if (now > PrismFastDeadline) break */
        if (prism_now_seconds() - df_t0 > 15.0) break; /* JS: if (now - t > 15e3) break */
        PrismMap R = kept[Li].h;
        const PrismLayout *S = kept[Li].l;
        double N[4][2];
        memcpy(N, kept[Li].quad, sizeof N);
        double q[3];
        white_balance(fr, &R, S, q);
        /* J: known subsample 160 (mod filter) */
        int step = S->n_known / 160; if (step < 1) step = 1;
        const PrismCell **J = malloc((S->n_known / step + 2) * sizeof *J);
        int nj = 0;
        for (int k = 0; k < S->n_known; k++) if (k % step == 0) J[nj++] = S->known[k];
        double W = df_score(&F, &R, S, J, nj);
        double *K = R.warpp, P[10];
        memcpy(P, K, sizeof P);
        for (int xi = 0; xi < 5; xi++)
            for (int oi = 0; oi < 5; oi++) {
                int V = fabs(K[2]) + fabs(K[3]) > fabs(K[0]) + fabs(K[5]);
                int j2 = V ? 8 : 6;
                K[V ? 2 : 0] = XS[xi];
                K[j2] = V ? -OS[oi] : OS[oi];
                double sc = df_score(&F, &R, S, J, nj);
                if (sc < W) { W = sc; memcpy(P, K, sizeof P); }
            }
        memcpy(K, P, sizeof P);
        /* scale refine: warp params then quad corners */
        for (int si = 0; si < 5; si++) {
            double sc = SCALES[si];
            for (int pass = 0; pass < 3; pass++) {
                int improved = 0;
                for (int oi = 0; oi < 10; oi++) {
                    double aA2 = K[oi], iA2 = aA2;
                    for (int gi = 0; gi < 2; gi++) {
                        double gA2 = gi ? 1 : -1;
                        K[oi] = aA2 + gA2 * sc;
                        if (fabs(K[oi]) > 12) continue;
                        double lA2 = df_score(&F, &R, S, J, nj);
                        if (lA2 < W) { W = lA2; iA2 = K[oi]; improved = 1; }
                    }
                    K[oi] = iA2;
                }
                double rA2 = js_hypot2(N[1][0] - N[0][0], N[1][1] - N[0][1]) / S->W;
                double src[4][2];
                corners_of(S, src);
                for (int IA = 0; IA < 4; IA++)
                    for (int hA = 0; hA < 2; hA++) {
                        double nA = N[IA][hA], sA2 = nA;
                        for (int ci = 0; ci < 2; ci++) {
                            double CA = ci ? 1 : -1;
                            N[IA][hA] = nA + CA * sc * rA2 * 0.35;
                            PrismMap QA;
                            if (homography(src, N, &QA) != 0) {
                                snprintf(out->err.stage, sizeof out->err.stage, "undefined");
                                snprintf(out->err.msg, sizeof out->err.msg, "Singular geometry");
                                free(J); goto next_candidate;
                            }
                            QA.has_warp = R.has_warp; QA.warpW = R.warpW; QA.warpH = R.warpH;
                            memcpy(QA.warpp, R.warpp, sizeof QA.warpp);
                            PrismMap EA2 = R;
                            R = QA;
                            double BA2 = df_score(&F, &R, S, J, nj);
                            if (BA2 < W) { W = BA2; sA2 = N[IA][hA]; improved = 1; }
                            else R = EA2;
                        }
                        N[IA][hA] = sA2;
                        {
                            PrismMap tmp;
                            if (homography(src, N, &tmp) != 0) {
                                snprintf(out->err.stage, sizeof out->err.stage, "undefined");
                                snprintf(out->err.msg, sizeof out->err.msg, "Singular geometry");
                                free(J); goto next_candidate;
                            }
                            tmp.has_warp = R.has_warp; tmp.warpW = R.warpW; tmp.warpH = R.warpH;
                            memcpy(tmp.warpp, R.warpp, sizeof tmp.warpp);
                            R = tmp;
                        }
                    }
                if (!improved) break;
            }
        }
        white_balance(fr, &R, S, q);
        /* classify + decode with headers.slice(0,3); dense-mesh retry */
        {
            PrismClassify cA;
            const char *uerr = NULL;
            PrismErr g2; snprintf(g2.stage, sizeof g2.stage, "undefined"); g2.msg[0] = 0;
            int success = 0;
            if (uA_classify(fr, &R, S, 0, q, NULL, &cA, &uerr) != 0) {
                df_split_err(uerr, &g2);           /* classify throw -> g */
                out->err = g2;
                goto next_candidate;
            }
            {
                PrismPayload fA; memset(&fA, 0, sizeof fA);
                int have_fA = 0;
                if (cA.known_match < 0.65) {       /* throw Error("Weak known-cell support") */
                    if (cA.known_match < 0.5 || W > 3.5)   /* catch rethrows */
                        snprintf(g2.msg, sizeof g2.msg, "Weak known-cell support");
                    else
                        goto dense_retry;
                } else {
                    PrismClassify c3 = cA;
                    if (c3.n_headers > 3) c3.n_headers = 3;
                    PrismErr pe;
                    if (prism_decode_class(&c3, &fA, &pe) == 0) have_fA = 1;
                    else if (cA.known_match < 0.5 || W > 3.5) g2 = pe;  /* rethrow mA */
                    else {
                    dense_retry:;
                        PrismMesh *m1 = qa_build_dense_mesh(fr, &R, S, 0, q, NULL);
                        PrismMesh *m2 = qa_build_dense_mesh(fr, &R, S, 0, q, m1);
                        mesh_free(m1);
                        classify_free(&cA);
                        uerr = NULL;
                        if (uA_classify(fr, &R, S, 0, q, m2, &cA, &uerr) != 0) {
                            mesh_free(m2);
                            df_split_err(uerr, &g2);   /* propagates to g */
                            goto cand_close;
                        }
                        mesh_free(m2);
                        if (cA.known_match < 0.7) {
                            snprintf(g2.msg, sizeof g2.msg, "Weak mesh known-cell support");
                            goto cand_close;
                        }
                        PrismClassify c4 = cA;
                        if (c4.n_headers > 3) c4.n_headers = 3;
                        PrismErr pe2;
                        if (prism_decode_class(&c4, &fA, &pe2) == 0) have_fA = 1;
                        else g2 = pe2;                  /* propagates to g */
                    }
                }
                if (have_fA) {
                    if (!fA.n_bytes) {
                        payload_free(&fA);
                        snprintf(g2.stage, sizeof g2.stage, "undefined");
                        snprintf(g2.msg, sizeof g2.msg, "Nonlinear recovery does not accept empty payload hypotheses");
                    } else {
                        out->ok = 1;
                        out->payload = fA;
                        out->quality = cA.known_match;
                        memcpy(out->quad, N, sizeof out->quad);
                        memcpy(out->h, R.h, sizeof out->h);
                        out->layout_size = S->size;
                        out->sigma = cA.sigma;
                        out->radius = js_hypot2(N[1][0] - N[0][0], N[1][1] - N[0][1]) / S->W;
                        memcpy(out->warp, R.warpp, sizeof out->warp);
                        out->reader = "original cells + fitted nonlinear surface";
                        success = 1;
                    }
                }
            cand_close:
                classify_free(&cA);
                if (success) {
                    free(J); free(kept);
                    fields_free(&F); frame_free(fr);
                    return 0;
                }
                out->err = g2;
            }
        }
    next_candidate:
        free(J);
    }
    free(kept);
    fields_free(&F);
    frame_free(fr);
    return -1;
}

/* PrismFastReader.read: mix gate -> readImage(no export fallback) -> DistFit */
double prism_fb_ms = 0; /* page __fastBudget posted per attempt */

static void set_err_df(PrismRead *out, const char *stage, const char *msg) {
    snprintf(out->err.stage, sizeof out->err.stage, "%s", stage);
    snprintf(out->err.msg, sizeof out->err.msg, "%s", msg);
}

int prism_fast_read(const uint8_t *rgba, int w, int h, PrismRead *out) {
    memset(out, 0, sizeof *out);
    /* PrismFastReader.read(A, FBW): overall r = t + (FBW || 950);
       fast deadline = t + (FBW ? round(FBW*0.66) : 700) for the readImage phase */
    const double fb = prism_fb_ms;
    const double t = prism_now_seconds();
    /* e0ec151: read() throws "stopped" when the page overall cap already passed */
    if (prism_page_cap_s > 0 && t > prism_page_cap_s) {
        prism_cap_stopped = 1;
        set_err_df(out, "fast", "Read stopped: six-second limit reached");
        return -1;
    }
    double r = t + (fb > 0 ? fb : 950) / 1000.0;
    /* the page timer kills the attempt at the overall cap: model as r = min(r, cap);
       a past-r outcome then means the attempt died "stopped" */
    int cap_binding = 0;
    if (prism_page_cap_s > 0 && prism_page_cap_s < r) { r = prism_page_cap_s; cap_binding = 1; }
    prism_overall_deadline_set(r);
    prism_fast_deadline_set(t + (fb > 0 ? floor(fb * 0.66 + 0.5) : 700) / 1000.0);
    int rc = -1;
    if (prism_flag_direct) {
        /* e0ec151 worker: PrismDirectOnly -> mixDirect only, else throw */
        PrismMixResult *z = prism_mix_direct(rgba, w, h);
        if (z && prism_now_seconds() <= r) {
            out->ok = 1;
            out->payload = z->payload;
            out->quality = z->quality;
            memcpy(out->h, z->h, sizeof out->h);
            out->radius = z->radius;
            out->sigma = z->sigma;
            for (int k = 0; k < 4; k++) out->quad[k][0] = out->quad[k][1] = 0.0 / 0.0;
            free(z);
            rc = 0;
        } else {
            if (z) { payload_free(&z->payload); free(z); }
            if (cap_binding && prism_now_seconds() > r) {
                prism_cap_stopped = 1;
                set_err_df(out, "fast", "Read stopped: six-second limit reached");
            } else {
                set_err_df(out, "fast", "No direct mixing read");
            }
        }
        prism_fast_deadline_set(0);
        prism_overall_deadline_set(0);
        return rc;
    }
    if (prism_flag_mix) {
        PrismMixResult *z = prism_mix_direct(rgba, w, h);
        if (z) {
            out->ok = 1;
            out->payload = z->payload;
            out->quality = z->quality;
            memcpy(out->h, z->h, sizeof out->h);
            out->radius = z->radius;
            out->sigma = z->sigma;
            for (int k = 0; k < 4; k++) out->quad[k][0] = out->quad[k][1] = 0.0 / 0.0; /* JS mix result has no quad */
            free(z);
            rc = 0;
        }
    }
    if (rc && prism_read_image(rgba, w, h, 0, out) == 0) rc = 0;
    if (rc == 0 && prism_now_seconds() > r) { /* JS success wrapper: past-overall success is an error */
        prism_read_free(out);
        memset(out, 0, sizeof *out);
        if (cap_binding) { prism_cap_stopped = 1; set_err_df(out, "fast", "Read stopped: six-second limit reached"); }
        else set_err_df(out, "fast", "No verified read within one second");
        rc = -1;
    }
    if (rc) {
        PrismErr e1 = out->err;
        prism_fast_deadline_set(r); /* DistFit phase runs under the overall deadline */
        uint8_t *norm = malloc((size_t)w * h * 4);
        prism_local_normalize(rgba, w, h, norm);
        if (prism_now_seconds() > r) {
            free(norm);
            if (cap_binding) { prism_cap_stopped = 1; set_err_df(out, "fast", "Read stopped: six-second limit reached"); }
            else set_err_df(out, "fast", "Fast read budget reached");
        } else {
            rc = prism_distfit_read(norm, w, h, out);
            free(norm);
            if (rc == 0 && prism_now_seconds() > r) {
                prism_read_free(out);
                memset(out, 0, sizeof *out);
                if (cap_binding) { prism_cap_stopped = 1; set_err_df(out, "fast", "Read stopped: six-second limit reached"); }
                else set_err_df(out, "fast", "No verified read within one second");
                rc = -1;
            }
        }
        if (rc) (void)e1; /* DistFit error replaces the readImage error */
    }
    prism_fast_deadline_set(0); /* JS finally: PrismFastDeadline = Infinity */
    prism_overall_deadline_set(0);
    return rc;
}

/* ---- probe entry points for test_distfit.c ---- */
int df_probe_fields(const uint8_t *rgba, int W, int H, char *line, size_t cap) {
    DFields F;
    fields_compute(rgba, W, H, &F);
    uint64_t u; memcpy(&u, &F.scale, 8);
    int o = snprintf(line, cap, "FIELDS w=%d h=%d scale=%016llx", F.w, F.h, (unsigned long long)u);
    for (int k = 0; k < 9; k++) {
        uint64_t h2 = 0xcbf29ce484222325ULL;
        const uint8_t *p = (const uint8_t *)F.maps[k];
        for (size_t i = 0; i < (size_t)F.w * F.h * 4; i++) { h2 ^= p[i]; h2 *= 0x100000001b3ULL; }
        o += snprintf(line + o, cap - o, " m%d=%016llx", k, (unsigned long long)h2);
    }
    fields_free(&F);
    return 0;
}

int df_probe_texture(const uint8_t *rgba, int W, int H, char (*lines)[4096], int maxlines) {
    PrismFrame *fr = frame_create(W, H, rgba);
    int n = 0;
    for (int cfg = 0; cfg < 3 && n < maxlines; cfg++) {
        DTQuadList ql = {0};
        char derr[160] = {0};
        int rc;
        if (cfg == 0) rc = detect_texture(fr, 0, 0, 0, 0, 0, 0, &ql, derr, sizeof derr);
        else if (cfg == 1) rc = detect_texture(fr, 0.13, 1, 0.5, 1, 0, 0, &ql, derr, sizeof derr);
        else rc = detect_texture(fr, 0.2, 1, 0.4, 1, 0, 0, &ql, derr, sizeof derr);
        if (rc != 0) {
            char em[512]; size_t o = 0;
            em[o++] = '"';
            for (const char *p = derr; *p && o + 2 < sizeof em; p++) em[o++] = *p;
            em[o++] = '"'; em[o] = 0;
            snprintf(lines[n++], 4096, "DT err=%s", em);
        } else {
            int o = snprintf(lines[n], 4096, "DT n=%d", ql.n);
            for (int q = 0; q < ql.n; q++) {
                o += snprintf(lines[n] + o, 4096 - o, " q=");
                for (int k = 0; k < 4; k++) {
                    uint64_t u1, u2;
                    memcpy(&u1, &ql.v[q].p[k][0], 8); memcpy(&u2, &ql.v[q].p[k][1], 8);
                    o += snprintf(lines[n] + o, 4096 - o, "%s%016llx,%016llx", k ? ";" : "",
                                  (unsigned long long)u1, (unsigned long long)u2);
                    if (k < 3) { /* separator handled above */ }
                }
            }
            n++;
        }
        free(ql.v);
    }
    frame_free(fr);
    return n;
}
