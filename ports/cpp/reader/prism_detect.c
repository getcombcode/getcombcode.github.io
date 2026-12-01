/* prism_detect.c - exact port of r721 detect: lApq (quad detect), lA (legacy boundary).
   All float32/double semantics replicated: Float32Array stores round to float,
   accumulations in double. JS Math.* via prism_jsmath. */
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include "prism_reader.h"
#include "prism_jsmath.h"
#include "prism_detect.h"
#include <stdio.h>

static double clampd(double v, double lo, double hi) { return v < lo ? lo : (v > hi ? hi : v); }

/* sRGB encode q() = srgb_q from image layer */
extern double srgb_q(double A);

/* ---- dynamic int-point list ---- */
typedef struct { int *x, *y; int n, cap; } IPts;
static void ipush(IPts *a, int x, int y) {
    if (a->n == a->cap) { a->cap = a->cap ? a->cap * 2 : 256; a->x = realloc(a->x, a->cap * sizeof(int)); a->y = realloc(a->y, a->cap * sizeof(int)); }
    a->x[a->n] = x; a->y[a->n] = y; a->n++;
}
static void ifree(IPts *a) { free(a->x); free(a->y); a->x = a->y = 0; a->n = a->cap = 0; }
/* JS tA() sorts the boundary array in place (x, then y) before building the hull;
 * the component keeps that sorted array and iA's float sums run in this order.
 * Boundary pixels are unique, so any correct sort gives the identical order. */
static int cmp_xy_(const void *pa, const void *pb) {
    const int *a = pa, *b = pb;
    if (a[0] != b[0]) return a[0] < b[0] ? -1 : 1;
    if (a[1] != b[1]) return a[1] < b[1] ? -1 : 1;
    return 0;
}
static void isort_xy(IPts *a) {
    int (*p)[2] = malloc((size_t)a->n * sizeof *p);
    for (int i = 0; i < a->n; i++) { p[i][0] = a->x[i]; p[i][1] = a->y[i]; }
    qsort(p, a->n, sizeof *p, cmp_xy_);
    for (int i = 0; i < a->n; i++) { a->x[i] = p[i][0]; a->y[i] = p[i][1]; }
    free(p);
}

/* ---- dynamic double-point list ---- */
typedef struct { double *x, *y; int n, cap; } DPts;
static void dpush(DPts *a, double x, double y) {
    if (a->n == a->cap) { a->cap = a->cap ? a->cap * 2 : 64; a->x = realloc(a->x, a->cap * sizeof(double)); a->y = realloc(a->y, a->cap * sizeof(double)); }
    a->x[a->n] = x; a->y[a->n] = y; a->n++;
}
static void dfree(DPts *a) { free(a->x); free(a->y); a->x = a->y = 0; a->n = a->cap = 0; }

/* cross product eA on int points */
static long long icr(long ax, long ay, long bx, long by, long cx, long cy) {
    return (bx - ax) * (cy - ay) - (by - ay) * (cx - ax);
}
/* eA on doubles */
static double dcr(double ax, double ay, double bx, double by, double cx, double cy) {
    return (bx - ax) * (cy - ay) - (by - ay) * (cx - ax);
}

/* tA: convex hull of int points (monotone chain), JS semantics:
   sorts a COPY by (x,y); lower then upper; pops both ends; concat. */
static void hull_of(const int *xs, const int *ys, int n, IPts *out) {
    int *ix = malloc(n * sizeof(int));
    for (int i = 0; i < n; i++) ix[i] = i;
    /* stable sort by (x,y) */
    for (int i = 1; i < n; i++) { int k = ix[i], j = i - 1; while (j >= 0 && (xs[ix[j]] > xs[k] || (xs[ix[j]] == xs[k] && ys[ix[j]] > ys[k]))) { ix[j + 1] = ix[j]; j--; } ix[j + 1] = k; }
    IPts lo = {0}, up = {0};
    for (int i = 0; i < n; i++) {
        int p = ix[i];
        while (lo.n >= 2 && icr(lo.x[lo.n - 2], lo.y[lo.n - 2], lo.x[lo.n - 1], lo.y[lo.n - 1], xs[p], ys[p]) <= 0) lo.n--;
        ipush(&lo, xs[p], ys[p]);
    }
    for (int i = n - 1; i >= 0; i--) {
        int p = ix[i];
        while (up.n >= 2 && icr(up.x[up.n - 2], up.y[up.n - 2], up.x[up.n - 1], up.y[up.n - 1], xs[p], ys[p]) <= 0) up.n--;
        ipush(&up, xs[p], ys[p]);
    }
    lo.n--; up.n--;
    for (int i = 0; i < lo.n; i++) ipush(out, lo.x[i], lo.y[i]);
    for (int i = 0; i < up.n; i++) ipush(out, up.x[i], up.y[i]);
    ifree(&lo); ifree(&up);
    free(ix);
}

/* rA: polygon area (int points) */
static double poly_area_i(const int *xs, const int *ys, int n) {
    double a = 0;
    for (int i = 0; i < n; i++) {
        int j = (i + 1) % n;
        a += (double)xs[i] * ys[j] - (double)ys[i] * xs[j];
    }
    return fabs(a) / 2;
}

/* iA: line fit -> out[3] = {g=-sin(t), l=cos(t), c=g*mx+l*my} */
static void line_fit(const double *xs, const double *ys, int n, double out[3]) {
    double e = 0, t = 0;
    for (int i = 0; i < n; i++) { e += xs[i]; t += ys[i]; }
    e /= n; t /= n;
    double r = 0, o = 0, a = 0;
    for (int i = 0; i < n; i++) {
        double A = xs[i] - e, g = ys[i] - t;
        r += A * A; o += A * g; a += g * g;
    }
    double i2 = 0.5 * js_atan2(2 * o, r - a);
    double g = -js_sin(i2), l = js_cos(i2);
    out[0] = g; out[1] = l; out[2] = g * e + l * t;
}
/* iA over int points */
static void line_fit_i(const int *xs, const int *ys, int n, double out[3]) {
    double e = 0, t = 0;
    for (int i = 0; i < n; i++) { e += xs[i]; t += ys[i]; }
    e /= n; t /= n;
    double r = 0, o = 0, a = 0;
    for (int i = 0; i < n; i++) {
        double A = xs[i] - e, g = ys[i] - t;
        r += A * A; o += A * g; a += g * g;
    }
    double i2 = 0.5 * js_atan2(2 * o, r - a);
    double g = -js_sin(i2), l = js_cos(i2);
    out[0] = g; out[1] = l; out[2] = g * e + l * t;
}

/* gA: line intersection; returns 0 ok, -1 parallel */
static int line_isect(const double A[3], const double B[3], double *x, double *y) {
    double t = A[0] * B[1] - A[1] * B[0];
    if (fabs(t) < 1e-6) return -1;
    *x = (A[2] * B[1] - A[1] * B[2]) / t;
    *y = (A[0] * B[2] - A[2] * B[0]) / t;
    return 0;
}

/* oA: separable morphology with clamped window. o=1 dilate(or), 0 erode(and). */
static void morph_u8(const uint8_t *A, int e, int t, int r, int o, uint8_t *out) {
    uint8_t *a = malloc((size_t)e * t);
    for (int i = 0; i < t; i++)
        for (int x = 0; x < e; x++) {
            int g = o ? 0 : 1;
            for (int d = -r; d <= r; d++) {
                int rr = (int)clampd(x + d, 0, e - 1);
                if (o) g |= A[i * e + rr]; else g &= A[i * e + rr];
            }
            a[i * e + x] = (uint8_t)g;
        }
    for (int i = 0; i < t; i++)
        for (int x = 0; x < e; x++) {
            int g = o ? 0 : 1;
            for (int d = -r; d <= r; d++) {
                int rr = (int)clampd(i + d, 0, t - 1);
                if (o) g |= a[rr * e + x]; else g &= a[rr * e + x];
            }
            out[i * e + x] = (uint8_t)g;
        }
    free(a);
}

/* aA: separable smooth (box mean, o=0) or sliding max (o=1), radius r, clamped window.
   Float32 in/out; sums in double; deque max exactly as JS. */
static void smooth_f32(const float *A, int e, int t, int r, int o, float *out) {
    float *a = malloc((size_t)e * t * sizeof(float));
    for (int i = 0; i < t; i++) {
        /* horizontal */
        double l = 0;
        int g = 0, tn = 0;
        int *qx = malloc((e + 2 * r + 2) * sizeof(int)); float *qv = malloc((e + 2 * r + 2) * sizeof(float));
        for (int h = -r; h < e + r; h++) {
            float n = A[i * e + (int)clampd(h, 0, e - 1)];
            if (o) {
                while (tn > g && qv[tn - 1] <= n) tn--;
                qx[tn] = h; qv[tn] = n; tn++;
                while (qx[g] < h - 2 * r) g++;
            } else {
                l += n;
                if (h > r) l -= A[i * e + (int)clampd(h - 2 * r - 1, 0, e - 1)];
            }
            if (h >= r) a[i * e + h - r] = o ? qv[g] : (float)(l / (2 * r + 1));
        }
        free(qx); free(qv);
    }
    for (int x = 0; x < e; x++) {
        /* vertical */
        double l = 0;
        int g = 0, tn = 0;
        int *qy = malloc((t + 2 * r + 2) * sizeof(int)); float *qv = malloc((t + 2 * r + 2) * sizeof(float));
        for (int n2 = -r; n2 < t + r; n2++) {
            float s = a[(int)clampd(n2, 0, t - 1) * e + x];
            if (o) {
                while (tn > g && qv[tn - 1] <= s) tn--;
                qy[tn] = n2; qv[tn] = s; tn++;
                while (qy[g] < n2 - 2 * r) g++;
            } else {
                l += s;
                if (n2 > r) l -= a[(int)clampd(n2 - 2 * r - 1, 0, t - 1) * e + x];
            }
            if (n2 >= r) out[(n2 - r) * e + x] = o ? qv[g] : (float)(l / (2 * r + 1));
        }
        free(qy); free(qv);
    }
    free(a);
}

/* lApq-local box: edge-aware mean, radius r; Float32 in/out, double sums */
static float *box_local(const float *a, int w, int h, int r) {
    size_t n = (size_t)w * h;
    float *t = malloc(n * sizeof(float)), *o = malloc(n * sizeof(float));
    for (int y = 0; y < h; y++)
        for (int x = 0; x < w; x++) {
            double s = 0; int c = 0;
            for (int d = -r; d <= r; d++) {
                int xx = x + d;
                if (xx >= 0 && xx < w) { s += a[y * w + xx]; c++; }
            }
            t[y * w + x] = (float)(s / c);
        }
    for (int y = 0; y < h; y++)
        for (int x = 0; x < w; x++) {
            double s = 0; int c = 0;
            for (int d = -r; d <= r; d++) {
                int yy = y + d;
                if (yy >= 0 && yy < h) { s += t[yy * w + x]; c++; }
            }
            o[y * w + x] = (float)(s / c);
        }
    free(t);
    return o;
}

/* candidate output list */
void cand_push(PrismCandList *l, const double q[4][2], int sz, int r0) {
    if (l->n == l->cap) { l->cap = l->cap ? l->cap * 2 : 32; l->v = realloc(l->v, l->cap * sizeof(PrismCand)); }
    memcpy(l->v[l->n].p, q, sizeof(double) * 8);
    l->v[l->n].sz = sz; l->v[l->n].r0 = r0;
    l->n++;
}
void cand_free(PrismCandList *l) { free(l->v); l->v = 0; l->n = l->cap = 0; }

/* ---- lApq: quad detection ---- */
int detect_lapq(const PrismFrame *f, PrismCandList *out) {
    int sc = (int)fmax(1, floor(fmax(f->w, f->h) / 360 + 0.5)); /* Math.round */
    int w = f->w / sc, h = f->h / sc;
    size_t n = (size_t)w * h;
    float *S = malloc(n * sizeof(float));
    for (int y = 0; y < h; y++)
        for (int x = 0; x < w; x++) {
            size_t i = ((size_t)(y * sc + (sc >> 1)) * f->w + x * sc + (sc >> 1)) * 3;
            float m = f->p[i];
            if (f->p[i + 1] < m) m = f->p[i + 1];
            if (f->p[i + 2] < m) m = f->p[i + 2];
            S[y * w + x] = (float)js_pow(m, 0.4545);
        }
    float *Sb = box_local(S, w, h, 2);
    free(S); S = Sb;
    /* Otsu */
    double hist[256] = {0};
    for (size_t i = 0; i < n; i++) {
        int b = (int)floor((double)S[i] * 255 + 0.5);
        if (b < 0) b = 0; if (b > 255) b = 255;
        hist[b]++;
    }
    double sum = 0;
    for (int i = 0; i < 256; i++) sum += i * hist[i];
    double wb = 0, sb = 0, bt = 0;
    int th0 = 128;
    for (int i = 0; i < 256; i++) {
        wb += hist[i];
        if (!wb) continue;
        double wf = n - wb;
        if (!wf) break;
        sb += i * hist[i];
        double mb = sb / wb, mf = (sum - sb) / wf, v = wb * wf * (mb - mf) * (mb - mf);
        if (v > bt) { bt = v; th0 = i; }
    }
    const double mg = 5.196;
    static const int dths[4] = {0, 14, 28, -14};
    for (int di = 0; di < 4; di++) {
        int th = th0 + dths[di];
        float *m = malloc(n * sizeof(float));
        for (size_t i = 0; i < n; i++) m[i] = (double)S[i] * 255 > th ? 1 : 0;
        float *mb2 = box_local(m, w, h, 2);
        free(m); m = mb2;
        float *m2 = malloc(n * sizeof(float));
        for (size_t i = 0; i < n; i++) m2[i] = (double)m[i] > 0.01 ? 1 : 0;
        float *m2b = box_local(m2, w, h, 2);
        free(m2); m2 = m2b;
        uint8_t *mk = malloc(n);
        for (size_t i = 0; i < n; i++) mk[i] = (double)m2[i] > 0.99 ? 1 : 0;
        free(m); free(m2);
        uint8_t *seen = calloc(n, 1);
        int *qu = malloc(n * sizeof(int));
        double bestA = 0;
        IPts bestHull = {0};
        for (size_t k = 0; k < n; k++) {
            if (!mk[k] || seen[k]) continue;
            int hd = 0, tl = 1;
            IPts bd = {0};
            qu[0] = (int)k; seen[k] = 1;
            while (hd < tl) {
                int p = qu[hd++], x = p % w, y = (p - x) / w;
                int ed = 0;
                int qs[4]; int nq = 0;
                qs[nq++] = x > 0 ? p - 1 : -1;
                qs[nq++] = x < w - 1 ? p + 1 : -1;
                qs[nq++] = y > 0 ? p - w : -1;
                qs[nq++] = y < h - 1 ? p + w : -1;
                for (int qi = 0; qi < 4; qi++) {
                    int q = qs[qi];
                    if (q < 0 || !mk[q]) { ed = 1; continue; }
                    if (!seen[q]) { seen[q] = 1; qu[tl++] = q; }
                }
                if (ed) ipush(&bd, x, y);
            }
            if (tl < 0.03 * (double)n || tl > 0.9 * (double)n) { ifree(&bd); continue; }
            /* sort bd by (x,y) - stable */
            for (int i = 1; i < bd.n; i++) {
                int kx = bd.x[i], ky = bd.y[i], j = i - 1;
                while (j >= 0 && (bd.x[j] > kx || (bd.x[j] == kx && bd.y[j] > ky))) { bd.x[j + 1] = bd.x[j]; bd.y[j + 1] = bd.y[j]; j--; }
                bd.x[j + 1] = kx; bd.y[j + 1] = ky;
            }
            /* hull */
            IPts hl = {0};
            {
                /* lower */
                IPts lo = {0}, up = {0};
                for (int i = 0; i < bd.n; i++) {
                    while (lo.n >= 2 && icr(lo.x[lo.n - 2], lo.y[lo.n - 2], lo.x[lo.n - 1], lo.y[lo.n - 1], bd.x[i], bd.y[i]) <= 0) lo.n--;
                    ipush(&lo, bd.x[i], bd.y[i]);
                }
                for (int i = bd.n - 1; i >= 0; i--) {
                    while (up.n >= 2 && icr(up.x[up.n - 2], up.y[up.n - 2], up.x[up.n - 1], up.y[up.n - 1], bd.x[i], bd.y[i]) <= 0) up.n--;
                    ipush(&up, bd.x[i], bd.y[i]);
                }
                lo.n--; up.n--;
                for (int i = 0; i < lo.n; i++) ipush(&hl, lo.x[i], lo.y[i]);
                for (int i = 0; i < up.n; i++) ipush(&hl, up.x[i], up.y[i]);
                ifree(&lo); ifree(&up);
            }
            if (hl.n < 4) { ifree(&hl); ifree(&bd); continue; }
            double ar = poly_area_i(hl.x, hl.y, hl.n);
            if (ar > bestA) {
                bestA = ar;
                ifree(&bestHull);
                bestHull = hl;
                /* keep bd of best? JS keeps bestBd but never uses it later */
            } else {
                ifree(&hl);
            }
            ifree(&bd);
        }
        free(seen); free(qu); free(mk);
        if (!bestHull.n) continue;
        /* polygon simplify to 4 (int arithmetic) */
        IPts po = {0};
        for (int i = 0; i < bestHull.n; i++) ipush(&po, bestHull.x[i], bestHull.y[i]);
        ifree(&bestHull);
        while (po.n > 4) {
            long long mn = (long long)1e18; int at = 0;
            for (int i = 0; i < po.n; i++) {
                int ai = (i + po.n - 1) % po.n, bi = (i + 1) % po.n;
                long long v = llabs(icr(po.x[ai], po.y[ai], po.x[bi], po.y[bi], po.x[i], po.y[i]));
                if (v < mn) { mn = v; at = i; }
            }
            memmove(po.x + at, po.x + at + 1, (po.n - at - 1) * sizeof(int));
            memmove(po.y + at, po.y + at + 1, (po.n - at - 1) * sizeof(int));
            po.n--;
        }
        long long sa = 0;
        for (int i = 0; i < 4; i++) {
            int j = (i + 1) % 4;
            sa += (long long)po.x[i] * po.y[j] - (long long)po.x[j] * po.y[i];
        }
        if (sa < 0) {
            for (int i = 0; i < 2; i++) { int tx = po.x[i], ty = po.y[i]; po.x[i] = po.x[3 - i]; po.y[i] = po.y[3 - i]; po.x[3 - i] = tx; po.y[3 - i] = ty; }
        }
        /* scale to full res */
        DPts P = {0};
        for (int i = 0; i < 4; i++) dpush(&P, (po.x[i] + 0.5) * sc, (po.y[i] + 0.5) * sc);
        ifree(&po);
        /* edge refinement */
        {
            double ln[4][4]; int lok[4];
            for (int i = 0; i < 4; i++) {
                double ax = P.x[i], ay = P.y[i], bx = P.x[(i + 1) % 4], by = P.y[(i + 1) % 4];
                double dx = bx - ax, dy = by - ay;
                double L = js_hypot2(dx, dy);
                double nx = dy / L, ny = -dx / L;
                DPts pts = {0};
                for (double t = 0.15; t <= 0.851; t += 0.035) {
                    double px = ax + t * dx, py = ay + t * dy;
                    double vi = 0, vo = 0; int ci = 0, co = 0, bad = 0;
                    for (double d = -3 * sc - 2; d <= -2 * sc; d += 1) {
                        double v = detect_gx(f, px + nx * d, py + ny * d);
                        if (v < 0) { bad = 1; break; }
                        vi += v; ci++;
                    }
                    if (!bad) for (double d = 2 * sc; d <= 3 * sc + 2; d += 1) {
                        double v = detect_gx(f, px + nx * d, py + ny * d);
                        if (v < 0) { bad = 1; break; }
                        vo += v; co++;
                    }
                    if (bad) continue;
                    vi /= ci; vo /= co;
                    if (vi - vo < 0.06) continue;
                    double mid = (vi + vo) / 2;
                    double prev = detect_gx(f, px - nx * 5 * sc, py - ny * 5 * sc), pd = -5 * sc;
                    if (prev < 0) continue;
                    double hit = 0; int have = 0;
                    for (double d = -5 * sc + 0.5; d <= 5 * sc; d += 0.5) {
                        double v = detect_gx(f, px + nx * d, py + ny * d);
                        if (v < 0) break;
                        if (prev >= mid && v < mid) { hit = pd + ((prev - mid) / (prev - v)) * (d - pd); have = 1; break; }
                        prev = v; pd = d;
                    }
                    if (have) dpush(&pts, px + nx * hit, py + ny * hit);
                }
                if (pts.n < 6) { lok[i] = 0; dfree(&pts); continue; }
                double fl[4] = {0, 0, 0, 0};
                for (int it = 0; it < 3; it++) {
                    double mx = 0, my = 0;
                    for (int p2 = 0; p2 < pts.n; p2++) { mx += pts.x[p2]; my += pts.y[p2]; }
                    mx /= pts.n; my /= pts.n;
                    double sxx = 0, sxy = 0, syy = 0;
                    for (int p2 = 0; p2 < pts.n; p2++) {
                        double u = pts.x[p2] - mx, v = pts.y[p2] - my;
                        sxx += u * u; sxy += u * v; syy += v * v;
                    }
                    double tt = 0.5 * js_atan2(2 * sxy, sxx - syy);
                    double cx = js_cos(tt), cy = js_sin(tt);
                    fl[0] = mx; fl[1] = my; fl[2] = cx; fl[3] = cy;
                    /* filter */
                    DPts kept = {0};
                    for (int p2 = 0; p2 < pts.n; p2++)
                        if (fabs((pts.x[p2] - mx) * cy - (pts.y[p2] - my) * cx) < 2) dpush(&kept, pts.x[p2], pts.y[p2]);
                    if (kept.n < 6 || kept.n == pts.n) { dfree(&kept); break; }
                    dfree(&pts); pts = kept;
                }
                memcpy(ln[i], fl, sizeof fl);
                lok[i] = 1;
                dfree(&pts);
            }
            /* new corners */
            double np[4][2];
            for (int i = 0; i < 4; i++) {
                int i1 = (i + 3) % 4, i2 = i;
                if (!lok[i1] || !lok[i2]) { np[i][0] = P.x[i]; np[i][1] = P.y[i]; continue; }
                double *l1 = ln[i1], *l2 = ln[i2];
                double det = l1[2] * l2[3] - l1[3] * l2[2];
                if (fabs(det) < 0.1) { np[i][0] = P.x[i]; np[i][1] = P.y[i]; continue; }
                double t = ((l2[0] - l1[0]) * l2[3] - (l2[1] - l1[1]) * l2[2]) / det;
                double x = l1[0] + t * l1[2], y = l1[1] + t * l1[3];
                if (js_hypot2(x - P.x[i], y - P.y[i]) < 14 * sc) { np[i][0] = x; np[i][1] = y; }
                else { np[i][0] = P.x[i]; np[i][1] = P.y[i]; }
            }
            for (int i = 0; i < 4; i++) { P.x[i] = np[i][0]; P.y[i] = np[i][1]; }
        }
        /* candidates for each size and rotation */
        for (int sz = 0; sz < 6; sz++) {
            const PrismLayout *l = layout_get(sz);
            double PW = l->W + 2 * mg, PH = l->H + 2 * mg;
            for (int r = 0; r < 4; r++) {
                double q[4][2];
                for (int i = 0; i < 4; i++) { q[i][0] = P.x[(i + r) % 4]; q[i][1] = P.y[(i + r) % 4]; }
                double src[4][2] = {{0, 0}, {PW, 0}, {PW, PH}, {0, PH}};
                PrismMap hh;
                if (homography(src, q, &hh) != 0) continue;
                double c[4][2];
                double cc[4][2] = {{mg, mg}, {l->W + mg, mg}, {l->W + mg, l->H + mg}, {mg, l->H + mg}};
                for (int i = 0; i < 4; i++) map_point(&hh, cc[i][0], cc[i][1], &c[i][0], &c[i][1]);
                cand_push(out, c, sz, 1);
            }
        }
        dfree(&P);
    }
    free(S);
    return 0;
}

/* gx used by lApq edge refinement: min-channel bilinear, pow 0.4545; -1 if out of bounds */
double detect_gx(const PrismFrame *f, double x, double y) {
    if (x < 0 || y < 0 || x > f->w - 1.001 || y > f->h - 1.001) return -1;
    int x0 = (int)x, y0 = (int)y;
    double tx = x - x0, ty = y - y0;
    size_t i = ((size_t)y0 * f->w + x0) * 3, j = i + (size_t)f->w * 3;
    double mni = f->p[i]; if (f->p[i + 1] < mni) mni = f->p[i + 1]; if (f->p[i + 2] < mni) mni = f->p[i + 2];
    double mni3 = f->p[i + 3]; if (f->p[i + 4] < mni3) mni3 = f->p[i + 4]; if (f->p[i + 5] < mni3) mni3 = f->p[i + 5];
    double mnj = f->p[j]; if (f->p[j + 1] < mnj) mnj = f->p[j + 1]; if (f->p[j + 2] < mnj) mnj = f->p[j + 2];
    double mnj3 = f->p[j + 3]; if (f->p[j + 4] < mnj3) mnj3 = f->p[j + 4]; if (f->p[j + 5] < mnj3) mnj3 = f->p[j + 5];
    double v = (mni * (1 - tx) + mni3 * tx) * (1 - ty) + (mnj * (1 - tx) + mnj3 * tx) * ty;
    if (v < 0) v = 0;
    return js_pow(v, 0.4545);
}

/* ---- lA: legacy boundary detect. Returns 0 ok, -1 "no code", -2 "no edges". ---- */
int detect_la(const PrismFrame *A, PrismCandList *out) {
    const double detectionWidth = 320, saturation = 0.25, darkness = 0.55;
    double e = fmin(1, detectionWidth / fmax(A->w, A->h));
    int r = (int)floor(A->w * e + 0.5), o = (int)floor(A->h * e + 0.5);
    size_t n = (size_t)r * o;
    float *a = malloc(n * sizeof(float)), *i8 = malloc(n * sizeof(float));
    static double QT[8194]; static int qt_init = 0;
    if (!qt_init) { for (int k = 0; k < 8194; k++) QT[k] = srgb_q(k / 8192.0); qt_init = 1; }
    {
        const float *P = A->p;
        int W3 = 3 * A->w;
        double XM = A->w - 1, YM = A->h - 1;
        for (int t = 0; t < o; t++) {
            double Y = t / e;
            for (int o2 = 0; o2 < r; o2++) {
                double X = o2 / e;
                double l, I;
                if (X < 0 || Y < 0 || X >= XM || Y >= YM) { l = 1; I = 1; }
                else {
                    int x0 = (int)floor(X), y0 = (int)floor(Y);
                    double fx = X - x0, fy = Y - y0;
                    size_t b = 3 * ((size_t)y0 * A->w + x0);
                    double c0 = (P[b] * (1 - fx) + P[b + 3] * fx) * (1 - fy) + (P[b + W3] * (1 - fx) + P[b + W3 + 3] * fx) * fy;
                    double c1 = (P[b + 1] * (1 - fx) + P[b + 4] * fx) * (1 - fy) + (P[b + W3 + 1] * (1 - fx) + P[b + W3 + 4] * fx) * fy;
                    double c2 = (P[b + 2] * (1 - fx) + P[b + 5] * fx) * (1 - fy) + (P[b + W3 + 2] * (1 - fx) + P[b + W3 + 5] * fx) * fy;
                    l = c0 > c1 ? (c0 > c2 ? c0 : c2) : c1 > c2 ? c1 : c2;
                    I = c0 < c1 ? (c0 < c2 ? c0 : c2) : c1 < c2 ? c1 : c2;
                    double ql;
                    if (!(l < 1)) ql = srgb_q(l);
                    else { double u = l * 8192; int k = (int)u; ql = QT[k] + (QT[k + 1] - QT[k]) * (u - k); }
                    if (I == l) I = ql;
                    else if (!(I < 1)) I = srgb_q(I);
                    else { double u = I * 8192; int k = (int)u; I = QT[k] + (QT[k + 1] - QT[k]) * (u - k); }
                    l = ql;
                }
                a[t * r + o2] = (float)l;
                i8[t * r + o2] = (float)(l ? (l - I) / l : 0);
            }
        }
    }
    float *g1 = malloc(n * sizeof(float));
    smooth_f32(a, r, o, 7, 1, g1);
    float *g = malloc(n * sizeof(float));
    smooth_f32(g1, r, o, 15, 0, g);
    free(g1);
    uint8_t *I = malloc(n);
    for (size_t i = 0; i < n; i++)
        I[i] = ((double)i8[i] > saturation && (double)a[i] > 0.15) || (double)a[i] < darkness * fmax((double)g[i], 0.4) ? 1 : 0;
    free(g);
    uint8_t *I2 = malloc(n);
    morph_u8(I, r, o, 2, 1, I2);
    uint8_t *I3 = malloc(n);
    morph_u8(I2, r, o, 2, 0, I3);
    free(I); free(I2); I = I3;
    /* components */
    uint8_t *h8 = calloc(n, 1);
    int *nq = malloc(n * sizeof(int));
    typedef struct { IPts hu; int tail; double ar; IPts boundary; int ord; } Comp;
    Comp *comps = malloc(64 * sizeof(Comp));
    int ncomp = 0, ccap = 64;
    for (size_t Ai = 0; Ai < n; Ai++) {
        if (!I[Ai] || h8[Ai]) continue;
        int e2 = 0, t2 = 1;
        IPts bd = {0};
        nq[0] = (int)Ai; h8[Ai] = 1;
        while (e2 < t2) {
            int A2 = nq[e2++], ix = A2 % r, gy = A2 / r, l2 = 0;
            int es[4];
            es[0] = ix > 0 ? A2 - 1 : -1;
            es[1] = ix < r - 1 ? A2 + 1 : -1;
            es[2] = gy > 0 ? A2 - r : -1;
            es[3] = gy < o - 1 ? A2 + r : -1;
            for (int q2 = 0; q2 < 4; q2++) {
                int e3 = es[q2];
                if (e3 < 0 || !I[e3]) l2 = 1;
                else if (!h8[e3]) { h8[e3] = 1; nq[t2++] = e3; }
            }
            if (l2) ipush(&bd, ix, gy);
        }
        if (t2 < 100) { ifree(&bd); continue; }
        isort_xy(&bd); /* tA(a) sorts a in place; boundary stays sorted */
        IPts hu = {0};
        hull_of(bd.x, bd.y, bd.n, &hu);
        if (hu.n == 0) { ifree(&hu); ifree(&bd); continue; }
        double ar = poly_area_i(hu.x, hu.y, hu.n);
        int mnx = hu.x[0], mxx = hu.x[0], mny = hu.y[0], mxy = hu.y[0];
        for (int i2 = 1; i2 < hu.n; i2++) {
            if (hu.x[i2] < mnx) mnx = hu.x[i2]; if (hu.x[i2] > mxx) mxx = hu.x[i2];
            if (hu.y[i2] < mny) mny = hu.y[i2]; if (hu.y[i2] > mxy) mxy = hu.y[i2];
        }
        double Q = (double)(mxx - mnx) / (double)(mxy - mny);
        if ((double)t2 / ar < 0.04 || Q < 0.4 || Q > 2.5) { ifree(&hu); ifree(&bd); continue; }
        if (ncomp == ccap) { ccap *= 2; comps = realloc(comps, ccap * sizeof(Comp)); }
        comps[ncomp].hu = hu; comps[ncomp].tail = t2; comps[ncomp].ar = ar; comps[ncomp].boundary = bd; comps[ncomp].ord = ncomp;
        ncomp++;
    }
    free(h8); free(nq); free(I);
    if (!ncomp) { free(a); free(i8); free(comps); return -1; }
    /* stable sort desc by ar */
    for (int i = 1; i < ncomp; i++) { Comp c = comps[i]; int j = i - 1; while (j >= 0 && comps[j].ar < c.ar) { comps[j + 1] = comps[j]; j--; } comps[j + 1] = c; }
    int found = 0;
    for (int ci = 0; ci < ncomp && ci < 3; ci++) {
        Comp *cp = &comps[ci];
        /* simplify: t = hull as double points */
        DPts t = {0};
        for (int i = 0; i < cp->hu.n; i++) dpush(&t, cp->hu.x[i], cp->hu.y[i]);
        while (t.n > 4) {
            double best = 1.0 / 0.0; int at = 0;
            for (int i = 0; i < t.n; i++) {
                int pi = (i + t.n - 1) % t.n, ni = (i + 1) % t.n;
                double v = fabs(dcr(t.x[pi], t.y[pi], t.x[i], t.y[i], t.x[ni], t.y[ni])) / js_hypot2(t.x[ni] - t.x[pi], t.y[ni] - t.y[pi]);
                if (v < best) { best = v; at = i; }
            }
            if (best > 0.7) break;
            memmove(t.x + at, t.x + at + 1, (t.n - at - 1) * sizeof(double));
            memmove(t.y + at, t.y + at + 1, (t.n - at - 1) * sizeof(double));
            t.n--;
        }
        /* edges: 4 longest */
        typedef struct { int i; double ax, ay, bx, by, len; } Edge;
        Edge *edges = malloc(t.n * sizeof(Edge));
        for (int i = 0; i < t.n; i++) {
            int ni = (i + 1) % t.n;
            edges[i].i = i; edges[i].ax = t.x[i]; edges[i].ay = t.y[i];
            edges[i].bx = t.x[ni]; edges[i].by = t.y[ni];
            edges[i].len = js_hypot2(t.x[i] - t.x[ni], t.y[i] - t.y[ni]);
        }
        /* sort desc len (stable), take 4, sort asc i (stable) */
        for (int i = 1; i < t.n; i++) { Edge c = edges[i]; int j = i - 1; while (j >= 0 && edges[j].len < c.len) { edges[j + 1] = edges[j]; j--; } edges[j + 1] = c; }
        Edge four[4];
        for (int i = 0; i < 4; i++) four[i] = edges[i];
        for (int i = 1; i < 4; i++) { Edge c = four[i]; int j = i - 1; while (j >= 0 && four[j].i > c.i) { four[j + 1] = four[j]; j--; } four[j + 1] = c; }
        free(edges);
        double ls[4][3];
        int ok = 1;
        for (int i = 0; i < 4; i++) {
            double dx = four[i].bx - four[i].ax, dy = four[i].by - four[i].ay;
            double l = js_hypot2(dx, dy);
            /* boundary filter |eA|/l < 2 */
            double *fx = malloc(cp->boundary.n * sizeof(double)), *fy = malloc(cp->boundary.n * sizeof(double));
            int fn = 0;
            for (int b = 0; b < cp->boundary.n; b++)
                if (fabs(dcr(four[i].ax, four[i].ay, four[i].bx, four[i].by, cp->boundary.x[b], cp->boundary.y[b])) / l < 2) {
                    fx[fn] = cp->boundary.x[b]; fy[fn] = cp->boundary.y[b]; fn++;
                }
            if (fn >= 2) line_fit(fx, fy, fn, ls[i]);
            else { double ex[2] = {four[i].ax, four[i].bx}, ey[2] = {four[i].ay, four[i].by}; line_fit(ex, ey, 2, ls[i]); }
            free(fx); free(fy);
        }
        /* corners */
        double quad[4][2];
        for (int i = 0; i < 4; i++) {
            if (line_isect(ls[(i + 3) % 4], ls[i], &quad[i][0], &quad[i][1]) != 0) { ok = 0; break; }
            quad[i][0] = (quad[i][0] + 0.5) / e;
            quad[i][1] = (quad[i][1] + 0.5) / e;
        }
        if (ok) { cand_push(out, quad, -1, 0); found++; }
        dfree(&t);
    }
    for (int i = 0; i < ncomp; i++) { ifree(&comps[i].hu); ifree(&comps[i].boundary); }
    free(comps); free(a); free(i8);
    if (!found) return -2;
    return 0;
}

/* lAp: lApq candidates + lA candidates (errors swallowed as in JS) */
int detect_lap(const PrismFrame *f, PrismCandList *out, char *err, size_t errlen) {
    int na = out->n;
    detect_lapq(f, out); /* lApq never throws in JS except OOM */
    int ra = out->n - na;
    int rb = detect_la(f, out);
    if (rb != 0 && ra == 0) {
        if (err) snprintf(err, errlen, "%s", rb == -1 ? "No code found. Use a plain background with a wide white margin." : "Could not fit four edges");
        return rb;
    }
    return 0;
}
