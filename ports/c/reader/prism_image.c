#include "prism_reader.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

/* budget hook: r721 throws past PrismFastDeadline; no-op during parity work */
static void budget(void) {}

/* sRGB linearize table (N), float32 storage like the JS Float32Array */
static float LIN[256];
static int lin_ready = 0;
#include "prism_jsmath.h"
static double lin_s(double A) { return A <= 0.04045 ? A / 12.92 : js_pow((A + 0.055) / 1.055, 2.4); }
double srgb_q(double A) { return A <= 0.0031308 ? 12.92 * A : 1.055 * js_pow(A, 1 / 2.4) - 0.055; }
double prism_lin_s(double A) { return lin_s(A); }

static void lin_init(void) {
    if (lin_ready) return;
    for (int i = 0; i < 256; i++) LIN[i] = (float)lin_s(i / 255.0);
    lin_ready = 1;
}

/* 7-point stencil: center + 6 hex at 0.45, same expression order as JS */
static double STEN[7][2] = {{0, 0}};
static int sten_ready = 0;
static void sten_init(void) {
    /* exact V8/fdlibm doubles of 0.45*cos(e*M_PI/3), 0.45*sin(e*M_PI/3) (verified vs oracle) */
    static const uint64_t bits[6][2] = {
        {0x3fdccccccccccccdULL, 0x0000000000000000ULL},
        {0x3fcccccccccccccfULL, 0x3fd8f1083782ab66ULL},
        {0xbfccccccccccccc9ULL, 0x3fd8f1083782ab67ULL},
        {0xbfdccccccccccccdULL, 0x3c8fc4ab28be3f40ULL},
        {0xbfccccccccccccd4ULL, 0xbfd8f1083782ab65ULL},
        {0x3fcccccccccccccfULL, 0xbfd8f1083782ab66ULL},
    };
    if (sten_ready) return;
    memcpy(STEN + 1, bits, sizeof(bits));
    sten_ready = 1;
}


PrismFrame *frame_create(int w, int h, const uint8_t *rgba) {
    lin_init(); sten_init();
    PrismFrame *f = malloc(sizeof(PrismFrame));
    f->w = w; f->h = h; f->image = rgba;
    f->p = malloc((size_t)w * h * 3 * sizeof(float));
    size_t e = 0;
    for (size_t A = 0; A < (size_t)w * h * 4; A += 4) {
        f->p[e++] = LIN[rgba[A]];
        f->p[e++] = LIN[rgba[A + 1]];
        f->p[e++] = LIN[rgba[A + 2]];
    }
    return f;
}
void lin_dump(float out[256]) { lin_init(); memcpy(out, LIN, sizeof(LIN)); }
void frame_free(PrismFrame *f) { if (f) { free(f->p); free(f); } }
void stencil_get(double out[7][2]) { sten_init(); memcpy(out, STEN, sizeof(STEN)); }

void frame_sample(const PrismFrame *A, double t, double r, double out[3]) {
    budget();
    if (t < 0 || r < 0 || t >= A->w - 1 || r >= A->h - 1) { out[0] = out[1] = out[2] = 1; return; }
    int o = (int)floor(t), a = (int)floor(r);
    double i = t - o, g = r - a;
    size_t l = 3 * ((size_t)a * A->w + o);
    const float *p = A->p;
    out[0] = (p[l + 0] * (1 - i) + p[l + 3] * i) * (1 - g) + (p[l + 3 * A->w + 0] * (1 - i) + p[l + 3 * A->w + 3] * i) * g;
    out[1] = (p[l + 1] * (1 - i) + p[l + 4] * i) * (1 - g) + (p[l + 3 * A->w + 1] * (1 - i) + p[l + 3 * A->w + 4] * i) * g;
    out[2] = (p[l + 2] * (1 - i) + p[l + 5] * i) * (1 - g) + (p[l + 3 * A->w + 2] * (1 - i) + p[l + 3 * A->w + 5] * i) * g;
}

static int cmp_d(const void *a, const void *b) { double x = *(const double *)a, y = *(const double *)b; return (x > y) - (x < y); }
static double median_n(double *A, int n) { qsort(A, n, sizeof(double), cmp_d); return A[n >> 1]; }
/* O(): NaN check on first 7 then insertion sort median */
static double median_O(double *A, int n) {
    int nan = 0;
    for (int i = 0; i < 7 && i < n; i++) if (A[i] != A[i]) { nan = 1; break; }
    if (nan) return median_n(A, n);
    for (int e = 1; e < n; e++) {
        double t = A[e];
        int r = e - 1;
        for (; r >= 0 && A[r] > t;) { A[r + 1] = A[r]; r--; }
        A[r + 1] = t;
    }
    return A[n >> 1];
}

void map_point(const PrismMap *A, double t, double r, double *ox, double *oy) {
    budget();
    if (A->has_warp) {
        double i = (2 * t) / A->warpW - 1, g = (2 * r) / A->warpH - 1;
        const double *a = A->warpp;
        t += (1 - i * i) * (a[0] + a[1] * g) + a[2] * (1 - g * g) + a[6] * i * (1 - i * i) + a[8] * i * (1 - g * g);
        r += (1 - g * g) * (a[3] + a[4] * i) + a[5] * (1 - i * i) + a[7] * g * (1 - i * i) + a[9] * g * (1 - g * g);
    }
    double o = A->h[6] * t + A->h[7] * r + 1;
    *ox = (A->h[0] * t + A->h[1] * r + A->h[2]) / o;
    *oy = (A->h[3] * t + A->h[4] * r + A->h[5]) / o;
}

/* W(): Gauss-Jordan with partial pivot; returns 0 ok */
int prism_solve_n(int n, double *A /* n rows of n */, double *e, double *out) {
    double *r = malloc((size_t)n * (n + 1) * sizeof(double));
    for (int i = 0; i < n; i++) { memcpy(r + i * (n + 1), A + i * n, n * sizeof(double)); r[i * (n + 1) + n] = e[i]; }
    for (int A2 = 0; A2 < n; A2++) {
        int e2 = A2;
        for (int o = A2 + 1; o < n; o++) if (fabs(r[o * (n + 1) + A2]) > fabs(r[e2 * (n + 1) + A2])) e2 = o;
        if (fabs(r[e2 * (n + 1) + A2]) < 1e-10) { free(r); return -1; }
        if (e2 != A2) for (int k = 0; k <= n; k++) { double tmp = r[A2 * (n + 1) + k]; r[A2 * (n + 1) + k] = r[e2 * (n + 1) + k]; r[e2 * (n + 1) + k] = tmp; }
        double o = r[A2 * (n + 1) + A2];
        for (int e3 = A2; e3 <= n; e3++) r[A2 * (n + 1) + e3] /= o;
        for (int e3 = 0; e3 < n; e3++)
            if (e3 != A2) {
                o = r[e3 * (n + 1) + A2];
                for (int a = A2; a <= n; a++) r[e3 * (n + 1) + a] -= o * r[A2 * (n + 1) + a];
            }
    }
    for (int i = 0; i < n; i++) out[i] = r[i * (n + 1) + n];
    free(r);
    return 0;
}

int homography(const double A[4][2], const double e[4][2], PrismMap *out) {
    double t[8 * 8], r[8];
    for (int o = 0; o < 4; o++) {
        double a = A[o][0], i = A[o][1], g = e[o][0], l = e[o][1];
        double row0[8] = {a, i, 1, 0, 0, 0, -g * a, -g * i};
        double row1[8] = {0, 0, 0, a, i, 1, -l * a, -l * i};
        memcpy(t + o * 16, row0, sizeof(row0));
        memcpy(t + o * 16 + 8, row1, sizeof(row1));
        r[o * 2] = g; r[o * 2 + 1] = l;
    }
    memset(out, 0, sizeof(*out));
    return prism_solve_n(8, t, r, out->h);
}

void corners_of(const PrismLayout *l, double out[4][2]) {
    out[0][0] = 0; out[0][1] = 0;
    out[1][0] = l->W; out[1][1] = 0;
    out[2][0] = l->W; out[2][1] = l->H;
    out[3][0] = 0; out[3][1] = l->H;
}

int known_symbol(const PrismCell *A, int e) {
    if (e) return (A->role == ROLE_RING || fmod(A->pi + A->pj, 2.0) == 0.0) ? 0 : 8;
    return A->symbol;
}

/* palette: 9 hex colors, linear + Lab */
static double PAL[9][3], LAB[9][3];
const double (*PRISM_LAB)[3] = (const double (*)[3])LAB;
static const char *HEX[9] = {"#1B1B1B", "#2E5BFF", "#00B8D9", "#2DB35A", "#F5C518", "#F77F00", "#D7263D", "#B5179E", "#FFFFFF"};
/* V8 12.4 base::ieee754::cbrt (msun-style, P0-P4 polynomial) - bit-exact vs the Node oracle (300k-value sweep, 0 diffs) */
#include <stdint.h>
#include <string.h>


void lab_of(const double A[3], double out[3]) {
    double e = (0.4124564 * A[0] + 0.3575761 * A[1] + 0.1804375 * A[2]) / 0.95047;
    double t = 0.2126729 * A[0] + 0.7151522 * A[1] + 0.0721750 * A[2];
    double r = (0.0193339 * A[0] + 0.1191920 * A[1] + 0.9503041 * A[2]) / 1.08883;
    double fo;
    e = e > 0.008856 ? js_cbrt(e) : 7.787 * e + 16.0 / 116;
    fo = t > 0.008856 ? js_cbrt(t) : 7.787 * t + 16.0 / 116;
    r = r > 0.008856 ? js_cbrt(r) : 7.787 * r + 16.0 / 116;
    out[0] = 116 * fo - 16;
    out[1] = 500 * (e - fo);
    out[2] = 200 * (fo - r);
}
double lab_dist2(const double A[3], const double e[3]) {
    return (A[0] - e[0]) * (A[0] - e[0]) + (A[1] - e[1]) * (A[1] - e[1]) + (A[2] - e[2]) * (A[2] - e[2]);
}
static int pal_ready = 0;
void pal_init(void) {
    if (pal_ready) return;
    lin_init();
    for (int i = 0; i < 9; i++) {
        for (int c = 0; c < 3; c++) {
            int v;
            sscanf(HEX[i] + 1 + 2 * c, "%2x", &v);
            PAL[i][c] = lin_s(v / 255.0);
        }
        lab_of(PAL[i], LAB[i]);
    }
    pal_ready = 1;
}

void pal_dump(double pal[9][3], double lab[9][3]) { pal_init(); memcpy(pal, PAL, sizeof(PAL)); memcpy(lab, LAB, sizeof(LAB)); }
int nearest_sym(const double A[3], int e, double *d) {
    pal_init();
    double t[3];
    lab_of(A, t);
    int r = -1;
    double o = 1.0 / 0.0;
    for (int A2 = 0; A2 < 9; A2++) {
        if (e && 0 != A2 && 8 != A2) continue;
        double a = lab_dist2(t, PRISM_LAB[A2]);
        if (a < o) { o = a; r = A2; }
    }
    if (d) *d = sqrt(o);
    return r;
}

void sample_cell_ex(const PrismFrame *A, const PrismMap *e, const PrismCell *t, const double r[3], double mdx, double mdy, int a, double out[3]) {
    sten_init();
    if (a) {
        double x, y;
        map_point(e, t->x + STEN[0][0], t->y + STEN[0][1], &x, &y);
        double s[3];
        frame_sample(A, x + mdx, y + mdy, s);
        out[0] = s[0] / r[0]; out[1] = s[1] / r[1]; out[2] = s[2] / r[2];
        return;
    }
    double g[3][7];
    for (int o = 0; o < 7; o++) {
        double x, y, l[3];
        map_point(e, t->x + STEN[o][0], t->y + STEN[o][1], &x, &y);
        frame_sample(A, x + mdx, y + mdy, l);
        for (int c = 0; c < 3; c++) g[c][o] = l[c] / r[c];
    }
    for (int c = 0; c < 3; c++) out[c] = median_O(g[c], 7);
}

void sample_cell(const PrismFrame *A, const PrismMap *e, const PrismCell *t, const double r[3], int a, double out[3]) {
    sample_cell_ex(A, e, t, r, 0, 0, a, out);
}

void white_balance(const PrismFrame *A, const PrismMap *e, const PrismLayout *t, double out[3]) {
    double *r[3];
    int cap = 96, n[3] = {0, 0, 0};
    for (int c = 0; c < 3; c++) r[c] = malloc(cap * sizeof(double));
    for (int o = 0; o < 24; o++) {
        double a = (o + 0.5) / 24.0;
        double pts[4][2] = {{a * t->W, -2.5}, {a * t->W, t->H + 2.5}, {-2.5, a * t->H}, {t->W + 2.5, a * t->H}};
        for (int q = 0; q < 4; q++) {
            double x, y, s[3];
            map_point(e, pts[q][0], pts[q][1], &x, &y);
            if (x < 0 || y < 0 || x >= A->w - 1 || y >= A->h - 1) continue;
            frame_sample(A, x, y, s);
            for (int c = 0; c < 3; c++) r[c][n[c]++] = s[c];
        }
    }
    for (int c = 0; c < 3; c++) {
        double m = n[c] ? median_n(r[c], n[c]) : 1.0;
        out[c] = m > 0.08 ? m : 0.08;
        free(r[c]);
    }
}

void hypothesis_score(const PrismFrame *A, const PrismMap *t, const PrismLayout *r, int o, const double *a, int i, double *cost, double *score) {
    pal_init();
    double g = 0;
    int I = 0, l = 0;
    int h = r->n_known / ((i && !o) ? 60 : 120);
    if (h < 1) h = 1;
    for (int e = 0; e < r->n_known; e += h) {
        const PrismCell *hc = r->known[e];
        if (o && hc->role == ROLE_RING) continue;
        double n[3];
        sample_cell(A, t, hc, a, i, n);
        int s = known_symbol(hc, o);
        double un[3], Q;
        lab_of(n, un);
        Q = sqrt(lab_dist2(un, PRISM_LAB[s]));
        double d;
        int C = nearest_sym(n, o, &d);
        g += Q / 30 < 1 ? Q / 30 : 1;
        I += C == s ? 1 : 0;
        l++;
    }
    *cost = g / l;
    *score = (double)I / l;
}

double refine_quad(const PrismFrame *A, PrismMap *e, const PrismLayout *t, int r, double o[4][2], const double *a, int *err) {
    double i[4][2];
    memcpy(i, o, sizeof(i));
    double g = hypot(i[1][0] - i[0][0], i[1][1] - i[0][1]) / t->W;
    double I = 0.5 * g;
    double h, sc, src[4][2];
    hypothesis_score(A, e, t, r, a, 0, &h, &sc);
    corners_of(t, src);
    for (; I > g * 0.03; I *= 0.5) {
        for (int round = 0; round < 2; round++) {
            int changed = 0;
            for (int g2 = 0; g2 < 4; g2++)
                for (int l = 0; l < 2; l++) {
                    double n = i[g2][l], s = n;
                    for (int Cs = 0; Cs < 2; Cs++) {
                        double C = Cs ? 1.0 : -1.0;
                        i[g2][l] = n + C * I;
                        PrismMap Q;
                        if (homography(src, (const double (*)[2])i, &Q)) { *err = 1; return h; }
                        double E, sc2;
                        hypothesis_score(A, &Q, t, r, a, 0, &E, &sc2);
                        if (E < h) { h = E; s = i[g2][l]; *e = Q; changed = 1; }
                    }
                    i[g2][l] = s;
                }
            if (!changed) break;
        }
    }
    memcpy(o, i, sizeof(i));
    *err = 0;
    return h;
}
