/* prism_classify.c - exact port of r721 worker classify layer:
 * sA (kdtree), X (mesh eval), QA (buildMesh), CA (calibrate), BA (llr),
 * fA (header), cA, uA (classify incl. Veil and DD branches).
 * Mirror of worker globals via prism_flag_* . Compile with -ffp-contract=off. */
#include "prism_reader.h"
#include "prism_jsmath.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

int prism_flag_calmed = 0, prism_flag_dd = 0, prism_flag_veil = 0, prism_flag_mix = 0, prism_flag_pq = 0;
int prism_flag_direct = 0;
double prism_page_cap_s = 0;
int prism_cap_stopped = 0;

static const char *ERR_SING = "geometry:Singular geometry";

/* ---- n(): sort ascending in place, return A[n>>1] ---- */
static int cmp_d_(const void *pa, const void *pb) {
    double a = *(const double *)pa, b = *(const double *)pb;
    return (a > b) - (a < b);
}
static double median_js(double *A, int n) { qsort(A, n, sizeof(double), cmp_d_); return A[n >> 1]; }

/* ---- clamp I(A, e=0, t=1) ---- */
static double clamp01(double A) { return fmax(0, fmin(1, A)); }

/* ---- sA(): kdtree over (x,y) arrays ---- */
typedef struct KdNode { int id, axis; struct KdNode *left, *right; } KdNode;
typedef struct { const double *xs, *ys; int n; KdNode *nodes; KdNode *root; } KdTree;

static const double *kd_xs_, *kd_ys_;
static int cmp_kd_(const void *pa, const void *pb) {
    int a = *(const int *)pa, b = *(const int *)pb;
    /* comparator filled in per-axis via kd_axis_ */
    extern int kd_axis_;
    double d = (kd_axis_ ? kd_ys_[a] - kd_ys_[b] : kd_xs_[a] - kd_xs_[b]);
    if (d) return d < 0 ? -1 : 1;
    return a - b;
}
int kd_axis_;
static KdNode *kd_build_rec(KdNode *pool, int *pn, int *ids, int n, int axis) {
    if (!n) return NULL;
    kd_axis_ = axis;
    qsort(ids, n, sizeof(int), cmp_kd_);
    int a = n >> 1;
    KdNode *nd = &pool[(*pn)++];
    nd->id = ids[a]; nd->axis = axis;
    nd->left = kd_build_rec(pool, pn, ids, a, 1 - axis);
    nd->right = kd_build_rec(pool, pn, ids + a + 1, n - a - 1, 1 - axis);
    return nd;
}
static void kd_build(KdTree *t, const double *xs, const double *ys, int n) {
    t->xs = xs; t->ys = ys; t->n = n;
    kd_xs_ = xs; kd_ys_ = ys;
    t->nodes = malloc((size_t)(n ? n : 1) * sizeof(KdNode));
    int *ids = malloc((size_t)(n ? n : 1) * sizeof(int));
    for (int i = 0; i < n; i++) ids[i] = i;
    int pn = 0;
    t->root = kd_build_rec(t->nodes, &pn, ids, n, 0);
    free(ids);
}
static void kd_free(KdTree *t) { free(t->nodes); t->nodes = 0; t->root = 0; }

typedef struct { int id; double d; } KdHit;
static void kd_query_rec(const KdTree *t, const KdNode *l, double r, double o, int a, int excl, KdHit *g, int *gn) {
    if (!l) return;
    double hx = t->xs[l->id], hy = t->ys[l->id];
    double n2 = hx - r, s = hy - o, C = n2 * n2 + s * s;
    if (l->id != excl) {
        int A2 = 0;
        for (; A2 < *gn && (g[A2].d < C || (g[A2].d == C && g[A2].id < l->id)); A2++);
        if (A2 < a) {
            int newn = *gn + 1; if (newn > a) newn = a;
            for (int k = newn - 1; k > A2; k--) g[k] = g[k - 1];
            g[A2].id = l->id; g[A2].d = C;
            *gn = newn;
        }
    }
    double Q = l->axis ? o - hy : r - hx;
    const KdNode *E = Q < 0 ? l->left : l->right, *B = Q < 0 ? l->right : l->left;
    kd_query_rec(t, E, r, o, a, excl, g, gn);
    if (*gn < a || Q * Q <= g[*gn - 1].d) kd_query_rec(t, B, r, o, a, excl, g, gn);
}
/* returns up to a hits sorted by (d,id), JS sA.query() order */
static int kd_query(const KdTree *t, double x, double y, int a, int excl, KdHit *g) {
    int gn = 0;
    kd_query_rec(t, t->root, x, y, a, excl, g, &gn);
    return gn;
}

/* ---- mesh (X + QA) ---- */
typedef struct PrismMesh PrismMeshT; /* defined in prism_reader.h */

void mesh_eval(const PrismMesh *m, double x, double y, double out[2]) {
    if (!m || !m->n) { out[0] = 0; out[1] = 0; return; }
    KdHit g[4];
    int gn = kd_query((const KdTree *)m->tree, x, y, 4, -1, g);
    double a = 0, i2 = 0, s = 0;
    for (int k = 0; k < gn; k++) {
        double e = 1 / (g[k].d + 0.05);
        a += m->pts[g[k].id].dx * e; i2 += m->pts[g[k].id].dy * e; s += e;
    }
    out[0] = a / s; out[1] = i2 / s;
}

void mesh_free(PrismMesh *m) {
    if (!m) return;
    free(m->pts);
    if (m->tree_ok) { KdTree *tr = (KdTree *)m->tree; free((void *)tr->xs); free((void *)tr->ys); kd_free(tr); free(tr); }
    free(m);
}

/* EA(): edge vector of the map at (e,t) in direction (r,o) */
static void edge_vec(const PrismMap *A, double e, double t, double r, double o, double out[2]) {
    double ax, ay, bx, by;
    map_point(A, e, t, &ax, &ay);
    map_point(A, e + r, t + o, &bx, &by);
    out[0] = bx - ax; out[1] = by - ay;
}

/* QA(A=frame, e=map, t=layout, r=mode, o=white, a=prev mesh); dense: 0.8*g gate + all known cells */
static PrismMesh *qa_build(const PrismFrame *A, const PrismMap *e, const PrismLayout *t, int r, const double o[3], const PrismMesh *a, int dense) {
    double lab[9][3], pal[9][3];
    pal_dump(pal, lab);
    double ev[2];
    edge_vec(e, t->W / 2, t->H / 2, 1, 0, ev);
    double g = js_hypot2(ev[0], ev[1]);
    PrismMesh *m = calloc(1, sizeof(PrismMesh));
    m->cap = t->n_known; m->pts = malloc((size_t)t->n_known * sizeof(PrismMeshPt));
    for (int ci = 0; ci < t->n_known; ci++) {
        const PrismCell *tc = t->known[ci];
        if (!dense && tc->role != ROLE_PILOT) continue;
        double i2[2], I2[2] = {0, 0};
        map_point(e, tc->x, tc->y, &i2[0], &i2[1]);
        if (a) mesh_eval(a, tc->x, tc->y, I2);
        double h = 1.0 / 0.0;
        double ndx = 0, ndy = 0;
        int s = known_symbol(tc, r);
        for (int e2 = -2; e2 <= 2; e2++)
            for (int r2 = -2; r2 <= 2; r2++) {
                double a2 = I2[0] + 0.3 * r2 * g, l2 = I2[1] + 0.3 * e2 * g;
                double C[3], U2[3];
                frame_sample(A, i2[0] + a2, i2[1] + l2, C);
                C[0] /= o[0]; C[1] /= o[1]; C[2] /= o[2];
                lab_of(C, U2);
                double Q = lab_dist2(U2, lab[s]);
                double E = (0.2 * (a2 * a2 + l2 * l2)) / (g * g);
                if (Q + E < h) { h = Q + E; ndx = a2; ndy = l2; }
            }
        m->pts[m->n].x = tc->x; m->pts[m->n].y = tc->y;
        m->pts[m->n].dx = ndx; m->pts[m->n].dy = ndy;
        m->n++;
    }
    /* outlier rejection: 8-NN median displacement, gate (dense? 0.8 : 0.3)*g */
    if (m->n) {
        double *xs = malloc((size_t)m->n * sizeof(double)), *ys = malloc((size_t)m->n * sizeof(double));
        for (int i = 0; i < m->n; i++) { xs[i] = m->pts[i].x; ys[i] = m->pts[i].y; }
        KdTree tr; kd_build(&tr, xs, ys, m->n);
        double gate = (dense ? 0.8 : 0.3) * g;
        char *keepf = malloc((size_t)m->n);
        for (int i = 0; i < m->n; i++) {
            KdHit hits[8];
            int hn = kd_query(&tr, m->pts[i].x, m->pts[i].y, 8, i, hits);
            int keep = 1;
            double mx = 0, my = 0;
            if (hn) {
                double *dxs = malloc((size_t)hn * sizeof(double)), *dys = malloc((size_t)hn * sizeof(double));
                for (int k = 0; k < hn; k++) { dxs[k] = m->pts[hits[k].id].dx; dys[k] = m->pts[hits[k].id].dy; }
                mx = median_js(dxs, hn); my = median_js(dys, hn);
                free(dxs); free(dys);
                keep = js_hypot2(m->pts[i].dx - mx, m->pts[i].dy - my) <= gate;
            }
            keepf[i] = (char)keep;
        }
        int w = 0;
        for (int i = 0; i < m->n; i++) if (keepf[i]) m->pts[w++] = m->pts[i];
        free(keepf);
        m->n = w;
        kd_free(&tr); free(xs); free(ys);
    }
    /* build the persistent tree for mesh_eval */
    {
        double *xs = malloc((size_t)(m->n ? m->n : 1) * sizeof(double)), *ys = malloc((size_t)(m->n ? m->n : 1) * sizeof(double));
        for (int i = 0; i < m->n; i++) { xs[i] = m->pts[i].x; ys[i] = m->pts[i].y; }
        KdTree *tr = malloc(sizeof(KdTree));
        kd_build(tr, xs, ys, m->n);
        m->tree = tr;
        m->tree_ok = 1;
    }
    return m;
}
PrismMesh *qa_build_mesh(const PrismFrame *A, const PrismMap *e, const PrismLayout *t, int r, const double o[3], const PrismMesh *a) { return qa_build(A, e, t, r, o, a, 0); }
PrismMesh *qa_build_dense_mesh(const PrismFrame *A, const PrismMap *e, const PrismLayout *t, int r, const double o[3], const PrismMesh *a) { return qa_build(A, e, t, r, o, a, 1); }

/* ---- CA(): calibrate ---- */
static void calib_tree_build(PrismCalib *cb) {
    double *xs = malloc((size_t)(cb->n_refs ? cb->n_refs : 1) * sizeof(double));
    double *ys = malloc((size_t)(cb->n_refs ? cb->n_refs : 1) * sizeof(double));
    for (int i = 0; i < cb->n_refs; i++) { xs[i] = cb->refs[i].c->x; ys[i] = cb->refs[i].c->y; }
    KdTree *tr = malloc(sizeof(KdTree));
    kd_build(tr, xs, ys, cb->n_refs);
    cb->tree = tr;
}

int prism_calibrate(const PrismFrame *A, const PrismMap *e, const PrismLayout *t, int r, const double o[3], const PrismMesh *a, PrismCalib *out, const char **err) {
    double pal[9][3], lab[9][3];
    pal_dump(pal, lab);
    memset(out, 0, sizeof(*out));
    /* refs: known cells, keep if symbol 8 or not all channels > glareThreshold */
    out->refs = malloc((size_t)(t->n_known ? t->n_known : 1) * sizeof(PrismRef));
    for (int ci = 0; ci < t->n_known; ci++) {
        const PrismCell *tc = t->known[ci];
        int s = known_symbol(tc, r);
        double mdx = 0, mdy = 0, smp[3];
        if (a) { double mv[2]; mesh_eval(a, tc->x, tc->y, mv); mdx = mv[0]; mdy = mv[1]; }
        sample_cell_ex(A, e, tc, o, mdx, mdy, 0, smp);
        if (!(8 == s || !(smp[0] > 0.9 && smp[1] > 0.9 && smp[2] > 0.9))) continue;
        PrismRef *rf = &out->refs[out->n_refs];
        rf->c = tc;
        rf->o[0] = smp[0]; rf->o[1] = smp[1]; rf->o[2] = smp[2];
        rf->E[0] = pal[s][0]; rf->E[1] = pal[s][1]; rf->E[2] = pal[s][2];
        out->n_refs++;
    }
    /* normal equations */
    double g[4][4] = {{0}}, h[3][4] = {{0}};
    for (int ri = 0; ri < out->n_refs; ri++) {
        double e2[4] = {out->refs[ri].o[0], out->refs[ri].o[1], out->refs[ri].o[2], 1};
        for (int t2 = 0; t2 < 4; t2++) {
            for (int A2 = 0; A2 < 4; A2++) g[t2][A2] += e2[t2] * e2[A2];
            for (int r2 = 0; r2 < 3; r2++) h[r2][t2] += e2[t2] * out->refs[ri].E[r2];
        }
    }
    for (int A2 = 0; A2 < 4; A2++) g[A2][A2] += 0.001;
    for (int c = 0; c < 3; c++) {
        double gflat[16];
        for (int i2 = 0; i2 < 4; i2++) for (int j = 0; j < 4; j++) gflat[i2 * 4 + j] = g[i2][j];
        if (prism_solve_n(4, gflat, h[c], out->M[c]) != 0) { *err = ERR_SING; return -1; }
    }
    /* residuals */
    for (int ri = 0; ri < out->n_refs; ri++) {
        double *o2 = out->refs[ri].o, *E2 = out->refs[ri].E;
        for (int c = 0; c < 3; c++) {
            double v = out->M[c][0] * o2[0] + out->M[c][1] * o2[1] + out->M[c][2] * o2[2] + out->M[c][3];
            out->refs[ri].res[c] = E2[c] - v;
        }
    }
    calib_tree_build(out);
    /* sigma from pilot residuals */
    double *B = malloc((size_t)(out->n_refs ? out->n_refs : 1) * sizeof(double));
    int nb = 0;
    for (int ri = 0; ri < out->n_refs; ri++) {
        if (out->refs[ri].c->role != ROLE_PILOT) continue;
        double cor[3], u1[3], u2[3];
        calib_correction(out, out->refs[ri].o, out->refs[ri].c, cor);
        lab_of(cor, u1); lab_of(out->refs[ri].E, u2);
        B[nb++] = sqrt(lab_dist2(u1, u2));
    }
    double med = nb ? median_js(B, nb) : 6;
    out->sigma = fmax(6, 1.4 * med);
    free(B);
    return 0;
}

void calib_correction(const PrismCalib *cb, const double rgb[3], const PrismCell *c, double out[3]) {
    double t2[3];
    for (int i = 0; i < 3; i++) t2[i] = cb->M[i][0] * rgb[0] + cb->M[i][1] * rgb[1] + cb->M[i][2] * rgb[2] + cb->M[i][3];
    const KdTree *Q = (const KdTree *)cb->tree;
    if (prism_flag_calmed) {
        KdHit hits[10];
        int hn = kd_query(Q, c->x, c->y, 10, -1, hits);
        for (int i = 0; i < 3; i++) {
            double *rr = malloc((size_t)(hn ? hn : 1) * sizeof(double));
            for (int k = 0; k < hn; k++) rr[k] = cb->refs[hits[k].id].res[i];
            double m2 = hn ? median_js(rr, hn) : 0; /* n([]) would be undefined; worker never has <10 refs in calmed mode */
            free(rr);
            out[i] = clamp01(t2[i] + m2);
        }
        return;
    }
    KdHit hits[6];
    int hn = kd_query(Q, c->x, c->y, 6, -1, hits);
    double o2 = 0, a2[3] = {0, 0, 0};
    for (int k = 0; k < hn; k++) {
        double w = 1 / (hits[k].d + 0.05);
        o2 += w;
        for (int i = 0; i < 3; i++) a2[i] += w * cb->refs[hits[k].id].res[i];
    }
    for (int i = 0; i < 3; i++) out[i] = clamp01(t2[i] + a2[i] / o2);
}

void calib_free(PrismCalib *cb) {
    if (!cb) return;
    free(cb->refs);
    if (cb->tree) {
        KdTree *tr = (KdTree *)cb->tree;
        free((void *)tr->xs); free((void *)tr->ys);
        kd_free(tr); free(tr);
    }
    memset(cb, 0, sizeof(*cb));
}

/* ---- BA(): llr ---- */
void llr_bits(const double rgb[3], int mode, double sigma, int glare, double out[3]) {
    if (glare) { out[0] = 0; out[1] = 0; out[2] = 0; return; }
    double lab[9][3], pal[9][3], o2[3], h2[8], i2[8];
    pal_dump(pal, lab);
    lab_of(rgb, o2);
    int na = mode ? 2 : 8;
    for (int k = 0; k < na; k++) {
        int A2 = mode ? (k ? 8 : 0) : k;
        i2[k] = -lab_dist2(o2, lab[A2]) / (2 * sigma * sigma);
    }
    double g2 = i2[0];
    for (int k = 1; k < na; k++) if (i2[k] > g2) g2 = i2[k];
    for (int k = 0; k < na; k++) h2[k] = js_exp(i2[k] - g2);
    int nvals = mode ? 1 : 3;
    for (int A2 = 0; A2 < nvals; A2++) {
        double t2 = 1e-6, r2 = 1e-6;
        for (int k = 0; k < na; k++) {
            int v = mode ? (k ? 8 : 0) : k;
            int bit = mode ? (0 == v ? 1 : 0) : ((v ^ (v >> 1)) >> (2 - A2)) & 1;
            if (bit) t2 += h2[k]; else r2 += h2[k];
        }
        out[A2] = fmax(-12, fmin(12, js_log(r2 / t2)));
    }
}

/* ---- fA(): header decode from 24 soft bits (float array) ---- */
int header_decode24(const float *A, PrismHeader *out, const char **err) {
    uint8_t e[24];
    for (int i = 0; i < 24; i++) e[i] = A[i] < 0 ? 1 : 0;
    int t2 = 0;
    int o = 0, a = 0, i2 = 0, g = 0, l = 0, I = 0;
    for (int k = 0; k < 3; k++) o = (o << 1) | e[t2++];
    for (int k = 0; k < 2; k++) a = (a << 1) | e[t2++];
    i2 = e[t2++]; g = e[t2++];
    for (int k = 0; k < 13; k++) l = (l << 1) | e[t2++];
    for (int k = 0; k < 4; k++) I = (I << 1) | e[t2++];
    if (crc4_bits(e, 20) != I || o > 5) { *err = "header:Header checksum did not pass"; return -1; }
    PrismCapacity cap;
    capacity_get(o, a, i2, &cap);
    if (l > cap.payload) { *err = "header:Invalid length"; return -1; }
    out->size = o; out->ecc = a; out->mode = i2; out->type = g; out->length = l;
    return 0;
}

/* cA table */
static int cA_[24];
static int cA_ready_ = 0;
static void cA_init(void) {
    if (cA_ready_) return;
    for (int e = 0; e < 24; e++) {
        if (e >= 20) { cA_[e] = 1 << (23 - e); continue; }
        uint8_t t2[20] = {0}; t2[e] = 1;
        cA_[e] = crc4_bits(t2, 20);
    }
    cA_ready_ = 1;
}

/* header candidate search: port of the n = (function(A,e,t){...})(h, r.size, o) closure */
typedef struct { PrismHeader h; double cost; } HCand;
static int cmp_hcost_(const void *pa, const void *pb) {
    double d = ((const HCand *)pa)->cost - ((const HCand *)pb)->cost;
    return d < 0 ? -1 : d > 0 ? 1 : 0;
}
static HCand hc_[600]; static int nhc_;
static const float *h_hdr_;  /* original soft bits (cost source) */
static float r2_[24];        /* h with forced size/mode bits */
static int size_, mode_;
static void header_try(const int *subset, int ns) {
    int i2;
    {
        uint8_t ib[24];
        for (int k = 0; k < 24; k++) ib[k] = r2_[k] < 0 ? 1 : 0;
        i2 = crc4_bits(ib, 20);
        int tail = 0;
        for (int k = 20; k < 24; k++) tail = (tail << 1) | ib[k];
        i2 ^= tail;
    }
    for (int k = 0; k < ns; k++) {
        int A3 = subset[k];
        if ((r2_[A3] < 0) != (-r2_[A3] < 0)) i2 ^= cA_[A3];
    }
    if (i2) return;
    float l2[24]; memcpy(l2, r2_, sizeof l2);
    double I2 = 0;
    for (int k = 0; k < ns; k++) { l2[subset[k]] = -l2[subset[k]]; I2 += fabs((double)h_hdr_[subset[k]]); }
    PrismHeader hd; const char *e2 = 0;
    if (header_decode24(l2, &hd, &e2) == 0 && hd.size == size_ && hd.mode == mode_ && nhc_ < 600) {
        hc_[nhc_].h = hd; hc_[nhc_].cost = I2; nhc_++;
    }
}
/* returns sorted+deduped candidates (up to 12) */
typedef struct { PrismHeader v[12]; int n; } HList;
static void header_candidates(const float h[24], int size, int mode, HList *out) {
    cA_init();
    h_hdr_ = h; size_ = size; mode_ = mode;
    memcpy(r2_, h, sizeof r2_);
    for (int A2 = 0; A2 < 3; A2++) r2_[A2] = ((size >> (2 - A2)) & 1) ? -36.f : 36.f;
    r2_[5] = mode ? -36.f : 36.f;
    int o2[20]; int no = 0;
    for (int k = 0; k < 24; k++) if (k != 0 && k != 1 && k != 2 && k != 5) o2[no++] = k;
    /* stable sort by fabs(h[k]) asc (insertion) */
    for (int i = 1; i < no; i++) {
        int c = o2[i], j = i - 1;
        while (j >= 0 && fabs((double)h[o2[j]]) > fabs((double)h[c])) { o2[j + 1] = o2[j]; j--; }
        o2[j + 1] = c;
    }
    if (no > 12) no = 12;
    nhc_ = 0;
    header_try(0, 0);
    for (int A2 = 0; A2 < no; A2++) {
        header_try(&o2[A2], 1);
        for (int e2 = A2 + 1; e2 < no; e2++) {
            int s2[2] = {o2[A2], o2[e2]};
            header_try(s2, 2);
            for (int t2 = e2 + 1; t2 < no; t2++) {
                int s3[3] = {o2[A2], o2[e2], o2[t2]};
                header_try(s3, 3);
            }
        }
    }
    /* stable sort by cost (insertion; qsort not stable) */
    for (int i = 1; i < nhc_; i++) {
        HCand c = hc_[i]; int j = i - 1;
        while (j >= 0 && hc_[j].cost > c.cost) { hc_[j + 1] = hc_[j]; j--; }
        hc_[j + 1] = c;
    }
    /* dedupe by header tuple, keep first; slice 12 */
    out->n = 0;
    for (int i = 0; i < nhc_ && out->n < 12; i++) {
        int dup = 0;
        for (int j = 0; j < out->n; j++)
            if (!memcmp(&out->v[j], &hc_[i].h, sizeof(PrismHeader))) { dup = 1; break; }
        if (!dup) out->v[out->n++] = hc_[i].h;
    }
}

/* ---- uA(): classify ---- */
static int uA_impl(const PrismFrame *A, const PrismMap *e, const PrismLayout *r, int o, const double a[3], const PrismMesh *mesh, PrismClassify *out, const char **err, int z) {
    memset(out, 0, sizeof(*out));
    if (prism_flag_mix && !o) {
        /* uA mix branch: mixRecover(A, mixFit(A, e, r), r) */
        prism_fast_deadline_set(prism_overall_deadline_get()); /* JS uA mix branch */
        double *fit = prism_mix_fit(A, e->h, r);
        int *symbols = malloc((size_t)(r->n_cells + 1) * sizeof(int));
        PrismPayload *z = prism_mix_recover(A, fit, r, symbols);
        free(fit); free(symbols);
        if (z) {
            out->mix_decoded = z;
            out->header = z->header;
            out->headers[0] = z->header; out->n_headers = 1;
            out->stream = NULL; out->n_stream = 0;
            out->known_match = 1; out->sigma = 6;
            return 0;
        }
    }
    PrismCalib cb;
    if (z) { memset(&cb, 0, sizeof cb); cb.sigma = 6; } /* uAZ: identity calib */
    else if (prism_calibrate(A, e, r, o, a, mesh, &cb, err) != 0) return -1;
    float h[24] = {0};
    for (int hi = 0; hi < r->n_headers; hi++) {
        const PrismCell *tc = r->headers[hi];
        double mdx = 0, mdy = 0, smp[3], cor[3], llr[3];
        if (mesh) { double mv[2]; mesh_eval(mesh, tc->x, tc->y, mv); mdx = mv[0]; mdy = mv[1]; }
        sample_cell_ex(A, e, tc, a, mdx, mdy, z, smp);
        if (z) memcpy(cor, smp, sizeof cor); else calib_correction(&cb, smp, tc, cor);
        llr_bits(cor, 1, cb.sigma, 0, llr);
        h[tc->header % 24] = (float)((double)h[tc->header % 24] + llr[0]);
    }
    memcpy(out->hb, h, sizeof h);
    HList n;
    header_candidates(h, r->size, o, &n);
    /* filter: candidates with length 0 must equal fA(h) */
    int w2 = 0;
    for (int i = 0; i < n.n; i++) {
        if (n.v[i].length != 0) { n.v[w2++] = n.v[i]; continue; }
        PrismHeader hd; const char *e2 = 0;
        if (header_decode24(h, &hd, &e2) == 0 && !memcmp(&hd, &n.v[i], sizeof(PrismHeader))) n.v[w2++] = n.v[i];
    }
    n.n = w2;
    if (!n.n) { calib_free(&cb); *err = "header:Header checksum did not pass"; return -1; }
    PrismHeader s = n.v[0];
    if (s.size != r->size || s.mode != o) { calib_free(&cb); *err = "header:Header conflicts with geometry"; return -1; }
    out->header = s;
    out->n_headers = n.n;
    memcpy(out->headers, n.v, n.n * sizeof(PrismHeader));
    /* data loop */
    int stride = o ? 1 : 3;
    out->n_stream = r->n_data * stride;
    out->stream = malloc((size_t)out->n_stream * sizeof(float));
    out->points = malloc((size_t)r->n_data * sizeof(PrismPointConf));
    out->n_points = r->n_data;
    out->ext_glare = malloc((size_t)r->n_data * sizeof(int)); out->n_ext_glare = 0;
    out->glare_samples = malloc((size_t)r->n_data * sizeof(PrismGlareSample)); out->n_glare = 0;
    int f = 0;
    for (int di = 0; di < r->n_data; di++) {
        const PrismCell *tc = r->data[di];
        double mdx = 0, mdy = 0, I2[3], h2[3], s2[3];
        if (mesh) { double mv[2]; mesh_eval(mesh, tc->x, tc->y, mv); mdx = mv[0]; mdy = mv[1]; }
        sample_cell_ex(A, e, tc, a, mdx, mdy, z, I2);
        if (z) memcpy(h2, I2, sizeof h2); else calib_correction(&cb, I2, tc, h2);
        int n2 = !o && I2[0] > 0.9 && I2[1] > 0.9 && I2[2] > 0.9;
        llr_bits(h2, o, cb.sigma, n2, s2);
        int ns = o ? 1 : 3;
        if (!o && r->size <= 1 && !n2 && I2[0] > 0.7 && I2[1] > 0.7 && I2[2] > 0.7)
            out->ext_glare[out->n_ext_glare++] = f;
        if (n2 && r->size <= 1) {
            out->glare_samples[out->n_glare].at = f;
            out->glare_samples[out->n_glare].cv[0] = h2[0];
            out->glare_samples[out->n_glare].cv[1] = h2[1];
            out->glare_samples[out->n_glare].cv[2] = h2[2];
            out->n_glare++;
        }
        for (int A2 = 0; A2 < ns; A2++) out->stream[f++] = (float)s2[A2];
        double mn = fabs(s2[0]);
        for (int A2 = 1; A2 < ns; A2++) if (fabs(s2[A2]) < mn) mn = fabs(s2[A2]);
        out->points[di].x = tc->x; out->points[di].y = tc->y;
        out->points[di].confidence = mn / 12;
    }
    /* Veil branch (PrismVeil && !o) */
    if (prism_flag_veil && !o) {
        double pal[9][3], lab[9][3];
        pal_dump(pal, lab);
        double vP[8][3];
        for (int s2 = 0; s2 < 8; s2++)
            for (int c = 0; c < 3; c++) vP[s2][c] = js_pow(fmax(0, fmin(1, pal[s2][c])), 0.4545);
        /* vB basis (28 terms) */
        #define VB(x, y, q) do { \
            double u = (2.0 * (x)) / r->W - 1, w2 = (2.0 * (y)) / r->H - 1; \
            int n_ = 0; \
            for (int d = 0; d <= 6; d++) for (int k = 0; k <= d; k++) \
                (q)[n_++] = js_pow(u, d - k) * js_pow(w2, k); \
        } while (0)
        typedef struct { double b[28], o[3]; int s; double w; } VPt;
        VPt *vA = malloc((size_t)r->n_known * sizeof(VPt)); int nvA = 0;
        for (int ci = 0; ci < r->n_known; ci++) {
            const PrismCell *tc = r->known[ci];
            int s2 = known_symbol(tc, o);
            if (s2 < 0 || s2 >= 8) continue;
            double mdx = 0, mdy = 0, smp[3];
            if (mesh) { double mv[2]; mesh_eval(mesh, tc->x, tc->y, mv); mdx = mv[0]; mdy = mv[1]; }
            sample_cell_ex(A, e, tc, a, mdx, mdy, z, smp);
            VB(tc->x, tc->y, vA[nvA].b);
            for (int c = 0; c < 3; c++) vA[nvA].o[c] = js_pow(fmax(0, fmin(1, smp[c])), 0.4545);
            vA[nvA].s = s2; vA[nvA].w = 1;
            nvA++;
        }
        VPt *vX = malloc((size_t)r->n_data * sizeof(VPt));
        for (int di = 0; di < r->n_data; di++) {
            const PrismCell *tc = r->data[di];
            double mdx = 0, mdy = 0, smp[3];
            if (mesh) { double mv[2]; mesh_eval(mesh, tc->x, tc->y, mv); mdx = mv[0]; mdy = mv[1]; }
            sample_cell_ex(A, e, tc, a, mdx, mdy, z, smp);
            VB(tc->x, tc->y, vX[di].b);
            for (int c = 0; c < 3; c++) vX[di].o[c] = js_pow(fmax(0, fmin(1, smp[c])), 0.4545);
            vX[di].s = 0; vX[di].w = 1;
        }
        if (nvA >= 40) {
            const int vN = 28, vM = 56;
            /* vS: Gaussian elim, no pivot threshold (dv || 1e-12) */
            void vS(double **Mx, double *y, double *z) {
                for (int c = 0; c < vM; c++) {
                    int p2 = c;
                    for (int k = c + 1; k < vM; k++) if (fabs(Mx[k][c]) > fabs(Mx[p2][c])) p2 = k;
                    double *tm = Mx[c]; Mx[c] = Mx[p2]; Mx[p2] = tm;
                    double ty = y[c]; y[c] = y[p2]; y[p2] = ty;
                    double dv = Mx[c][c]; if (!(dv != 0.0)) dv = 1e-12;
                    for (int k = c + 1; k < vM; k++) {
                        double f2 = Mx[k][c] / dv;
                        if (f2) {
                            for (int j = c; j < vM; j++) Mx[k][j] -= f2 * Mx[c][j];
                            y[k] -= f2 * y[c];
                        }
                    }
                }
                for (int c = 0; c < vM; c++) z[c] = 0;
                for (int c = vM - 1; c >= 0; c--) {
                    double sm = y[c];
                    for (int j = c + 1; j < vM; j++) sm -= Mx[c][j] * z[j];
                    double dv = Mx[c][c]; if (!(dv != 0.0)) dv = 1e-12;
                    z[c] = sm / dv;
                }
            }
            /* vF: weighted least squares, 3 channels -> cf[3][56] */
            double cf[3][56];
            int npts_cap = nvA + r->n_data;
            VPt *pts = malloc((size_t)npts_cap * sizeof(VPt));
            void vF(const VPt *pts2, int npts, double cf2[3][56]) {
                for (int c = 0; c < 3; c++) {
                    double *Mx = calloc((size_t)vM * vM, sizeof(double));
                    double *y = calloc(vM, sizeof(double));
                    double f2[56];
                    for (int p2 = 0; p2 < npts; p2++) {
                        const VPt *pp = &pts2[p2];
                        if (!(pp->w > 0)) continue;
                        double pc = vP[pp->s][c];
                        for (int k = 0; k < vN; k++) { f2[k] = pp->b[k] * pc; f2[vN + k] = pp->b[k]; }
                        for (int k = 0; k < vM; k++) {
                            double fk = pp->w * f2[k];
                            if (fk == 0) continue;
                            double *row = Mx + (size_t)k * vM;
                            for (int j = 0; j <= k; j++) row[j] += fk * f2[j];
                            y[k] += fk * pp->o[c];
                        }
                    }
                    for (int k = 0; k < vM; k++) {
                        for (int j = k + 1; j < vM; j++) Mx[(size_t)k * vM + j] = Mx[(size_t)j * vM + k];
                        Mx[(size_t)k * vM + k] += 1e-6;
                    }
                    double **rows = malloc((size_t)vM * sizeof(double *));
                    for (int k = 0; k < vM; k++) rows[k] = Mx + (size_t)k * vM;
                    double z[56];
                    vS(rows, y, z);
                    memcpy(cf2[c], z, sizeof z);
                    free(rows); free(Mx); free(y);
                }
            }
            /* vC: distances to 8 symbols */
            void vC(double cf2[3][56], const VPt *p2, double outd[8]) {
                for (int s2 = 0; s2 < 8; s2++) {
                    double d = 0;
                    for (int c = 0; c < 3; c++) {
                        double av = 0, bv = 0;
                        for (int k = 0; k < vN; k++) { av += cf2[c][k] * p2->b[k]; bv += cf2[c][vN + k] * p2->b[k]; }
                        double df = vP[s2][c] * av + bv - p2->o[c];
                        d += df * df;
                    }
                    outd[s2] = sqrt(d);
                }
            }
            int vNn = r->n_data;
            double *vDs = malloc((size_t)vNn * 8 * sizeof(double));
            int *vPr = malloc((size_t)vNn * sizeof(int));
            double *vMg = malloc((size_t)vNn * sizeof(double));
            void vCl(double cf2[3][56]) {
                for (int k = 0; k < vNn; k++) {
                    double *d = vDs + (size_t)k * 8;
                    vC(cf2, &vX[k], d);
                    int b0 = 0, b1 = -1;
                    for (int s2 = 1; s2 < 8; s2++) {
                        if (d[s2] < d[b0]) { b1 = b0; b0 = s2; }
                        else if (b1 < 0 || d[s2] < d[b1]) b1 = s2;
                    }
                    vPr[k] = b0; vMg[k] = d[b1] - d[b0];
                }
            }
            /* initial: vA only, w=1 */
            memcpy(pts, vA, (size_t)nvA * sizeof(VPt));
            vF(pts, nvA, cf);
            vCl(cf);
            for (int it = 0; it < 3; it++) {
                int np = 0;
                for (int i = 0; i < nvA; i++) { pts[np] = vA[i]; pts[np].w = 1; np++; }
                for (int k = 0; k < vNn; k++) {
                    pts[np] = vX[k];
                    pts[np].s = vPr[k];
                    pts[np].w = fmin(1, vMg[k] / 0.078);
                    np++;
                }
                vF(pts, np, cf);
                vCl(cf);
            }
            double *vBest = malloc((size_t)(vNn ? vNn : 1) * sizeof(double));
            for (int k = 0; k < vNn; k++) vBest[k] = vDs[(size_t)k * 8 + vPr[k]];
            double vSg = 0.015;
            if (vNn) {
                double med = median_js(vBest, vNn);
                vSg = fmax(0.015, (1.3 * med) / 1.54);
            }
            for (int k = 0; k < vNn; k++) {
                double *d = vDs + (size_t)k * 8;
                double mn = d[0];
                for (int s2 = 1; s2 < 8; s2++) if (d[s2] < mn) mn = d[s2];
                double pp[8];
                for (int s2 = 0; s2 < 8; s2++) pp[s2] = js_exp(-(d[s2] * d[s2] - mn * mn) / (2 * vSg * vSg));
                for (int b = 0; b < 3; b++) {
                    double n0 = 1e-9, n1 = 1e-9;
                    for (int s2 = 0; s2 < 8; s2++) {
                        if (((s2 ^ (s2 >> 1)) >> (2 - b)) & 1) n1 += pp[s2]; else n0 += pp[s2];
                    }
                    out->stream[k * 3 + b] = (float)fmax(-12, fmin(12, js_log(n0 / n1)));
                }
                double mnc = fabs((double)out->stream[k * 3]);
                if (fabs((double)out->stream[k * 3 + 1]) < mnc) mnc = fabs((double)out->stream[k * 3 + 1]);
                if (fabs((double)out->stream[k * 3 + 2]) < mnc) mnc = fabs((double)out->stream[k * 3 + 2]);
                out->points[k].confidence = mnc / 12;
            }
            free(vBest); free(vDs); free(vPr); free(vMg); free(pts);
        }
        free(vA); free(vX);
        #undef VB
    }
    /* DD branch (PrismDD && !o) */
    if (prism_flag_dd && !o) {
        double pal[9][3], lab[9][3];
        pal_dump(pal, lab);
        /* G gamma */
        /* I3: 3x3 inverse via cofactors */
        typedef struct { double m[3], v[9], dt; } Gauss8;
        /* est: weighted mean + cov inverse */
        int est(const double (*P2)[3], const double *W2, int n2, Gauss8 *g2) {
            double sw = 0, m2[3] = {0, 0, 0};
            for (int j = 0; j < n2; j++) { sw += W2[j]; for (int k = 0; k < 3; k++) m2[k] += W2[j] * P2[j][k]; }
            for (int k = 0; k < 3; k++) m2[k] /= sw;
            double cm[9] = {0};
            for (int j = 0; j < n2; j++)
                for (int x = 0; x < 3; x++)
                    for (int y = 0; y < 3; y++)
                        cm[x * 3 + y] += W2[j] * (P2[j][x] - m2[x]) * (P2[j][y] - m2[y]);
            for (int k = 0; k < 9; k++) cm[k] = cm[k] / sw + (k % 4 == 0 ? 3e-4 : 0);
            double p0 = cm[0], p1 = cm[1], p2 = cm[2], p3 = cm[3], p4 = cm[4], p5 = cm[5], p6 = cm[6], p7 = cm[7], p8 = cm[8];
            double A1 = p4 * p8 - p5 * p7, B1 = -(p3 * p8 - p5 * p6), C1 = p3 * p7 - p4 * p6;
            double dt = p0 * A1 + p1 * B1 + p2 * C1;
            g2->dt = dt;
            g2->m[0] = m2[0]; g2->m[1] = m2[1]; g2->m[2] = m2[2];
            g2->v[0] = A1 / dt;
            g2->v[1] = -(p1 * p8 - p2 * p7) / dt;
            g2->v[2] = (p1 * p5 - p2 * p4) / dt;
            g2->v[3] = B1 / dt;
            g2->v[4] = (p0 * p8 - p2 * p6) / dt;
            g2->v[5] = -(p0 * p5 - p2 * p3) / dt;
            g2->v[6] = C1 / dt;
            g2->v[7] = -(p0 * p7 - p1 * p6) / dt;
            g2->v[8] = (p0 * p4 - p1 * p3) / dt;
            return 0;
        }
        double (*K2[8])[3] = {0}; int nK[8] = {0}, capK[8] = {0};
        for (int ri = 0; ri < cb.n_refs; ri++) {
            int s2 = known_symbol(cb.refs[ri].c, o);
            if (s2 < 0 || s2 > 7) continue;
            if (nK[s2] == capK[s2]) { capK[s2] = capK[s2] ? capK[s2] * 2 : 16; K2[s2] = realloc(K2[s2], (size_t)capK[s2] * sizeof *K2[s2]); }
            for (int c = 0; c < 3; c++) K2[s2][nK[s2]][c] = js_pow(fmax(0, fmin(1, cb.refs[ri].o[c])), 0.4545);
            nK[s2]++;
        }
        int okk = 1;
        for (int s2 = 0; s2 < 8; s2++) if (nK[s2] < 6) okk = 0;
        if (okk && nK[0] && isfinite(K2[0][0][0])) {
            Gauss8 M[8];
            double *ones = malloc(1 * sizeof(double));
            for (int s2 = 0; s2 < 8; s2++) {
                ones = realloc(ones, (size_t)nK[s2] * sizeof(double));
                for (int i = 0; i < nK[s2]; i++) ones[i] = 1;
                est(K2[s2], ones, nK[s2], &M[s2]);
            }
            free(ones);
            /* DU/DK: data cells whose stream triple isn't all-zero */
            double (*DU)[3] = malloc((size_t)r->n_data * sizeof *DU);
            int *DK = malloc((size_t)r->n_data * sizeof(int));
            int nDU = 0, ddf = 0, ddk = 0;
            for (int di = 0; di < r->n_data; di++) {
                if (!((double)out->stream[ddf] == 0 && (double)out->stream[ddf + 1] == 0 && (double)out->stream[ddf + 2] == 0)) {
                    const PrismCell *tc = r->data[di];
                    double mdx = 0, mdy = 0, smp[3];
                    if (mesh) { double mv[2]; mesh_eval(mesh, tc->x, tc->y, mv); mdx = mv[0]; mdy = mv[1]; }
                    sample_cell_ex(A, e, tc, a, mdx, mdy, z, smp);
                    for (int c = 0; c < 3; c++) DU[nDU][c] = js_pow(fmax(0, fmin(1, smp[c])), 0.4545);
                    DK[nDU] = ddk;
                    nDU++;
                }
                ddf += 3; ddk++;
            }
            /* PO: softmax of Gaussian log-likelihoods over 8 classes */
            void PO(const double u[3], double pp[8]) {
                double ll[8];
                for (int s2 = 0; s2 < 8; s2++) {
                    double d0 = u[0] - M[s2].m[0], d1 = u[1] - M[s2].m[1], d2 = u[2] - M[s2].m[2];
                    const double *v = M[s2].v;
                    ll[s2] = -0.5 * (d0 * (v[0] * d0 + v[1] * d1 + v[2] * d2) +
                                     d1 * (v[3] * d0 + v[4] * d1 + v[5] * d2) +
                                     d2 * (v[6] * d0 + v[7] * d1 + v[8] * d2)) -
                             0.5 * js_log(fmax(1e-12, M[s2].dt));
                }
                double mx = ll[0];
                for (int s2 = 1; s2 < 8; s2++) if (ll[s2] > mx) mx = ll[s2];
                double sm = 0;
                for (int s2 = 0; s2 < 8; s2++) { pp[s2] = js_exp(ll[s2] - mx); sm += pp[s2]; }
                for (int s2 = 0; s2 < 8; s2++) pp[s2] /= sm;
            }
            /* 3 EM iterations */
            for (int it = 0; it < 3; it++) {
                double (*PS)[8] = malloc((size_t)nDU * sizeof *PS);
                for (int j = 0; j < nDU; j++) PO(DU[j], PS[j]);
                for (int s2 = 0; s2 < 8; s2++) {
                    int n2 = nDU + nK[s2];
                    double (*P2)[3] = malloc((size_t)n2 * sizeof *P2);
                    double *W2 = malloc((size_t)n2 * sizeof(double));
                    for (int j = 0; j < nDU; j++) { memcpy(P2[j], DU[j], 3 * sizeof(double)); W2[j] = PS[j][s2] + 1e-9; }
                    for (int j = 0; j < nK[s2]; j++) { memcpy(P2[nDU + j], K2[s2][j], 3 * sizeof(double)); W2[nDU + j] = 1; }
                    est(P2, W2, n2, &M[s2]);
                    free(P2); free(W2);
                }
                free(PS);
            }
            for (int j = 0; j < nDU; j++) {
                double pp[8];
                PO(DU[j], pp);
                int f2 = DK[j] * 3;
                for (int b = 0; b < 3; b++) {
                    double n0 = 1e-6, n1 = 1e-6;
                    for (int s2 = 0; s2 < 8; s2++) {
                        if (((s2 ^ (s2 >> 1)) >> (2 - b)) & 1) n1 += pp[s2]; else n0 += pp[s2];
                    }
                    out->stream[f2 + b] = (float)fmax(-12, fmin(12, js_log(n0 / n1)));
                }
                double mnc = fabs((double)out->stream[DK[j] * 3]);
                if (fabs((double)out->stream[DK[j] * 3 + 1]) < mnc) mnc = fabs((double)out->stream[DK[j] * 3 + 1]);
                if (fabs((double)out->stream[DK[j] * 3 + 2]) < mnc) mnc = fabs((double)out->stream[DK[j] * 3 + 2]);
                out->points[DK[j]].confidence = mnc / 12;
            }
            free(DU); free(DK);
        }
        for (int s2 = 0; s2 < 8; s2++) free(K2[s2]);
    }
    /* knownMatch */
    {
        int c = 0;
        for (int ri = 0; ri < cb.n_refs; ri++) {
            double cor[3];
            calib_correction(&cb, cb.refs[ri].o, cb.refs[ri].c, cor);
            double d2;
            if (nearest_sym(cor, o, &d2) == known_symbol(cb.refs[ri].c, o)) c++;
        }
        out->known_match = cb.n_refs ? (double)c / cb.n_refs : (0.0 / 0.0);
    }
    out->sigma = cb.sigma;
    calib_free(&cb);
    return 0;
}

int uA_classify(const PrismFrame *A, const PrismMap *e, const PrismLayout *r, int o, const double a[3], const PrismMesh *mesh, PrismClassify *out, const char **err) {
    return uA_impl(A, e, r, o, a, mesh, out, err, 0);
}

/* uAZ(): uA with identity calibration (sigma 6) and single-center samples (earlyTry148) */
int uAZ_classify(const PrismFrame *A, const PrismMap *e, const PrismLayout *r, int o, const double a[3], const PrismMesh *mesh, PrismClassify *out, const char **err) {
    return uA_impl(A, e, r, o, a, mesh, out, err, 1);
}

void classify_free(PrismClassify *c) {
    if (!c) return;
    free(c->stream); free(c->ext_glare); free(c->glare_samples); free(c->points);
    if (c->mix_decoded) { payload_free(c->mix_decoded); free(c->mix_decoded); }
    memset(c, 0, sizeof(*c));
}
