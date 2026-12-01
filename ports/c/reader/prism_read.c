/* prism_read.c - readImage legacy hypothesis flow + yA full-canvas generator
 * export, bit-exact port of the r721 worker (Build 136, commit 362c870d).
 *
 * Not ported (page-side or unused by the kit): known-quad entry, fusion
 * callback, debug points, budgets (performance.now is inert in the oracle;
 * no deadline checks here), PrismPQ path.
 */
#include "prism_reader.h"
#include "prism_detect.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

double prism_cfg_min_radius = 4.0;
extern double js_hypot2(double x, double y); /* V8 Math.hypot */

static double clamp01(double A) { return A < 0 ? 0 : A > 1 ? 1 : A; }

/* stage rank C = {detect:0, hypothesis:1, "too small":1, header:2, RS:3, CRC:4} */
static int stage_rank(const char *s) {
    if (!strcmp(s, "hypothesis") || !strcmp(s, "too small")) return 1;
    if (!strcmp(s, "header")) return 2;
    if (!strcmp(s, "RS")) return 3;
    if (!strcmp(s, "CRC")) return 4;
    return 0; /* detect and unknown stages: C[e.stage]||0 */
}

static void set_err(PrismErr *e, const char *stage, const char *msg) {
    snprintf(e->stage, sizeof e->stage, "%s", stage);
    snprintf(e->msg, sizeof e->msg, "%s", msg);
}

/* split uA's "stage:message" err string */
static void split_err(const char *s, PrismErr *e) {
    const char *c = strchr(s, ':');
    if (c) {
        size_t n = (size_t)(c - s);
        if (n >= sizeof e->stage) n = sizeof e->stage - 1;
        memcpy(e->stage, s, n); e->stage[n] = 0;
        snprintf(e->msg, sizeof e->msg, "%s", c + 1);
    } else {
        e->stage[0] = 0;
        snprintf(e->msg, sizeof e->msg, "%s", s);
    }
}

void prism_read_free(PrismRead *r) { if (r->ok) payload_free(&r->payload); }

typedef struct {
    PrismMap h;
    const PrismLayout *l;
    int mode;
    double quad[4][2];
    double white[3];
    int rot;
    int pp;                 /* JS i.pp = !!candidate.r0 (lApq candidate) */
    double score, cost;
    int seq;
} ReadHyp;

static int hyp_cmp(const void *pa, const void *pb) {
    const ReadHyp *A = pa, *e = pb;
    if (A->score != e->score) return A->score < e->score ? 1 : -1; /* desc */
    if (A->cost != e->cost) return A->cost > e->cost ? 1 : -1;     /* asc */
    return A->seq - e->seq;                                        /* stable */
}

/* fill out from a successful classify+decode (main path) */
static void fill_result(PrismRead *out, const PrismPayload *w, double quality,
                        double radius, const double quad[4][2], const PrismMap *h,
                        const PrismLayout *l, double sigma) {
    out->ok = 1;
    out->payload = *w; /* take ownership */
    out->quality = quality;
    out->radius = radius;
    out->sigma = sigma;
    memcpy(out->quad, quad, sizeof out->quad);
    memcpy(out->h, h->h, sizeof out->h);
    out->layout_size = l->size;
    out->fallback = NULL;
}

/* inner legacy read. I frame; mesh retries always on (kit). */
static int read_inner(const PrismFrame *I, PrismRead *out) {
    PrismCandList cands = {0};
    int dr = prism_flag_pq ? detect_lap(I, &cands, NULL, 0) : detect_la(I, &cands);
    if (dr != 0) { /* lA throws only when it finds nothing */
        set_err(&out->err, "detect", "Could not fit four edges");
        cand_free(&cands);
        return -1;
    }
    ReadHyp *hyps = NULL;
    int nh = 0, cap = 0;
    int early_tried = 0;
    for (int ci = 0; ci < cands.n; ci++) {
        if (prism_fast_deadline_hit()) {
            set_err(&out->err, "fast", "Fast read budget reached");
            cand_free(&cands);
            free(hyps);
            return -1;
        }
        const PrismCand *e = &cands.v[ci];
        int sz0 = e->sz >= 0 ? e->sz : 0, sz1 = e->sz >= 0 ? e->sz + 1 : 6;
        for (int A = sz0; A < sz1; A++) {
            const PrismLayout *r = layout_get(A);
            double src[4][2];
            corners_of(r, src);
            for (int o = 0; o < (e->r0 ? 1 : 4); o++) {
                double iq[4][2];
                for (int t = 0; t < 4; t++) { iq[t][0] = e->p[(t + o) % 4][0]; iq[t][1] = e->p[(t + o) % 4][1]; }
                PrismMap a;
                if (homography(src, iq, &a) != 0) continue;
                double g[3];
                white_balance(I, &a, r, g);
                for (int m = 0; m < 2; m++) {
                    double cost, score;
                    hypothesis_score(I, &a, r, m, g, 1, &cost, &score);
                    /* earlyTry148: first color hypothesis with size<3 and perfect score */
                    if (!early_tried && m == 0 && A < 3 && score == 1.0) {
                        early_tried = 1;
                        PrismClassify cl; const char *uerr = NULL;
                        if (uAZ_classify(I, &a, r, m, g, NULL, &cl, &uerr) == 0) {
                            PrismPayload w; PrismErr derr = {0};
                            if (prism_dAZ(&cl.header, cl.stream, &w, &derr) == 0) {
                                if (w.n_bytes > 0) { /* JS: dec.bytes.length check */
                                    fill_result(out, &w, score,
                                                js_hypot2(iq[1][0] - iq[0][0], iq[1][1] - iq[0][1]) / r->W,
                                                (const double (*)[2])iq, &a, r, cl.sigma);
                                    classify_free(&cl);
                                    cand_free(&cands);
                                    free(hyps);
                                    return 0;
                                }
                                payload_free(&w);
                            }
                        }
                        classify_free(&cl);
                    }
                    if (nh == cap) { cap = cap ? cap * 2 : 64; hyps = realloc(hyps, cap * sizeof *hyps); }
                    ReadHyp *H = &hyps[nh++];
                    H->h = a; H->l = r; H->mode = m; H->rot = o; H->pp = e->r0 ? 1 : 0;
                    memcpy(H->quad, iq, sizeof H->quad);
                    memcpy(H->white, g, sizeof g);
                    H->score = score; H->cost = cost; H->seq = nh - 1;
                }
            }
        }
    }
    cand_free(&cands);
    qsort(hyps, nh, sizeof *hyps, hyp_cmp); /* comparator fully orders: stable */
    if (prism_flag_pq) {
        /* PQ: [...h.filter(!pp).slice(0,4), ...h.filter(pp).slice(0,4)] */
        ReadHyp *re = malloc((size_t)nh * sizeof *re);
        int nr = 0;
        for (int i = 0; i < nh && nr < 4; i++) if (!hyps[i].pp) re[nr++] = hyps[i];
        for (int i = 0, k = 0; i < nh && k < 4; i++) if (hyps[i].pp) { re[nr++] = hyps[i]; k++; }
        memcpy(hyps, re, (size_t)nr * sizeof *re);
        free(re);
        nh = nr;
    } else if (nh > 4) nh = 4;              /* no PQ: h.slice(0, 4) */

    PrismErr best = {0}, Q;
    int have_best = 0;
    set_err(&Q, "hypothesis", "Code pattern not recognized. Try better light or a closer photo.");

    for (int hi = 0; hi < nh; hi++) {
        const ReadHyp *A = &hyps[hi];
        PrismMap h = A->h;
        const PrismLayout *n = A->l;
        int s = A->mode;
        double C[4][2], E[3];
        memcpy(C, A->quad, sizeof C);
        memcpy(E, A->white, sizeof E);
        PrismErr e = {0};
        PrismPayload w; int have_w = 0;
        memset(&w, 0, sizeof w);

        /* JS: score>0.92 tightens FastDeadline to max(e, min(overall||e, now + size>=4?850:450)) */
        if (A->score > 0.92) {
            double e0 = prism_fast_deadline_get();
            if (e0) {
                double od = prism_overall_deadline_get();
                if (!od) od = e0;
                double lim = prism_now_seconds() + (n->size >= 4 ? 0.850 : 0.450);
                if (lim > od) lim = od;
                if (lim > e0) prism_fast_deadline_set(lim);
            }
        }
        /* direct check: score > 0.92, color, small */
        if (A->score > 0.92 && !s && n->size < 4) {
            PrismClassify c;
            const char *uerr = NULL;
            if (uA_classify(I, &h, n, s, E, NULL, &c, &uerr) == 0) {
                PrismErr pe;
                if (prism_decode_class(&c, &w, &pe) == 0) {
                    fill_result(out, &w, A->score,
                                js_hypot2(C[1][0] - C[0][0], C[1][1] - C[0][1]) / n->W,
                                (const double (*)[2])C, &h, n, c.sigma);
                    classify_free(&c);
                    free(hyps);
                    return 0;
                }
            } /* any throw: fall through to refine */
        }

        /* refine + re-white + re-score */
        {
            int rerr = 0;
            refine_quad(I, &h, n, s, C, E, &rerr);
            white_balance(I, &h, n, E);
        }
        double cost2, B;
        hypothesis_score(I, &h, n, s, E, 0, &cost2, &B);
        if (B < (s ? 0.75 : 0.5)) {
            set_err(&e, "hypothesis", "Known cells do not match");
            goto rejected;
        }
        double f;
        {
            double ax, ay, bx, by, cx, cy, dx, dy;
            map_point(&h, n->W / 2, n->H / 2, &ax, &ay);
            map_point(&h, n->W / 2 + 1, n->H / 2, &bx, &by);
            map_point(&h, n->W / 2, n->H / 2 + 1, &cx, &cy);
            double f1 = js_hypot2(bx - ax, by - ay), f2 = js_hypot2(cx - ax, cy - ay);
            f = f1 < f2 ? f1 : f2;
        }
        if (f < (n->size >= 4 ? 2 : prism_cfg_min_radius)) {
            set_err(&e, "too small", "Too small. Move closer or use a larger image.");
            goto rejected;
        }

        {
            PrismClassify c; int have_c = 0;
            const char *uerr = NULL;
            if (uA_classify(I, &h, n, s, E, NULL, &c, &uerr) == 0) have_c = 1;
            else split_err(uerr, &Q);
            if (have_c) {
                PrismErr pe;
                if (prism_decode_class(&c, &w, &pe) == 0) have_w = 1;
                else Q = pe;
            }
            if (!have_w) { /* mesh retries */
                if (have_c) classify_free(&c);
                PrismMesh *m1 = qa_build_mesh(I, &h, n, s, E, NULL);
                PrismMesh *m2 = qa_build_mesh(I, &h, n, s, E, m1);
                mesh_free(m1);
                uerr = NULL;
                if (uA_classify(I, &h, n, s, E, m2, &c, &uerr) == 0) have_c = 1;
                else { split_err(uerr, &Q); have_c = 0; }
                mesh_free(m2);
                if (have_c) {
                    PrismErr pe;
                    if (prism_decode_class(&c, &w, &pe) == 0) have_w = 1;
                    else Q = pe;
                }
            }
            if (have_w) {
                fill_result(out, &w, B, f, (const double (*)[2])C, &h, n, c.sigma);
                classify_free(&c);
                free(hyps);
                return 0;
            }
            if (have_c) classify_free(&c);
            e = Q;
        }

    rejected:
        if (!have_best || stage_rank(e.stage) > stage_rank(best.stage)) { best = e; have_best = 1; }
        /* (Q && e.stage !in {RS,CRC} && Q.stage in {RS,CRC}) || (Q = e) */
        if (!((strcmp(e.stage, "RS") && strcmp(e.stage, "CRC")) &&
              (!strcmp(Q.stage, "RS") || !strcmp(Q.stage, "CRC"))))
            Q = e;
    }
    free(hyps);
    out->err = have_best ? best : Q;
    return -1;
}

int prism_read_image(const uint8_t *rgba, int w, int h, int export_fallback, PrismRead *out) {
    memset(out, 0, sizeof *out);
    prism_budget_set(2.5); /* JS readImage: g = o + 2500 */
    PrismFrame *I = frame_create(w, h, rgba);
    int r = read_inner(I, out);
    frame_free(I);
    if (r == 0) {
        if (!out->payload.n_bytes && out->quality < 0.8) {
            payload_free(&out->payload);
            out->ok = 0;
            set_err(&out->err, "hypothesis", "Empty result lacks a strong code-pattern match");
            r = -1;
        } else return 0;
    }
    if (export_fallback) {
        PrismRead g;
        if (prism_read_generator(rgba, w, h, &g) == 0) { *out = g; return 0; }
    }
    return -1;
}

/* ---- yA: full-canvas generator curve fit ---- */

typedef struct {
    int size;
    const PrismLayout *l;
    double r;      /* radius C */
    double h[8];   /* B */
    double loss, skew, curve;
    int seq;
} GenCand;

static double gen_loss(const PrismFrame *r, const PrismLayout *s, double C,
                       const PrismCell **Q, int nq, double skew, double curve) {
    static double t[9][1024][3];
    int nt[9] = {0};
    double a = tan(skew * M_PI / 180);
    for (int qi = 0; qi < nq; qi++) {
        const PrismCell *A = Q[qi];
        double i = (A->y + PRISM_Q) * C;
        double g = a * (i / r->h - 0.5) * i + sin(i / r->h * M_PI) * curve * r->w * 0.08;
        double v[3];
        frame_sample(r, (A->x + PRISM_Q) * C + g, i, v);
        int b = A->symbol;
        t[b][nt[b]][0] = srgb_q(v[0]);
        t[b][nt[b]][1] = srgb_q(v[1]);
        t[b][nt[b]][2] = srgb_q(v[2]);
        nt[b]++;
    }
    double mean[9][3], I[3] = {0, 0, 0};
    int h = 0;
    for (int A = 0; A < 9; A++) {
        mean[A][0] = mean[A][1] = mean[A][2] = 0;
        if (nt[A]) {
            for (int k = 0; k < nt[A]; k++)
                for (int e = 0; e < 3; e++) mean[A][e] += t[A][k][e];
            for (int e = 0; e < 3; e++) { mean[A][e] /= nt[A]; I[e] += mean[A][e]; }
            h++;
        }
    }
    for (int e = 0; e < 3; e++) I[e] /= h;
    double l = 0, g = 0;
    for (int A = 0; A < 9; A++)
        if (nt[A]) {
            for (int e = 0; e < 3; e++) l += (mean[A][e] - I[e]) * (mean[A][e] - I[e]);
            for (int k = 0; k < nt[A]; k++)
                for (int e = 0; e < 3; e++) g += (t[A][k][e] - mean[A][e]) * (t[A][k][e] - mean[A][e]);
        }
    if (l < 0.02) return 1e6;
    return g / nq / (l / h);
}

static int cand_cmp(const void *pa, const void *pb) {
    const GenCand *A = pa, *e = pb;
    if (A->loss != e->loss) return A->loss > e->loss ? 1 : -1;
    return A->seq - e->seq;
}

int prism_read_generator(const uint8_t *rgba, int w, int h, PrismRead *out) {
    memset(out, 0, sizeof *out);
    PrismFrame *r = frame_create(w, h, rgba);
    GenCand cands[6];
    int nc = 0;
    for (int n = 0; n < 6; n++) {
        const PrismLayout *s = layout_get(n);
        double C = (r->w / (s->W + 2 * PRISM_Q) + r->h / (s->H + 2 * PRISM_Q)) / 2;
        if (C < prism_cfg_min_radius) continue;
        if (fabs((s->W + 2 * PRISM_Q) * C - r->w) > 2) continue;
        if (fabs((s->H + 2 * PRISM_Q) * C - r->h) > 2) continue;
        /* ring|pilot, subsampled to <= 180 */
        static const PrismCell *Q[1024];
        int nq0 = s->n_known;
        int E = nq0 / 180; if (E < 1) E = 1; /* Math.max(1, Math.floor(len/180)) */
        int nq = 0;
        for (int i = 0; i < nq0; i++)
            if (i % E == 0) { if (nq >= 1024) { fprintf(stderr, "Q overflow\n"); exit(2); } Q[nq++] = s->known[i]; }
        GenCand *F = &cands[nc];
        F->size = n; F->l = s; F->r = C; F->seq = nc;
        F->h[0] = C; F->h[1] = 0; F->h[2] = PRISM_Q * C; F->h[3] = 0;
        F->h[4] = C; F->h[5] = PRISM_Q * C; F->h[6] = 0; F->h[7] = 0;
        F->loss = 1.0 / 0.0; F->skew = 0; F->curve = 0;
        for (double m = -18; m <= 18; m += 3)
            for (double w2 = 0; w2 <= 1.001; w2 += 0.1) {
                double u = gen_loss(r, s, C, Q, nq, m, w2);
                if (u < F->loss) { F->loss = u; F->skew = m; F->curve = w2; }
            }
        double csk = F->skew, ccv = F->curve;
        for (double d = -3; d <= 3.001; d += 0.3)
            for (double y = -0.1; y <= 0.1001; y += 0.01) {
                double M = csk + d, D = ccv + y;
                double p = gen_loss(r, s, C, Q, nq, M, D);
                if (p < F->loss) { F->loss = p; F->skew = M; F->curve = D; }
            }
        nc++;
    }
    qsort(cands, nc, sizeof *cands, cand_cmp);
    set_err(&out->err, "hypothesis", "Full-canvas export geometry did not match");
    for (int ci = 0; ci < nc && ci < 2; ci++) {
        const GenCand *F = &cands[ci];
        if (F->loss > 0.45) continue;
        /* rectify */
        uint8_t *N = malloc((size_t)w * h * 4);
        double U = tan(F->skew * M_PI / 180);
        for (int H = 0; H < h; H++)
            for (int W = 0; W < w; W++) {
                double K = U * ((double)H / h - 0.5) * H + sin((double)H / h * M_PI) * F->curve * w * 0.08;
                double v[3];
                frame_sample(r, W + K, H, v);
                size_t z = 4 * ((size_t)H * w + W);
                for (int X = 0; X < 3; X++) {
                    double d = 255 * clamp01(srgb_q(v[X]));
                    N[z + X] = (uint8_t)nearbyint(d); /* Uint8ClampedArray: ties to even */
                }
                N[z + 3] = 255;
            }
        PrismFrame *J = frame_create(w, h, N);
        free(N);
        PrismMap L; memset(&L, 0, sizeof L);
        memcpy(L.h, F->h, sizeof L.h);
        double x[3];
        white_balance(J, &L, F->l, x);
        PrismClassify O;
        const char *uerr = NULL;
        if (uA_classify(J, &L, F->l, 0, x, NULL, &O, &uerr) == 0) {
            PrismPayload V;
            PrismErr pe;
            if (prism_decode_class(&O, &V, &pe) == 0) {
                if (!V.n_bytes) {
                    payload_free(&V);
                    classify_free(&O);
                    frame_free(J);
                    set_err(&out->err, "header", "Empty payload needs a direct high-confidence header");
                    continue;
                }
                out->ok = 1;
                out->payload = V;
                out->quality = O.known_match;
                out->radius = F->r;
                out->sigma = O.sigma;
                double src[4][2];
                corners_of(F->l, src);
                for (int k = 0; k < 4; k++) map_point(&L, src[k][0], src[k][1], &out->quad[k][0], &out->quad[k][1]);
                memcpy(out->h, F->h, sizeof out->h);
                out->layout_size = F->size;
                out->fallback = "full-canvas generator curve model";
                out->fit_skew = F->skew; out->fit_curve = F->curve; out->fit_loss = F->loss;
                classify_free(&O);
                frame_free(J);
                frame_free(r);
                return 0;
            }
            out->err = pe;
            classify_free(&O);
        } else split_err(uerr, &out->err);
        frame_free(J);
    }
    frame_free(r);
    return -1;
}
