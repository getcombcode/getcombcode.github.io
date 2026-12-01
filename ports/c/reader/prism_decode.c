/* prism_decode.c - bit-exact C port of the worker stream-decode layer:
 * PADK, padVote, PLcd, PLfb, dA2, dA0, dA, wA, mA.
 * Float discipline: JS numbers are doubles; Float32Array stores round to
 * float32. All soft-stream arithmetic follows that. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include "prism_reader.h"

/* ---- budget (e()) ---- */
static double budget_deadline; /* 0 = disabled */
static double now_seconds(void) {
    struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec / 1e9;
}
void prism_budget_set(double seconds_from_now) {
    budget_deadline = seconds_from_now > 0 ? now_seconds() + seconds_from_now : 0;
}

/* ---- PrismFastDeadline / PrismOverallDeadline (0 = disabled, JS Infinity) ---- */
static double fast_deadline, overall_deadline;
double prism_now_seconds(void) { return now_seconds(); }
void prism_fast_deadline_set(double v) { fast_deadline = v; }
double prism_fast_deadline_get(void) { return fast_deadline; }
void prism_overall_deadline_set(double v) { overall_deadline = v; }
double prism_overall_deadline_get(void) { return overall_deadline; }
int prism_fast_deadline_hit(void) { return fast_deadline && now_seconds() > fast_deadline; }
static int budget_check(PrismErr *err) { /* e(): -1 throw when exceeded */
    if (budget_deadline && now_seconds() > budget_deadline) {
        if (err) { strcpy(err->stage, "budget"); strcpy(err->msg, "Image needs a clearer view. Processing limit reached."); }
        return -1;
    }
    return 0;
}

/* ---- PADK ---- */
static int PADK(int o) {
    uint32_t x = (uint32_t)((int32_t)(o + (int32_t)0x9e3779b9)) * (uint32_t)0x85ebca6b;
    x ^= x >> 13;
    x *= (uint32_t)0xc2b2ae35;
    x ^= x >> 16;
    return (int)(x & 255);
}

static int dA2(const PrismHeader *A, const float *r, int PK, PrismPayload *out, PrismErr *err);

/* ---- padVote ---- */
static int pad_vote(const PrismHeader *h, const float *st) { /* true default */
    if (!(h->length > 0)) return 1;
    PrismCapacity c; capacity_get(h->size, h->ecc, h->mode, &c);
    uint8_t by[8192];
    for (int i = 0; i < c.n; i++) {
        int v = 0;
        for (int k = 0; k < 8; k++) v = (v << 1) | (st[8 * i + k] < 0 ? 1 : 0);
        by[i] = (uint8_t)v;
    }
    int offs[32], a = 0, maxn = 0;
    for (int j = 0; j < c.n_blocks; j++) { offs[j] = a; a += c.blocks[j].k; if (c.blocks[j].n > maxn) maxn = c.blocks[j].n; }
    int at = 0, z = 0, q = 0;
    for (int p = 0; p < maxn; p++)
        for (int j = 0; j < c.n_blocks; j++) {
            const PrismBlock *b = &c.blocks[j];
            if (p < b->n) {
                if (p < b->k && offs[j] + p >= h->length + 4) {
                    int v = by[at];
                    if (v == 0) z++;
                    if (v == PADK(offs[j] + p)) q++;
                }
                at++;
            }
        }
    return q >= z;
}

/* ---- PLcd: data cells sorted center-distance desc (b = floor(sqrt(dx^2+dy^2)/3)), index asc tie ---- */
typedef struct { const PrismCell *c; int k; int b; } CdEnt;
static int cmp_cd(const void *pa, const void *pb) {
    const CdEnt *p = pa, *q = pb;
    if (p->b != q->b) return q->b - p->b;
    return p->k - q->k;
}

/* ---- RS candidate bookkeeping for dA2 ---- */
typedef struct { uint8_t data[256]; int corrected, erasures; double score; int seq; } RsCand;
typedef struct {
    int n, nsym, k, offset;
    uint8_t bytes[256]; float conf[256]; uint8_t masks[256];
    int order[256];
    RsCand cands[8]; int n_cands, cand_seq;
    uint8_t tried[128];
} RsBlock;

typedef struct {
    const PrismHeader *A;
    RsBlock *l; int n_blocks;
    long attempts;   /* h */
    long valid;      /* n */
    uint8_t *found;  /* payload bytes when CRC passes */
    int f_corrected, f_erasures;
    long crc_tried;  /* e */
} D2Ctx;

static void cand_push(RsBlock *e, const uint8_t *data, int corrected, int erasures, double score) {
    for (int i = 0; i < e->n_cands; i++) {
        if (!memcmp(e->cands[i].data, data, (size_t)e->k)) return; /* dedupe */
    }
    if (e->n_cands == 8) {
        /* JS push + sort + truncate to 8: keep only if it beats the worst */
        if (!(score < e->cands[7].score)) return;
    }
    RsCand *c = &e->cands[e->n_cands < 8 ? e->n_cands++ : 7];
    memcpy(c->data, data, (size_t)e->k);
    c->corrected = corrected; c->erasures = erasures; c->score = score; c->seq = e->cand_seq++;
    /* stable sort by score asc (insertion sort, ties keep earlier seq first) */
    for (int i = e->n_cands - 1; i > 0; i--) {
        if (e->cands[i].score < e->cands[i - 1].score) { RsCand tmp = e->cands[i]; e->cands[i] = e->cands[i - 1]; e->cands[i - 1] = tmp; }
        else break;
    }
}

/* utf-8 fatal validation (TextDecoder fatal:true) */
static int utf8_valid(const uint8_t *p, int n) {
    int i = 0;
    while (i < n) {
        uint8_t b = p[i];
        if (b < 0x80) { i++; continue; }
        int need; uint32_t minc, c;
        if ((b & 0xe0) == 0xc0) { need = 1; c = b & 0x1f; minc = 0x80; }
        else if ((b & 0xf0) == 0xe0) { need = 2; c = b & 0x0f; minc = 0x800; }
        else if ((b & 0xf8) == 0xf0) { need = 3; c = b & 0x07; minc = 0x10000; }
        else return 0;
        if (i + need >= n) return 0;
        for (int k = 1; k <= need; k++) {
            uint8_t cb = p[i + k];
            if ((cb & 0xc0) != 0x80) return 0;
            c = (c << 6) | (cb & 0x3f);
        }
        if (c < minc || c > 0x10ffff || (c >= 0xd800 && c <= 0xdfff)) return 0;
        i += need + 1;
    }
    return 1;
}

/* Q(): DFS over candidate combinations, CRC check, cap 1024 */
static void d2_dfs(D2Ctx *cx, int o, uint8_t *a, int na, int ic, int ig) {
    if (cx->found || cx->crc_tried >= 1024) return;
    if (o == cx->n_blocks) {
        cx->crc_tried++;
        int len = cx->A->length;
        uint32_t want = 0;
        for (int e = len; e < len + 4; e++) want = (want << 8) | a[e];
        if (crc32_bytes(a, (size_t)len) == want) {
            if (!cx->A->type && !utf8_valid(a, len)) return;
            cx->found = malloc((size_t)len);
            memcpy(cx->found, a, (size_t)len);
            cx->f_corrected = ic; cx->f_erasures = ig;
        }
        return;
    }
    RsBlock *b = &cx->l[o];
    for (int i = 0; i < b->n_cands; i++) {
        memcpy(a + na, b->cands[i].data, (size_t)b->k);
        d2_dfs(cx, o + 1, a, na + b->k, ic + b->cands[i].corrected, ig + b->cands[i].erasures);
        if (cx->found || cx->crc_tried >= 1024) return;
    }
}
static int d2_combine(D2Ctx *cx, uint8_t *work) { /* Q(): 1 when found */
    for (int i = 0; i < cx->n_blocks; i++) if (!cx->l[i].n_cands) return 0;
    d2_dfs(cx, 0, work, 0, 0, 0);
    return cx->found != NULL;
}

/* dA2 */
static int dA2_impl(const PrismHeader *A, const float *r, int PK, int z, PrismPayload *out, PrismErr *err) {
    PrismCapacity o; capacity_get(A->size, A->ecc, A->mode, &o);
    RsBlock *l = calloc((size_t)o.n_blocks, sizeof(RsBlock));
    D2Ctx cx = { .A = A, .l = l, .n_blocks = o.n_blocks };
    int I = 0;
    for (int bi = 0; bi < o.n_blocks; bi++) l[bi].n = o.blocks[bi].n, l[bi].nsym = o.blocks[bi].nsym, l[bi].k = o.blocks[bi].k;
    /* interleaved de-interleave in column order */
    int maxn = 0; for (int bi = 0; bi < o.n_blocks; bi++) if (l[bi].n > maxn) maxn = l[bi].n;
    /* assemble hard bytes + conf + masks per stream byte */
    uint8_t *ab = malloc((size_t)o.n); float *cf = malloc((size_t)o.n * sizeof(float)); uint8_t *mk = malloc((size_t)o.n);
    for (int i = 0; i < o.n; i++) {
        int e = 0; float t = 12;
        for (int k = 0; k < 8; k++) {
            float a = r[8 * i + k];
            e = (e << 1) | (a < 0 ? 1 : 0);
            if (a == 0) mk[i] |= 1 << (7 - k);
            if (fabsf(a) < t) t = fabsf(a);
        }
        ab[i] = (uint8_t)e; cf[i] = t;
    }
    for (int p = 0; p < maxn; p++)
        for (int bi = 0; bi < o.n_blocks; bi++)
            if (p < l[bi].n) { l[bi].bytes[p] = ab[I]; l[bi].conf[p] = cf[I]; l[bi].masks[p] = mk[I]; I++; }
    free(ab); free(cf); free(mk);
    int s = 0;
    for (int bi = 0; bi < o.n_blocks; bi++) {
        RsBlock *e = &l[bi];
        e->offset = s;
        for (int t = 0; t < e->k; t++)
            if (A->length > 0 && s + t >= A->length + 4) {
                e->bytes[t] = (uint8_t)(PK ? PADK(s + t) : 0);
                e->conf[t] = 12; e->masks[t] = 0;
            }
        s += e->k;
        for (int i = 0; i < e->n; i++) e->order[i] = i;
        /* stable sort by conf asc (insertion; JS sort stable) */
        for (int i = 1; i < e->n; i++) {
            int v = e->order[i], j = i - 1;
            while (j >= 0 && e->conf[e->order[j]] > e->conf[v]) { e->order[j + 1] = e->order[j]; j--; }
            e->order[j + 1] = v;
        }
    }
    uint8_t *work = malloc((size_t)o.k + 8);
    /* C(e, r) with padding verification inline */
    #define D2_TRY(e_, r_) do { \
        RsBlock *eb = (e_); int rc_ = (r_); \
        if (!eb->tried[rc_]) { \
            eb->tried[rc_] = 1; cx.attempts++; \
            uint8_t buf[256]; memcpy(buf, eb->bytes, (size_t)eb->n); \
            int eras[128]; for (int i = 0; i < rc_; i++) eras[i] = eb->order[i]; \
            const char *rerr = NULL; \
            int corr = rs_decode(buf, eb->n, eb->nsym, eras, rc_, &rerr); \
            if (corr >= 0) { \
                int padok = 1; \
                for (int t = 0; t < eb->k; t++) \
                    if (eb->offset + t >= A->length + 4 && (PK ? PADK(eb->offset + t) : 0) != buf[t]) { padok = 0; break; } \
                if (padok) { \
                    cx.valid++; \
                    double sc = 0; \
                    for (int i = 0; i < eb->n; i++) if (buf[i] != eb->bytes[i]) sc += 0.02 + eb->conf[i]; \
                    cand_push(eb, buf, corr, rc_, sc); \
                } \
            } \
        } \
    } while (0)

    if (z) { /* dA2Z: direct check only (erasures 0 per block), then combine */
        for (int bi = 0; bi < o.n_blocks; bi++) D2_TRY(&l[bi], 0);
        if (d2_combine(&cx, work)) goto done;
        free(work); free(l);
        strcpy(err->stage, "RS"); strcpy(err->msg, "Direct check did not pass");
        return -1;
    }
    /* ladder 1: 0, .25, .5, .75, 1 of nsym (deduped), break when candidates */
    for (int bi = 0; bi < o.n_blocks; bi++) {
        RsBlock *e = &l[bi];
        int prev = -1;
        for (int fi = 0; fi < 5; fi++) {
            /* JS Math.round: half up (toward +inf) */
            int v = (int)floor((double)e->nsym * ((double)fi / 4.0) + 0.5);
            if (v == prev) continue;
            prev = v;
            D2_TRY(e, v);
            if (e->n_cands) break;
        }
    }
    if (d2_combine(&cx, work)) goto done;
    /* ladder 2: 0..nsym step 2 */
    for (int bi = 0; bi < o.n_blocks; bi++) {
        RsBlock *e = &l[bi];
        for (int r = 0; r <= e->nsym; r += 2) D2_TRY(e, r);
    }
    if (d2_combine(&cx, work)) goto done;
    /* bit-erasure RS for small sizes */
    if (A->size <= 1) {
        for (int bi = 0; bi < o.n_blocks; bi++) {
            RsBlock *t = &l[bi];
            if (budget_check(err)) { free(l); free(work); return -1; }
            uint8_t rb[256]; const char *rerr = NULL;
            int corr = rs_recover_bits(t->bytes, t->masks, t->n, t->nsym, rb, &rerr);
            if (corr < 0) continue;
            int bad = 0;
            for (int e = 0; e < t->k; e++)
                if (t->offset + e >= A->length + 4 && (PK ? PADK(t->offset + e) : 0) != rb[e]) { bad = 1; break; }
            if (bad) continue;
            int dup = 0;
            for (int i = 0; i < t->n_cands; i++) if (!memcmp(t->cands[i].data, rb, (size_t)t->k)) { dup = 1; break; }
            if (!dup) {
                if (t->n_cands < 8) {
                    RsCand *c = &t->cands[t->n_cands++];
                    memcpy(c->data, rb, (size_t)t->k);
                    c->corrected = corr; c->erasures = 0; c->score = 0; c->seq = t->cand_seq++;
                    /* JS pushes WITHOUT re-sorting here */
                }
            }
        }
        if (d2_combine(&cx, work)) goto done;
    }
    free(work);
    int some_empty = 0;
    for (int bi = 0; bi < o.n_blocks; bi++) if (!l[bi].n_cands) some_empty = 1;
    free(l);
    if (some_empty) { strcpy(err->stage, "RS"); strcpy(err->msg, "Error correction could not recover this image"); }
    else { strcpy(err->stage, "CRC"); strcpy(err->msg, "Payload checksum did not pass"); }
    return -1;
done:;
    int len = A->length;
    out->bytes = cx.found; out->n_bytes = len;
    out->header = *A;
    out->corrected = cx.f_corrected; out->erasures = cx.f_erasures;
    if (!A->type) {
        out->text = malloc((size_t)len + 1);
        memcpy(out->text, cx.found, (size_t)len); out->text[len] = 0;
    } else out->text = NULL;
    free(l); free(work);
    return 0;
    #undef D2_TRY
}

/* dA0 */
static int dA0(const PrismHeader *A, const float *r, PrismPayload *out, PrismErr *err) {
    int t = pad_vote(A, r);
    PrismErr e1;
    if (!dA2(A, r, t, out, err)) return 0;
    e1 = *err;
    if (!dA2(A, r, !t, out, err)) return 0;
    *err = e1;
    return -1;
}

static int dA2(const PrismHeader *A, const float *r, int PK, PrismPayload *out, PrismErr *err) {
    return dA2_impl(A, r, PK, 0, out, err);
}
static int dA2Z(const PrismHeader *A, const float *r, int PK, PrismPayload *out, PrismErr *err) {
    return dA2_impl(A, r, PK, 1, out, err);
}

/* dAZ: padVote then dA2Z(+PK), on fail dA2Z(!PK), rethrow first error */
int prism_dAZ(const PrismHeader *A, const float *r, PrismPayload *out, PrismErr *err) {
    int t = pad_vote(A, r);
    PrismErr e1;
    if (!dA2Z(A, r, t, out, err)) return 0;
    e1 = *err;
    if (!dA2Z(A, r, !t, out, err)) return 0;
    *err = e1;
    return -1;
}

/* PLfb: center-distance reordered erasure fallback */
static int plfb(const PrismHeader *h, const float *st, PrismPayload *out, PrismErr *err) {
    const PrismLayout *l = layout_get(h->size);
    int N = l->n_data, m = h->mode ? 1 : 3;
    CdEnt *cd = malloc((size_t)N * sizeof(CdEnt));
    double cx = l->W / 2, cy = l->H / 2;
    for (int k = 0; k < N; k++) {
        double dx = l->data[k]->x - cx, dy = l->data[k]->y - cy;
        cd[k].c = l->data[k]; cd[k].k = k;
        cd[k].b = (int)floor(sqrt(dx * dx + dy * dy) / 3);
    }
    qsort(cd, (size_t)N, sizeof(CdEnt), cmp_cd);
    float *s2 = malloc((size_t)N * m * sizeof(float));
    for (int k = 0; k < N; k++) {
        int p = -1; /* l.pos: data-list position of this cell index */
        for (int i = 0; i < N; i++) if (l->data[i]->index == cd[k].c->index) { p = i; break; }
        for (int j = 0; j < m; j++) s2[k * m + j] = st[p * m + j];
    }
    int n1 = (int)floor((double)N * 0.12);
    double ga = 0, gc = 0; long gb = 0, gd = 0;
    for (int k = 0; k < N; k++) {
        double v = 0;
        for (int j = 0; j < m; j++) v += fabs((double)s2[k * m + j]);
        if (k >= N - n1) { ga += v; gb++; }
        else if (k < N / 2) { gc += v; gd++; }
    }
    if (ga / (double)gb > (0.9 * gc) / (double)gd) { free(cd); free(s2); strcpy(err->stage, "logo"); strcpy(err->msg, "center-distance gate"); return -1; }
    static const double fr[4] = {0.1, 0.18, 0.26, 0.34};
    PrismErr last = *err;
    for (int fi = 0; fi < 4; fi++) {
        float *s3 = malloc((size_t)N * m * sizeof(float));
        memcpy(s3, s2, (size_t)N * m * sizeof(float));
        for (int k = (int)floor((double)N * (1 - fr[fi])); k < N; k++)
            for (int j = 0; j < m; j++) s3[k * m + j] = 0;
        int rc = dA0(h, s3, out, err);
        free(s3);
        if (!rc) { free(cd); free(s2); return 0; }
        last = *err;
    }
    free(cd); free(s2);
    *err = last;
    return -1;
}

int prism_nologo = 0; /* globalThis.PRISM_NOLOGO */

/* dA */
int prism_decode_stream(const PrismHeader *h, const float *st, PrismPayload *out, PrismErr *err) {
    PrismErr e1;
    if (!dA0(h, st, out, err)) return 0;
    e1 = *err;
    if (!prism_nologo) {
        if (!plfb(h, st, out, err)) return 0;
    }
    *err = e1;
    return -1;
}

/* wA */
static int wA(const PrismClassify *A, const float *stream, PrismPayload *out, PrismErr *err) {
    PrismErr last; int have_last = 0;
    int nh = A->n_headers ? A->n_headers : 1;
    for (int ri = 0; ri < nh; ri++) {
        const PrismHeader *r = A->n_headers ? &A->headers[ri] : &A->header;
        if (budget_check(err)) return -1;
        for (int o = 0; o < 2; o++) {
            const float *a = stream;
            float *white = NULL;
            if (o) {
                prism_rng g; rng_seed(&g, 49374);
                white = malloc((size_t)A->n_stream * sizeof(float));
                for (int i = 0; i < A->n_stream; i++) white[i] = rng_next(&g) < 0.5 ? -stream[i] : stream[i];
                a = white;
            }
            int rc = prism_decode_stream(r, a, out, err);
            free(white);
            if (!rc) { out->variant = o ? "generator-whitened" : "original"; return 0; }
            last = *err; have_last = 1;
        }
    }
    if (have_last) *err = last;
    else { strcpy(err->stage, "header"); strcpy(err->msg, "Header checksum did not pass"); }
    return -1;
}

/* mA */
int prism_decode_class(const PrismClassify *A, PrismPayload *out, PrismErr *err) {
    if (A->mix_decoded) { /* deep copy: caller owns out (JS shares the object) */
        *out = *A->mix_decoded;
        out->bytes = malloc((size_t)out->n_bytes); memcpy(out->bytes, A->mix_decoded->bytes, (size_t)out->n_bytes);
        out->text = A->mix_decoded->text ? strdup(A->mix_decoded->text) : NULL;
        return 0;
    }
    PrismErr t;
    if (!wA(A, A->stream, out, &t)) return 0;
    /* glare-sample retry */
    if (!A->n_glare || A->known_match < 0.85) { *err = t; goto outer; }
    if (budget_check(err)) return -1;
    {
        float *r = malloc((size_t)A->n_stream * sizeof(float));
        memcpy(r, A->stream, (size_t)A->n_stream * sizeof(float));
        for (int i = 0; i < A->n_glare; i++) {
            double llr[3];
            llr_bits(A->glare_samples[i].cv, 0, A->sigma, 0, llr);
            for (int j = 0; j < 3; j++) {
                int at = A->glare_samples[i].at + j;
                if (at >= 0 && at < A->n_stream) r[at] = (float)(0.001 * llr[j]);
            }
        }
        int rc = wA(A, r, out, &t);
        free(r);
        if (!rc) return 0;
    }
outer:
    if (!A->n_ext_glare || A->known_match < 0.85) { *err = t; return -1; }
    if (budget_check(err)) return -1;
    {
        float *r = malloc((size_t)A->n_stream * sizeof(float));
        memcpy(r, A->stream, (size_t)A->n_stream * sizeof(float));
        for (int i = 0; i < A->n_ext_glare; i++)
            for (int j = 0; j < 3; j++) {
                int at = A->ext_glare[i] + j;
                if (at >= 0 && at < A->n_stream) r[at] = 0;
            }
        int rc = wA(A, r, out, &t);
        free(r);
        if (!rc) return 0;
    }
    *err = t;
    return -1;
}

void payload_free(PrismPayload *p) {
    free(p->bytes); free(p->text);
    p->bytes = NULL; p->text = NULL;
}
