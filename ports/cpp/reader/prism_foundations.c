#include "prism_reader.h"
#include <string.h>
#include <math.h>
#include <stdlib.h>

/* ================= GF(256) ================= */
static uint8_t EXP[512], LOG[256];
const uint8_t *gf_exp_table = EXP;
const uint8_t *gf_log_table = LOG;
static int gf_ready = 0;
static void gf_init(void) {
    if (gf_ready) return;
    int Q = 1;
    for (int A = 0; A < 255; A++) {
        EXP[A] = (uint8_t)Q; LOG[Q] = (uint8_t)A; Q <<= 1; if (Q & 256) Q ^= 285;
    }
    for (int A = 255; A < 512; A++) EXP[A] = EXP[A - 255];
    gf_ready = 1;
}
uint8_t gf_mul(uint8_t A, uint8_t e) { gf_init(); return (A && e) ? EXP[LOG[A] + LOG[e]] : 0; }
uint8_t gf_div(uint8_t A, uint8_t e) { gf_init(); return A ? EXP[(LOG[A] + 255 - LOG[e]) % 255] : 0; }
uint8_t gf_peval(const uint8_t *p, int n, uint8_t x) {
    uint8_t t = 0;
    for (int r = n - 1; r >= 0; r--) t = gf_mul(t, x) ^ p[r];
    return t;
}
void gf_poly_mul(const uint8_t *a, int na, const uint8_t *b, int nb, uint8_t *out) {
    for (int r = 0; r < na; r++)
        for (int o = 0; o < nb; o++) out[r + o] ^= gf_mul(a[r], b[o]);
}

/* generator polynomial cache: gen[e] has e+1 coeffs */
static uint8_t gen_cache[65][66];
static int gen_done[65];
static const uint8_t *rs_gen(int e) {
    gf_init();
    if (gen_done[e]) return gen_cache[e];
    uint8_t cur[66] = {1}, nxt[66];
    int nc = 1;
    for (int A = 0; A < e; A++) {
        memset(nxt, 0, nc + 1);
        uint8_t f2[2] = {1, EXP[A]};
        gf_poly_mul(cur, nc, f2, 2, nxt);
        memcpy(cur, nxt, nc + 1); nc++;
    }
    memcpy(gen_cache[e], cur, nc);
    gen_done[e] = 1;
    return gen_cache[e];
}
void rs_encode(const uint8_t *msg, int len, int e, uint8_t *out) {
    const uint8_t *g = rs_gen(e);
    memset(out, 0, len + e);
    memcpy(out, msg, len);
    for (int i = 0; i < len; i++) {
        uint8_t A = out[i];
        if (A) for (int o = 1; o <= e; o++) out[i + o] ^= gf_mul(g[o], A);
    }
    memcpy(out, msg, len);
}
void rs_syndromes(const uint8_t *cw, int len, int e, uint8_t *out) {
    gf_init();
    for (int r = 0; r < e; r++) {
        uint8_t acc = 0;
        for (int t = 0; t < len; t++) acc = gf_mul(acc, EXP[r]) ^ cw[t];
        out[r] = acc;
    }
}

/* Berlekamp-Massey on Forney syndromes i[0..ni); writes locator (len r+1) into out, returns r */
static int rs_bm(const uint8_t *i, int ni, uint8_t *out) {
    uint8_t e2[130] = {0}, t2[130] = {0};
    e2[0] = t2[0] = 1;
    int r = 0, o = 1;
    uint8_t a = 1;
    for (int i2 = 0; i2 < ni; i2++) {
        uint8_t g = i[i2];
        for (int t = 1; t <= r; t++) g ^= gf_mul(e2[t], i[i2 - t]);
        if (!g) { o++; continue; }
        uint8_t l[130]; memcpy(l, e2, sizeof(e2));
        uint8_t I = gf_div(g, a);
        for (int A = 0; A + o < ni + 1; A++) e2[A + o] ^= gf_mul(I, t2[A]);
        if (2 * r <= i2) { r = i2 + 1 - r; memcpy(t2, l, sizeof(t2)); a = g; o = 1; }
        else o++;
    }
    memcpy(out, e2, r + 1);
    return r;
}

int rs_decode(uint8_t *r, int n, int e, const int *eras, int n_eras, const char **err) {
    static const char *msg;
    gf_init();
    uint8_t o[130];
    rs_syndromes(r, n, e, o);
    int allzero = 1;
    for (int i = 0; i < e; i++) if (o[i]) { allzero = 0; break; }
    if (allzero) return 0;
    if (n_eras > e) { msg = "Too many erasures"; goto fail; }
    uint8_t a[130]; int na = 1; a[0] = 1;
    uint8_t i_[130]; int ni = e;
    memcpy(i_, o, e);
    for (int q = 0; q < n_eras; q++) {
        int A = eras[q];
        if (A < 0 || A >= n) { msg = "Erasure index"; goto fail; }
        uint8_t er = EXP[n - 1 - A];
        uint8_t f2[2] = {1, er}, nxt[130] = {0};
        gf_poly_mul(a, na, f2, 2, nxt);
        memcpy(a, nxt, na + 1); na++;
        for (int A2 = 0; A2 < ni - 1; A2++) i_[A2] = gf_mul(i_[A2], er) ^ i_[A2 + 1];
        ni--;
    }
    uint8_t g[130];
    int deg = rs_bm(i_, ni, g);
    if (2 * deg + n_eras > e) { msg = "RS correction limit"; goto fail; }
    uint8_t l[300] = {0}; /* l = c(a, g) */
    gf_poly_mul(a, na, g, deg + 1, l);
    int nl = na + deg;
    int I[300], nI = 0;
    for (int A = 0; A < n; A++) {
        int ev = n - 1 - A;
        if (0 == gf_peval(l, nl, EXP[(255 - ev) % 255])) I[nI++] = A;
    }
    if (nI != nl - 1) { msg = "RS roots"; goto fail; }
    uint8_t h2[300] = {0}; /* c(o, l).slice(0, e) */
    {
        uint8_t tmp[400] = {0};
        gf_poly_mul(o, e, l, nl, tmp);
        memcpy(h2, tmp, e < (int)sizeof(tmp) ? e : (int)sizeof(tmp));
    }
    uint8_t dv[300]; int ndv = nl - 1 > 1 ? nl - 1 : 1;
    memset(dv, 0, sizeof(dv));
    for (int A = 1; A < nl; A += 2) dv[A - 1] = l[A];
    for (int q = 0; q < nI; q++) {
        int A = I[q];
        int ev = n - 1 - A;
        uint8_t t_ = EXP[ev], o_ = EXP[(255 - ev) % 255];
        uint8_t num = gf_mul(t_, gf_peval(h2, e, o_));
        uint8_t den = gf_peval(dv, ndv, o_);
        if (!den) { msg = "GF division by zero"; goto fail; }
        r[A] ^= gf_div(num, den);
    }
    rs_syndromes(r, n, e, o);
    for (int i = 0; i < e; i++) if (o[i]) { msg = "RS syndrome check"; goto fail; }
    return nI;
fail:
    if (err) *err = msg;
    return -1;
}

int rs_recover_bits(const uint8_t *A, const uint8_t *mask, int n, int t, uint8_t *out, const char **err) {
    static const char *msg;
    gf_init();
    uint8_t o[600];
    memcpy(o, A, n);
    struct { int p, bit; } a[2100];
    int ni = 0;
    for (int i = 0; i < n; i++) {
        o[i] &= ~mask[i];
        for (int e = 0; e < 8; e++) if (mask[i] & (1 << e)) { a[ni].p = i; a[ni].bit = e; ni++; }
    }
    int limit = 8 * t < 512 ? 8 * t : 512;
    if (!ni || ni > limit) { msg = "Bit erasure count"; goto fail; }
    int rows = 8 * t;
    int W = (ni + 1 + 31) / 32;
    uint32_t *g = calloc((size_t)rows * W, 4);
    uint8_t l[130];
    rs_syndromes(o, n, t, l);
    for (int A2 = 0; A2 < t; A2++) {
        for (int e = 0; e < 8; e++)
            if (l[A2] & (1 << e)) g[(8 * A2 + e) * W + (ni >> 5)] |= 1u << (31 & ni);
        for (int e = 0; e < ni; e++) {
            uint8_t coef = gf_mul((uint8_t)(1 << a[e].bit), EXP[(A2 * (n - 1 - a[e].p)) % 255]);
            for (int r2 = 0; r2 < 8; r2++)
                if (coef & (1 << r2)) g[(8 * A2 + r2) * W + (e >> 5)] |= 1u << (31 & e);
        }
    }
    int I = 0, h[520];
    for (int A2 = 0; A2 < ni; A2++) {
        int t2 = I;
        for (; t2 < rows && !((g[t2 * W + (A2 >> 5)] >> (31 & A2)) & 1);) t2++;
        if (t2 == rows) { free(g); msg = "Ambiguous bit erasures"; goto fail; }
        for (int w = 0; w < W; w++) { uint32_t tmp = g[t2 * W + w]; g[t2 * W + w] = g[I * W + w]; g[I * W + w] = tmp; }
        for (int e2 = I + 1; e2 < rows; e2++)
            if ((g[e2 * W + (A2 >> 5)] >> (31 & A2)) & 1)
                for (int w = A2 >> 5; w < W; w++) g[e2 * W + w] ^= g[I * W + w];
        h[I] = A2; I++;
    }
    for (int A2 = I; A2 < rows; A2++)
        if ((g[A2 * W + (ni >> 5)] >> (31 & ni)) & 1) { free(g); msg = "Inconsistent bit erasures"; goto fail; }
    uint8_t n_[520] = {0};
    for (int A2 = I - 1; A2 >= 0; A2--) {
        int e = h[A2];
        int t2 = (g[A2 * W + (ni >> 5)] >> (31 & ni)) & 1;
        for (int r2 = e + 1; r2 < ni; r2++)
            if ((g[A2 * W + (r2 >> 5)] >> (31 & r2)) & 1) t2 ^= n_[r2];
        n_[e] = (uint8_t)t2;
    }
    free(g);
    for (int A2 = 0; A2 < ni; A2++) if (n_[A2]) o[a[A2].p] |= (uint8_t)(1 << a[A2].bit);
    rs_syndromes(o, n, t, l);
    for (int i = 0; i < t; i++) if (l[i]) { msg = "Bit erasure syndrome check"; goto fail; }
    memcpy(out, o, n);
    int corr = 0;
    for (int i = 0; i < n; i++) if (o[i] != A[i]) corr++;
    return corr;
fail:
    if (err) *err = msg;
    return -1;
}

/* ================= rng ================= */
void rng_seed(prism_rng *r, uint32_t seed) { r->s = seed; }
static int32_t imul32(int32_t a, int32_t b) { return (int32_t)((uint32_t)a * (uint32_t)b); }
double rng_next(prism_rng *r) {
    int32_t A = (int32_t)r->s;
    A = (int32_t)((uint32_t)A + 1831565813u);
    r->s = (uint32_t)A;
    int32_t e = imul32(A ^ (int32_t)((uint32_t)A >> 15), 1 | A);
    e = (int32_t)((uint32_t)(e + imul32(e ^ (int32_t)((uint32_t)e >> 7), 61 | e)) ^ (uint32_t)e);
    return (double)((uint32_t)(e ^ (int32_t)((uint32_t)e >> 14))) / 4294967296.0;
}

/* ================= crc ================= */
static uint32_t CRC32T[256];
static int crc_ready = 0;
static void crc_init(void) {
    if (crc_ready) return;
    for (int e = 0; e < 256; e++) {
        uint32_t v = (uint32_t)e;
        for (int A = 0; A < 8; A++) v = (v & 1) ? (3988292384u ^ (v >> 1)) : (v >> 1);
        CRC32T[e] = v;
    }
    crc_ready = 1;
}
uint32_t crc32_bytes(const uint8_t *p, size_t n) {
    crc_init();
    uint32_t e = 4294967295u;
    for (size_t t = 0; t < n; t++) e = CRC32T[255 & (e ^ p[t])] ^ (e >> 8);
    return (4294967295u ^ e);
}
int crc4_bits(const uint8_t *bits, int n) {
    int e = 0;
    for (int t = 0; t < n; t++) {
        int A = ((e >> 3) & 1) ^ bits[t];
        e = (e << 1) & 15;
        if (A) e ^= 3;
    }
    return e;
}
void bits_push(uint8_t *bits, int *n, uint32_t v, int nbits) {
    for (int r = nbits - 1; r >= 0; r--) bits[(*n)++] = (uint8_t)((v >> r) & 1);
}

/* ================= layout / capacity / header ================= */
const int PRISM_SIZES[6][2] = {{21, 24}, {29, 33}, {41, 47}, {57, 66}, {81, 94}, {113, 130}};

static PrismLayout LAY[6];
static int lay_done[6];
const PrismLayout *layout_get(int size) {
    if (lay_done[size]) return &LAY[size];
    PrismLayout *L = &LAY[size];
    int C = PRISM_SIZES[size][0], R = PRISM_SIZES[size][1];
    const double r = PRISM_SQRT3;
    int n = C * R;
    L->cells = calloc(n, sizeof(PrismCell));
    L->n_cells = n;
    PrismCell **scan_data = malloc(n * sizeof(PrismCell *));
    int n_scan = 0, n_known = 0;
    for (int A = 0; A < R; A++)
        for (int a = 0; a < C; a++) {
            PrismCell *s = &L->cells[A * C + a];
            int role = ROLE_DATA, sym = -1;
            double h2 = (a - 2) / 5.0, n2 = (A - 2) / 5.0;
            if (A <= 2 && a <= 2) { role = ROLE_GAP; sym = 8; }
            else if (0 == A || A == R - 1 || 0 == a || a == C - 1) { role = ROLE_RING; sym = (5 * A + 3 * a) % 8; }
            else if (a % 5 == 2 && A % 5 == 2) { role = ROLE_PILOT; sym = (2 * (int)h2 + 3 * (int)n2) % 9; }
            s->i = a; s->j = A;
            s->x = r * (a + 0.5 + 0.5 * (1 & A));
            s->y = 1 + 1.5 * A;
            s->role = role; s->symbol = sym; s->pi = h2; s->pj = n2;
            s->index = A * C + a; s->header = -1;
            if (role == ROLE_DATA) scan_data[n_scan++] = s;
            else if (role != ROLE_GAP) n_known++;
        }
    L->headers = malloc(72 * sizeof(PrismCell *));
    L->n_headers = 72;
    for (int A = 0; A < 72; A++) {
        PrismCell *e = scan_data[(int)floor(((A + 0.5) * n_scan) / 72.0)];
        e->role = ROLE_HEADER; e->header = A;
        L->headers[A] = e;
    }
    int n_data = 0;
    for (int q = 0; q < n_scan; q++) if (scan_data[q]->role == ROLE_DATA) n_data++;
    L->data = malloc(n_data * sizeof(PrismCell *));
    L->n_data = n_data;
    n_data = 0;
    for (int q = 0; q < n_scan; q++) if (scan_data[q]->role == ROLE_DATA) L->data[n_data++] = scan_data[q];
    /* Fisher-Yates with rng(24301 ^ size) */
    prism_rng rng; rng_seed(&rng, (uint32_t)(24301 ^ size));
    for (int A = L->n_data - 1; A > 0; A--) {
        int e = (int)floor(rng_next(&rng) * (A + 1));
        PrismCell *tmp = L->data[A]; L->data[A] = L->data[e]; L->data[e] = tmp;
    }
    L->known = malloc(n_known * sizeof(PrismCell *));
    L->n_known = n_known;
    n_known = 0;
    for (int A = 0; A < R; A++)
        for (int a = 0; a < C; a++) {
            PrismCell *s = &L->cells[A * C + a];
            if (s->role == ROLE_RING || s->role == ROLE_PILOT) L->known[n_known++] = s;
        }
    free(scan_data);
    L->size = size; L->C = C; L->R = R;
    L->W = r * (C + 0.5);
    L->H = 2 + 1.5 * (R - 1);
    lay_done[size] = 1;
    return L;
}

void capacity_get(int size, int ecc, int mode, PrismCapacity *out) {
    const PrismLayout *L = layout_get(size);
    static const double FRAC[4] = {0.1, 0.2, 0.3, 0.4};
    int o = (int)floor((L->n_data * (mode ? 1 : 3)) / 8.0);
    int a = (o + 254) / 255;
    out->n = o; out->n_blocks = a; out->k = 0;
    for (int A = 0; A < a; A++) {
        int t = o / a + (A < o % a ? 1 : 0);
        int ns = 2 * (int)floor(t * FRAC[ecc] / 2.0 + 0.5);
        if (ns < 4) ns = 4;
        out->blocks[A].n = t; out->blocks[A].nsym = ns; out->blocks[A].k = t - ns;
        out->k += t - ns;
    }
    out->payload = out->k - 4 > 0 ? out->k - 4 : 0;
}

void header_bits(int size, int ecc, int mode, int type, int len, uint8_t out[24]) {
    int n = 0;
    bits_push(out, &n, (uint32_t)size, 3);
    bits_push(out, &n, (uint32_t)ecc, 2);
    bits_push(out, &n, (uint32_t)mode, 1);
    bits_push(out, &n, (uint32_t)type, 1);
    bits_push(out, &n, (uint32_t)len, 13);
    int c = crc4_bits(out, n);
    bits_push(out, &n, (uint32_t)c, 4);
}
