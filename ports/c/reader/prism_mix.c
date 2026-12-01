/* prism_mix.c - C port of the worker palette-mixing layer (Build 136):
 * mixFit, mixRecover, mixDirect, mixAlternate.
 * mixFit/mixRecover/mixDirect are pure double math: bit-exact vs the worker.
 * mixAlternate is reproduced in software (exact polygon-area AA + bilinear
 * 4x downscale), validated against captured browser output within ~4 luma on
 * AA edge pixels; see the implementation comment below.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "prism_reader.h"
#include "prism_jsmath.h"

static const char *MIX_HEX[9] = {"#1B1B1B", "#2E5BFF", "#00B8D9", "#2DB35A", "#F5C518", "#F77F00", "#D7263D", "#B5179E", "#FFFFFF"};

static int hex_byte(const char *h, int off) { /* parseInt(h.slice(off, off+2), 16) */
    int v = 0;
    for (int i = 0; i < 2; i++) {
        char c = h[off + i]; int d;
        if (c >= '0' && c <= '9') d = c - '0';
        else if (c >= 'a' && c <= 'f') d = c - 'a' + 10;
        else d = c - 'A' + 10;
        v = v * 16 + d;
    }
    return v;
}

static double mj_round(double x) { return floor(x + 0.5); } /* JS Math.round (ties toward +inf) */

/* v offsets: [[0,0], [0.45*cos(k*PI/3), 0.45*sin(k*PI/3)] for k=0..5] */
static void mix_offsets(double v[7][2]) {
    v[0][0] = 0; v[0][1] = 0;
    for (int k = 0; k < 6; k++) {
        v[k + 1][0] = 0.45 * js_cos((double)k * M_PI / 3);
        v[k + 1][1] = 0.45 * js_sin((double)k * M_PI / 3);
    }
}

/* ---------------- mixFit ---------------- */
double *prism_mix_fit(const PrismFrame *A, const double H[8], const PrismLayout *L) {
    const uint8_t *d = A->image;
    int W = A->w, Ht = A->h;
    double base[8]; memcpy(base, H, sizeof base);
    double pal[9];
    for (int s = 0; s < 9; s++) {
        int r = hex_byte(MIX_HEX[s], 1), g = hex_byte(MIX_HEX[s], 3), b = hex_byte(MIX_HEX[s], 5);
        pal[s] = 0.299 * r + 0.587 * g + 0.114 * b;
    }
    double v[7][2]; mix_offsets(v);
    /* known = ring|pilot */
    int nk = 0;
    for (int i = 0; i < L->n_known; i++) { const char *r = NULL; (void)r; nk++; } /* L->known is ring+pilot already */
    (void)nk;
    const int n_known = L->n_known;

    /* candidate(p) */
    #define CAND(p_, h_) do { \
        memcpy(h_, base, 8 * sizeof(double)); \
        h_[2] += (p_)[0]; h_[5] += (p_)[1]; \
        h_[0] *= 1 + (p_)[2]; h_[4] *= 1 + (p_)[3]; \
        h_[1] += (p_)[4]; h_[3] += (p_)[5]; \
    } while (0)

    /* lum(x, y): bilinear luma on the original rgba */
    #define LUM(xx_, yy_, out_) do { \
        double x_ = (xx_), y_ = (yy_); \
        int xi_ = (int)floor(x_), yi_ = (int)floor(y_); \
        double fx_ = x_ - xi_, fy_ = y_ - yi_; \
        if (xi_ < 0 || yi_ < 0 || xi_ >= W - 1 || yi_ >= Ht - 1) *(out_) = 255; \
        else { \
            double val_ = 0; \
            for (int dy_ = 0; dy_ < 2; dy_++) for (int dx_ = 0; dx_ < 2; dx_++) { \
                int q_ = ((yi_ + dy_) * W + xi_ + dx_) * 4; \
                val_ += (0.299 * d[q_] + 0.587 * d[q_ + 1] + 0.114 * d[q_ + 2]) * (dx_ ? fx_ : 1 - fx_) * (dy_ ? fy_ : 1 - fy_); \
            } \
            *(out_) = val_; \
        } \
    } while (0)

    /* loss(p) */
    #define LOSS(p_, out_) do { \
        double h_[8]; CAND(p_, h_); \
        PrismMap mm_; memset(&mm_, 0, sizeof mm_); memcpy(mm_.h, h_, 64); \
        double sum_ = 0; \
        for (int ki_ = 0; ki_ < n_known; ki_++) { \
            const PrismCell *c_ = L->known[ki_]; \
            for (int oi_ = 0; oi_ < 7; oi_++) { \
                double qx_, qy_; map_point(&mm_, c_->x + v[oi_][0], c_->y + v[oi_][1], &qx_, &qy_); \
                double lv_; LUM(qx_, qy_, &lv_); \
                double err_ = lv_ - pal[c_->symbol]; \
                sum_ += err_ * err_ < 2500 ? err_ * err_ : 2500; \
            } \
        } \
        *(out_) = sum_; \
    } while (0)

    double p[6] = {0, 0, 0, 0, 0, 0};
    double sc[6] = {1, 1, 1 / L->W, 1 / L->H, 1 / L->H, 1 / L->W};
    double best; LOSS(p, &best);
    static const double steps[5] = {0.8, 0.4, 0.2, 0.1, 0.05};
    for (int si = 0; si < 5; si++)
        for (int it = 0; it < 4; it++) {
            int changed = 0;
            for (int k = 0; k < 6; k++) {
                double bk = p[k];
                for (int sg = 0; sg < 2; sg++) {
                    double q[6]; memcpy(q, p, sizeof q);
                    q[k] += (sg ? 1.0 : -1.0) * steps[si] * sc[k];
                    double ls; LOSS(q, &ls);
                    if (ls < best) { best = ls; bk = q[k]; changed = 1; }
                }
                p[k] = bk;
            }
            if (!changed) break;
        }
    double *out = malloc(8 * sizeof(double));
    CAND(p, out);
    #undef LOSS
    #undef LUM
    #undef CAND
    return out;
}

/* ---------------- mixRecover ---------------- */
/* insertion-ordered (n, wt) row, JS Map semantics */
typedef struct { int n; double wt; } RowEnt;
typedef struct { RowEnt *e; int n, cap; } MixRow;
static void row_add(MixRow *r, int n, double wt) { /* row.set(n, (row.get(n)||0)+wt) */
    for (int i = 0; i < r->n; i++) if (r->e[i].n == n) { r->e[i].wt += wt; return; }
    if (r->n == r->cap) { r->cap = r->cap ? r->cap * 2 : 8; r->e = realloc(r->e, (size_t)r->cap * sizeof(RowEnt)); }
    r->e[r->n].n = n; r->e[r->n].wt = wt; r->n++;
}

static int mix_symbols_valid; /* globalThis.__mixSymbols: sticky once set */
PrismPayload *prism_mix_recover(const PrismFrame *A, const double h[8], const PrismLayout *L, int *symbols_out) {
    const uint8_t *d = A->image;
    int W = A->w, H = A->h;
    double pitch = js_hypot2(h[0], h[3]) * sqrt(3);
    if (pitch < 1 || pitch > 4.5) return NULL;
    int N = L->n_cells;
    double pal[9][3];
    for (int s = 0; s < 9; s++) {
        double r = hex_byte(MIX_HEX[s], 1), g = hex_byte(MIX_HEX[s], 3), b = hex_byte(MIX_HEX[s], 5);
        pal[s][0] = 0.299 * r + 0.587 * g + 0.114 * b;
        pal[s][1] = 128 - 0.168736 * r - 0.331264 * g + 0.5 * b;
        pal[s][2] = 128 + 0.5 * r - 0.418688 * g - 0.081312 * b;
    }
    PrismMap mm; memset(&mm, 0, sizeof mm); memcpy(mm.h, h, 64);
    double minx = 1e30, miny = 1e30, maxx = -1e30, maxy = -1e30;
    for (int i = 0; i < N; i++) {
        double px, py; map_point(&mm, L->cells[i].x, L->cells[i].y, &px, &py);
        if (px < minx) minx = px; if (px > maxx) maxx = px;
        if (py < miny) miny = py; if (py > maxy) maxy = py;
    }
    int x0 = (int)fmax(0, floor(minx - 6)), y0 = (int)fmax(0, floor(miny - 6));
    int x1 = (int)fmin(W, ceil(maxx + 8)), y1 = (int)fmin(H, ceil(maxy + 8));
    x0 -= x0 % 2; y0 -= y0 % 2; x1 -= x1 % 2; y1 -= y1 % 2;
    int w = x1 - x0, ht = y1 - y0;
    long M = (long)w * ht;
    if (M <= 0 || M > 50000) return NULL;
    double a = h[0], b = h[1], c = h[2], dd = h[3], ee = h[4], f = h[5], g = h[6], hh = h[7];
    double inv[9] = {
        ee - f * hh, c * hh - b, b * f - c * ee,
        f * g - dd, a - c * g, c * dd - a * f,
        dd * hh - ee * g, b * dd - a * hh, a * ee - b * dd,
    };
    double *obs[3];
    for (int ch = 0; ch < 3; ch++) obs[ch] = malloc((size_t)M * sizeof(double));
    MixRow *rows = calloc((size_t)M, sizeof(MixRow));
    double S3 = sqrt(3);
    for (int y = 0; y < ht; y++)
        for (int x = 0; x < w; x++) {
            int ix = x + x0, iy = y + y0;
            long k = (long)y * w + x;
            int q = (iy * W + ix) * 4;
            double r = d[q], gg = d[q + 1], bb = d[q + 2];
            obs[0][k] = 0.299 * r + 0.587 * gg + 0.114 * bb;
            obs[1][k] = 128 - 0.168736 * r - 0.331264 * gg + 0.5 * bb;
            obs[2][k] = 128 + 0.5 * r - 0.418688 * gg - 0.081312 * bb;
            double z = inv[6] * ix + inv[7] * iy + inv[8];
            double u = (inv[0] * ix + inv[1] * iy + inv[2]) / z;
            double vv = (inv[3] * ix + inv[4] * iy + inv[5]) / z;
            double tx = (u + 3 * S3) * 10, ty = (vv + 3 * S3) * 10;
            int ux = (int)floor(tx), vy = (int)floor(ty);
            double fx = tx - ux, fy = ty - vy;
            static const int tap[4][2] = {{0, 0}, {1, 0}, {0, 1}, {1, 1}};
            MixRow *row = &rows[k];
            for (int t = 0; t < 4; t++) {
                int dx = tap[t][0], dy = tap[t][1];
                double wt = (dx ? fx : 1 - fx) * (dy ? fy : 1 - fy);
                for (int sy = 0; sy < 4; sy++)
                    for (int sx = 0; sx < 4; sx++) {
                        double uu = (ux + dx + (sx + 0.5) / 4) / 10 - 3 * S3;
                        double v2 = (vy + dy + (sy + 0.5) / 4) / 10 - 3 * S3;
                        int jr = (int)mj_round((v2 - 1) / 1.5);
                        int n = N;
                        for (int j = jr - 1; j <= jr + 1; j++) {
                            int ii = (int)mj_round(uu / S3 - 0.5 - 0.5 * (j & 1));
                            if (ii < 0 || ii >= L->C || j < 0 || j >= L->R) continue;
                            double hx = fabs(uu - S3 * (ii + 0.5 + 0.5 * (j & 1)));
                            double hy = fabs(v2 - 1 - 1.5 * j);
                            if (hx <= (1.03 * S3) / 2 && hy <= 1.03 - hx / S3)
                                n = (int)fmax(n == N ? -1 : n, (double)(j * L->C + ii));
                        }
                        row_add(row, n, wt / 16);
                    }
            }
        }
    /* chroma rows */
    MixRow *chrom = calloc((size_t)M, sizeof(MixRow));
    for (int y = 0; y < ht; y++)
        for (int x = 0; x < w; x++) {
            MixRow *row = &chrom[(long)y * w + x];
            for (int ky_ = 0; ky_ < 2; ky_++) {
                int ky = ky_ == 0 ? y >> 1 : (y >> 1) + (y % 2 ? 1 : -1);
                int kymax = (ht >> 1) - 1;
                if (ky < 0) ky = 0; if (ky > kymax) ky = kymax;
                double wy = ky_ == 0 ? 0.75 : 0.25;
                for (int kx_ = 0; kx_ < 2; kx_++) {
                    int kx = kx_ == 0 ? x >> 1 : (x >> 1) + (x % 2 ? 1 : -1);
                    int kxmax = (w >> 1) - 1;
                    if (kx < 0) kx = 0; if (kx > kxmax) kx = kxmax;
                    double wx = kx_ == 0 ? 0.75 : 0.25;
                    for (int oy = 0; oy < 2; oy++)
                        for (int ox = 0; ox < 2; ox++) {
                            MixRow *src = &rows[(long)(ky * 2 + oy) * w + kx * 2 + ox];
                            for (int i = 0; i < src->n; i++)
                                row_add(row, src->e[i].n, src->e[i].wt * wy * wx * 0.25);
                        }
                }
            }
        }
    /* known / symbols / X */
    int *known = malloc((size_t)(N + 1) * sizeof(int));
    int *symbols = malloc((size_t)(N + 1) * sizeof(int));
    for (int i = 0; i < N; i++) {
        int rl = L->cells[i].role;
        known[i] = (rl == ROLE_RING || rl == ROLE_PILOT || rl == ROLE_GAP);
        symbols[i] = known[i] ? L->cells[i].symbol : 0;
    }
    known[N] = 1; symbols[N] = 8;
    int *unknown = malloc((size_t)N * sizeof(int)); int n_unknown = 0;
    for (int k = 0; k < N; k++) if (!known[k]) unknown[n_unknown++] = k;
    double (*X)[3] = malloc((size_t)(N + 1) * sizeof *X);
    for (int k = 0; k <= N; k++) memcpy(X[k], pal[symbols[k]], 3 * sizeof(double));
    /* per-channel CG */
    RowEnt **col = calloc((size_t)(N + 1), sizeof(RowEnt *));
    int *coln = calloc((size_t)(N + 1), sizeof(int)), *colcap = calloc((size_t)(N + 1), sizeof(int));
    double **resid = malloc(3 * sizeof(double *));
    MixRow *mats[3] = {rows, chrom, chrom};
    /* links = col per channel (same structure, rebuilt per ch like JS) */
    RowEnt ***links = malloc(3 * sizeof(RowEnt **));
    int **linkn = malloc(3 * sizeof(int *));
    for (int ch = 0; ch < 3; ch++) {
        MixRow *mat = mats[ch];
        for (int n = 0; n <= N; n++) { coln[n] = 0; }
        double *rhs = malloc((size_t)M * sizeof(double));
        memcpy(rhs, obs[ch], (size_t)M * sizeof(double));
        for (long r = 0; r < M; r++)
            for (int i = 0; i < mat[r].n; i++) {
                int n = mat[r].e[i].n; double wt = mat[r].e[i].wt;
                if (coln[n] == colcap[n]) { colcap[n] = colcap[n] ? colcap[n] * 2 : 8; col[n] = realloc(col[n], (size_t)colcap[n] * sizeof(RowEnt)); }
                col[n][coln[n]].n = (int)r; col[n][coln[n]].wt = wt; coln[n]++;
                if (known[n]) rhs[r] -= wt * X[n][ch];
            }
        /* mul(vec) */
        double *vec_out = malloc((size_t)(N + 1) * sizeof(double));
        double *rr = calloc((size_t)(N + 1), sizeof(double));
        for (int ui = 0; ui < n_unknown; ui++) {
            int n = unknown[ui];
            for (int i = 0; i < coln[n]; i++) rr[n] += col[n][i].wt * rhs[col[n][i].n];
        }
        double *p = malloc((size_t)(N + 1) * sizeof(double));
        memcpy(p, rr, (size_t)(N + 1) * sizeof(double));
        double *sol = calloc((size_t)(N + 1), sizeof(double));
        double rs = 0;
        for (int ui = 0; ui < n_unknown; ui++) rs += rr[unknown[ui]] * rr[unknown[ui]];
        for (int it = 0; it < 150 && rs > 1e-8; it++) {
            /* ap = mul(p) */
            memset(vec_out, 0, (size_t)(N + 1) * sizeof(double));
            for (long r = 0; r < M; r++) {
                double v = 0;
                for (int i = 0; i < mat[r].n; i++) if (!known[mat[r].e[i].n]) v += mat[r].e[i].wt * p[mat[r].e[i].n];
                for (int i = 0; i < mat[r].n; i++) if (!known[mat[r].e[i].n]) vec_out[mat[r].e[i].n] += mat[r].e[i].wt * v;
            }
            for (int ui = 0; ui < n_unknown; ui++) vec_out[unknown[ui]] += 0.0625 * p[unknown[ui]];
            double den = 0;
            for (int ui = 0; ui < n_unknown; ui++) den += p[unknown[ui]] * vec_out[unknown[ui]];
            if (den <= 0) break;
            double alpha = rs / den;
            for (int ui = 0; ui < n_unknown; ui++) {
                int n = unknown[ui];
                sol[n] += alpha * p[n];
                rr[n] -= alpha * vec_out[n];
            }
            double ns = 0;
            for (int ui = 0; ui < n_unknown; ui++) ns += rr[unknown[ui]] * rr[unknown[ui]];
            double beta = ns / rs;
            for (int ui = 0; ui < n_unknown; ui++) { int n = unknown[ui]; p[n] = rr[n] + beta * p[n]; }
            rs = ns;
        }
        for (int ui = 0; ui < n_unknown; ui++) X[unknown[ui]][ch] = sol[unknown[ui]];
        links[ch] = malloc((size_t)(N + 1) * sizeof(RowEnt *));
        linkn[ch] = malloc((size_t)(N + 1) * sizeof(int));
        for (int n = 0; n <= N; n++) { links[ch][n] = col[n]; linkn[ch][n] = coln[n]; col[n] = NULL; coln[n] = 0; colcap[n] = 0; }
        free(rhs); free(vec_out); free(rr); free(p); free(sol);
    }
    /* snap to palette */
    for (int ui = 0; ui < n_unknown; ui++) {
        int n = unknown[ui];
        int bs = 0; double bc = 1.0 / 0.0;
        for (int s = 0; s < 9; s++) {
            int role = L->cells[n].role;
            if ((role == ROLE_DATA && s == 8) || (role == ROLE_HEADER && s > 0 && s < 8)) continue;
            double cost = 0;
            for (int ch = 0; ch < 3; ch++) {
                double dlt = X[n][ch] - pal[s][ch];
                cost += (ch == 0 ? 8 : 1) * dlt * dlt;
            }
            if (cost < bc) { bc = cost; bs = s; }
        }
        symbols[n] = bs;
        memcpy(X[n], pal[bs], 3 * sizeof(double));
    }
    /* residuals */
    for (int ch = 0; ch < 3; ch++) {
        resid[ch] = malloc((size_t)M * sizeof(double));
        MixRow *mat = mats[ch];
        for (long r = 0; r < M; r++) {
            double s = 0;
            for (int i = 0; i < mat[r].n; i++) s += mat[r].e[i].wt * X[mat[r].e[i].n][ch];
            resid[ch][r] = obs[ch][r] - s;
        }
    }
    /* costs(n) -> out[9] */
    #define COSTS(n_, out_) do { \
        for (int s_ = 0; s_ < 9; s_++) (out_)[s_] = 0; \
        for (int ch_ = 0; ch_ < 3; ch_++) { \
            double sq_ = 0, rv_ = 0; \
            for (int i_ = 0; i_ < linkn[ch_][n_]; i_++) { \
                double wt_ = links[ch_][n_][i_].wt; \
                sq_ += wt_ * wt_; \
                rv_ += wt_ * resid[ch_][links[ch_][n_][i_].n]; \
            } \
            for (int s_ = 0; s_ < 9; s_++) { \
                double dlt_ = pal[s_][ch_] - X[n_][ch_]; \
                (out_)[s_] += (ch_ == 0 ? 8 : 1) * (sq_ * dlt_ * dlt_ - 2 * rv_ * dlt_); \
            } \
        } \
        if (L->cells[n_].role == ROLE_DATA) (out_)[8] = 1e20; \
        else if (L->cells[n_].role == ROLE_HEADER) for (int s_ = 1; s_ < 8; s_++) (out_)[s_] = 1e20; \
    } while (0)
    /* refinement iterations */
    for (int it = 0; it < 12; it++) {
        int changed = 0;
        for (int ui = 0; ui < n_unknown; ui++) {
            int n = unknown[ui];
            double cs[9]; COSTS(n, cs);
            int bs = 0; double mn = cs[0];
            for (int s = 1; s < 9; s++) if (cs[s] < mn) { mn = cs[s]; bs = s; }
            if (bs == symbols[n]) continue;
            changed++;
            for (int ch = 0; ch < 3; ch++) {
                double dlt = pal[bs][ch] - X[n][ch];
                for (int i = 0; i < linkn[ch][n]; i++) resid[ch][links[ch][n][i].n] -= links[ch][n][i].wt * dlt;
            }
            symbols[n] = bs;
            memcpy(X[n], pal[bs], 3 * sizeof(double));
        }
        if (!changed) break;
    }
    if (symbols_out) memcpy(symbols_out, symbols, (size_t)(N + 1) * sizeof(int));
    mix_symbols_valid = 1; /* globalThis.__mixSymbols = symbols */
    /* per-cell costs for header soft bits */
    float hb[24] = {0};
    double (*cs_all)[9] = malloc((size_t)N * sizeof *cs_all);
    for (int n = 0; n < N; n++) {
        if (known[n]) continue;
        COSTS(n, cs_all[n]);
    }
    for (int i = 0; i < L->n_headers; i++) {
        const PrismCell *cc = L->headers[i];
        if (known[cc->index]) continue; /* JS: cs[c.index] null for known -> would throw; headers are never known */
        hb[cc->header % 24] = (float)(hb[cc->header % 24] + (cs_all[cc->index][0] - cs_all[cc->index][8]));
    }
    PrismHeader header;
    const char *herr = NULL;
    if (header_decode24(hb, &header, &herr)) goto fail;
    if (header.size != L->size || header.mode) goto fail;
    static const double temps[3] = {80, 300, 1200};
    PrismPayload *out = NULL;
    for (int ti = 0; ti < 3; ti++) {
        int nstream = L->n_data * 3;
        float *stream = malloc((size_t)nstream * sizeof(float));
        int sp = 0;
        for (int i = 0; i < L->n_data; i++) {
            const PrismCell *cc = L->data[i];
            double *dd2 = cs_all[cc->index];
            double mn = dd2[0];
            for (int s = 1; s < 9; s++) if (dd2[s] < mn) mn = dd2[s];
            double pp[9];
            for (int s = 0; s < 9; s++) pp[s] = js_exp(-(dd2[s] - mn) / temps[ti]);
            for (int bb2 = 0; bb2 < 3; bb2++) {
                double n0 = 1e-12, n1 = 1e-12;
                for (int s = 0; s < 8; s++)
                    if (((s ^ (s >> 1)) >> (2 - bb2)) & 1) n1 += pp[s];
                    else n0 += pp[s];
                double lv = js_log(n0 / n1);
                if (lv < -12) lv = -12; else if (lv > 12) lv = 12;
                stream[sp++] = (float)lv;
            }
        }
        out = calloc(1, sizeof(PrismPayload));
        PrismErr perr;
        if (!prism_decode_stream(&header, stream, out, &perr)) {
            out->variant = "palette mixing";
            free(stream);
            goto cleanup_ok;
        }
        free(out); out = NULL; free(stream);
    }
fail:;
    /* mirror JS `return null` */
    for (int ch = 0; ch < 3; ch++) { free(obs[ch]); free(resid[ch]); }
    for (long r = 0; r < M; r++) { free(rows[r].e); free(chrom[r].e); }
    free(rows); free(chrom); free(known); free(symbols); free(unknown); free(X);
    for (int ch = 0; ch < 3; ch++) { for (int n = 0; n <= N; n++) free(links[ch][n]); free(links[ch]); free(linkn[ch]); }
    free(links); free(linkn); free(col); free(coln); free(colcap); free(resid); free(cs_all);
    return NULL;
cleanup_ok:;
    for (int ch = 0; ch < 3; ch++) { free(obs[ch]); free(resid[ch]); }
    for (long r = 0; r < M; r++) { free(rows[r].e); free(chrom[r].e); }
    free(rows); free(chrom); free(known); free(symbols); free(unknown); free(X);
    for (int ch = 0; ch < 3; ch++) { for (int n = 0; n <= N; n++) free(links[ch][n]); free(links[ch]); free(linkn[ch]); }
    free(links); free(linkn); free(col); free(coln); free(colcap); free(resid); free(cs_all);
    /* NOTE: symbols_out was already filled before decode; JS sets __mixSymbols even on success path */
    return out;
    #undef COSTS
}

/* ---------------- mixAlternate ---------------- */
/* Software reproduction of the browser canvas rasterization used by
 * mixAlternate. Probed against Chromium/Skia:
 *  - hexagon fill: exact polygon-area coverage per big pixel (Skia AA matches
 *    analytic coverage within +/-1-2 bytes on edge pixels),
 *  - hexagons painted in cell order, src-over with per-fill byte rounding,
 *  - drawImage 4x downscale: bilinear sample of the big bytes at
 *    src coord (4*dst + 1.5), result rounded to byte,
 *  - luma .299/.587/.114 from bytes.
 * Validated vs a captured browser yy (t400_small2_0): max diff ~4 luma on AA
 * edge pixels, 0 in fill regions. Not bit-exact (engine AA internals) but
 * numerically equivalent for the coordinate-descent loss below. */

/* area of convex polygon (vx,vy,n) clipped to pixel square [px,px+1]x[py,py+1]
 * via Sutherland-Hodgman + shoelace. */
static double hex_clip_area(const double *vx, const double *vy, int n, int px, int py) {
    double cx[16], cy[16]; int cn = n;
    for (int i = 0; i < n; i++) { cx[i] = vx[i]; cy[i] = vy[i]; }
    const double nx_[4] = {1, -1, 0, 0}, ny_[4] = {0, 0, 1, -1};
    const double d_[4] = {px, -(double)(px + 1), py, -(double)(py + 1)};
    for (int h = 0; h < 4 && cn; h++) {
        double nx = nx_[h], ny = ny_[h], dd = d_[h];
        double ox[16], oy[16]; int on = 0;
        for (int i = 0; i < cn; i++) {
            double ax = cx[i], ay = cy[i], bx = cx[(i + 1) % cn], by = cy[(i + 1) % cn];
            double fa = nx * ax + ny * ay - dd, fb = nx * bx + ny * by - dd;
            if (fa >= 0) { ox[on] = ax; oy[on] = ay; on++; }
            if ((fa >= 0) != (fb >= 0)) {
                double t = fa / (fa - fb);
                ox[on] = ax + t * (bx - ax); oy[on] = ay + t * (by - ay); on++;
            }
        }
        memcpy(cx, ox, on * sizeof(double)); memcpy(cy, oy, on * sizeof(double)); cn = on;
    }
    if (!cn) return 0.0;
    double a = 0.0;
    for (int i = 0; i < cn; i++) {
        double ax = cx[i], ay = cy[i], bx = cx[(i + 1) % cn], by = cy[(i + 1) % cn];
        a += ax * by - bx * ay;
    }
    return fabs(a) / 2;
}

typedef struct {
    int W, Ht, BW, BH;
    float *yy;      /* W*Ht downscaled luma */
    int x0, x1, y0, y1; /* loss window in image pixels */
} MaltCtx;

static void malt_cand(const double base[8], const double p[4], double h[8]) {
    memcpy(h, base, 8 * sizeof(double));
    h[2] += p[0]; h[5] += p[1]; h[0] *= 1 + p[2]; h[4] *= 1 + p[3];
}

static double malt_loss(const MaltCtx *ctx, const PrismFrame *A, const double base[8],
                        const double p[4], double Q) {
    double h[8]; malt_cand(base, p, h);
    double a = h[0], b = h[1], c = h[2], d0 = h[3], e = h[4], f = h[5], g = h[6], hh = h[7];
    double iv[9] = {e - f * hh, c * hh - b, b * f - c * e,
                    f * g - d0, a - c * g, c * d0 - a * f,
                    d0 * hh - e * g, b * d0 - a * hh, a * e - b * d0};
    const uint8_t *d = A->image; const int AW = A->w;
    double sum = 0; long n = 0;
    for (int y = ctx->y0; y <= ctx->y1; y++) for (int x = ctx->x0; x <= ctx->x1; x++) {
        double z = iv[6] * x + iv[7] * y + iv[8];
        double u = ((iv[0] * x + iv[1] * y + iv[2]) / z + Q) * 10;
        double v = ((iv[3] * x + iv[4] * y + iv[5]) / z + Q) * 10;
        int ux = (int)floor(u), vy = (int)floor(v);
        double fx = u - ux, fy = v - vy;
        if (ux < 0 || vy < 0 || ux >= ctx->W - 1 || vy >= ctx->Ht - 1) continue;
        long j = (long)vy * ctx->W + ux;
        double pred = (ctx->yy[j] * (1 - fx) + ctx->yy[j + 1] * fx) * (1 - fy)
                    + (ctx->yy[j + ctx->W] * (1 - fx) + ctx->yy[j + ctx->W + 1] * fx) * fy;
        long k = ((long)y * AW + x) * 4;
        double ob = .299 * d[k] + .587 * d[k + 1] + .114 * d[k + 2];
        double df = ob - pred; sum += df * df > 2000 ? 2000 : df * df; n++;
    }
    return sum / (n > 1 ? n : 1);
}

double *prism_mix_alternate(const PrismFrame *A, const double H[8], const PrismLayout *L, const int *symbols) {
    const double Q = PRISM_Q;
    MaltCtx ctx; memset(&ctx, 0, sizeof(ctx));
    ctx.W = (int)ceil((L->W + 2 * Q) * 10);
    ctx.Ht = (int)ceil((L->H + 2 * Q) * 10);
    const int scale = 4;
    ctx.BW = ctx.W * scale; ctx.BH = ctx.Ht * scale;
    uint8_t *big = malloc((size_t)ctx.BW * ctx.BH * 3);
    if (!big) { double *o = malloc(8 * sizeof(double)); memcpy(o, H, 8 * sizeof(double)); return o; }
    memset(big, 255, (size_t)ctx.BW * ctx.BH * 3);
    /* rasterize hexagons in cell order, src-over with per-fill byte rounding */
    for (int ci = 0; ci < L->n_cells; ci++) {
        const PrismCell *c = &L->cells[ci];
        int s = symbols[c->index];
        if (s == 8) continue;
        int pr = hex_byte(MIX_HEX[s], 1), pg = hex_byte(MIX_HEX[s], 3), pb = hex_byte(MIX_HEX[s], 5);
        double vx[6], vy[6], x0 = 1e300, x1 = -1e300, y0 = 1e300, y1 = -1e300;
        for (int k = 0; k < 6; k++) {
            double ang = (30 + 60 * k) * M_PI / 180;
            vx[k] = (c->x + Q + 1.03 * cos(ang)) * 10 * scale;
            vy[k] = (c->y + Q + 1.03 * sin(ang)) * 10 * scale;
            if (vx[k] < x0) x0 = vx[k]; if (vx[k] > x1) x1 = vx[k];
            if (vy[k] < y0) y0 = vy[k]; if (vy[k] > y1) y1 = vy[k];
        }
        int px0 = (int)floor(x0), px1 = (int)ceil(x1), py0 = (int)floor(y0), py1 = (int)ceil(y1);
        if (px0 < 0) px0 = 0; if (py0 < 0) py0 = 0;
        if (px1 > ctx.BW - 1) px1 = ctx.BW - 1; if (py1 > ctx.BH - 1) py1 = ctx.BH - 1;
        for (int py = py0; py <= py1; py++) for (int px = px0; px <= px1; px++) {
            double cov = hex_clip_area(vx, vy, 6, px, py);
            if (cov <= 0) continue;
            if (cov > 1) cov = 1;
            uint8_t *bp = big + ((size_t)py * ctx.BW + px) * 3;
            bp[0] = (uint8_t)(mj_round(pr * cov + bp[0] * (1 - cov)));
            bp[1] = (uint8_t)(mj_round(pg * cov + bp[1] * (1 - cov)));
            bp[2] = (uint8_t)(mj_round(pb * cov + bp[2] * (1 - cov)));
        }
    }
    /* 4x drawImage downscale: bilinear bytes at (4*dst+1.5), byte-rounded, luma */
    ctx.yy = malloc((size_t)ctx.W * ctx.Ht * sizeof(float));
    for (int dy = 0; dy < ctx.Ht; dy++) for (int dx = 0; dx < ctx.W; dx++) {
        double u = 4 * dx + 1.5, v = 4 * dy + 1.5;
        int x0 = (int)floor(u), y0 = (int)floor(v);
        double fx = u - x0, fy = v - y0;
        const uint8_t *b00 = big + ((size_t)y0 * ctx.BW + x0) * 3;
        const uint8_t *b10 = b00 + 3;
        const uint8_t *b01 = big + ((size_t)(y0 + 1) * ctx.BW + x0) * 3;
        const uint8_t *b11 = b01 + 3;
        int o[3];
        for (int ch = 0; ch < 3; ch++) {
            double val = (b00[ch] * (1 - fx) + b10[ch] * fx) * (1 - fy)
                       + (b01[ch] * (1 - fx) + b11[ch] * fx) * fy;
            o[ch] = (int)(mj_round(val));
        }
        ctx.yy[(size_t)dy * ctx.W + dx] = (float)(.299 * o[0] + .587 * o[1] + .114 * o[2]);
    }
    free(big);
    /* loss window: P(base, cell) bbox clamped to the image */
    {
        double mnx = 1e300, mxx = -1e300, mny = 1e300, mxy = -1e300;
        for (int ci = 0; ci < L->n_cells; ci++) {
            const PrismCell *c = &L->cells[ci];
            double o = H[6] * c->x + H[7] * c->y + 1;
            double px = (H[0] * c->x + H[1] * c->y + H[2]) / o;
            double py = (H[3] * c->x + H[4] * c->y + H[5]) / o;
            if (px < mnx) mnx = px; if (px > mxx) mxx = px;
            if (py < mny) mny = py; if (py > mxy) mxy = py;
        }
        ctx.x0 = (int)floor(mnx); if (ctx.x0 < 0) ctx.x0 = 0;
        ctx.x1 = (int)ceil(mxx); if (ctx.x1 > A->w - 1) ctx.x1 = A->w - 1;
        ctx.y0 = (int)floor(mny); if (ctx.y0 < 0) ctx.y0 = 0;
        ctx.y1 = (int)ceil(mxy); if (ctx.y1 > A->h - 1) ctx.y1 = A->h - 1;
    }
    /* coordinate descent, exact JS ordering */
    double p[4] = {0, 0, 0, 0};
    double sc[4] = {1, 1, 1 / L->W, 1 / L->H};
    double best = malt_loss(&ctx, A, H, p, Q);
    const double steps[4] = {.15, .075, .035, .015};
    for (int si = 0; si < 4; si++) for (int it = 0; it < 3; it++) for (int k = 0; k < 4; k++) {
        double bk = p[k];
        for (int sg = 0; sg < 2; sg++) {
            double sign = sg == 0 ? -1 : 1;
            double q[4]; memcpy(q, p, sizeof(q));
            q[k] += sign * steps[si] * sc[k];
            double ls = malt_loss(&ctx, A, H, q, Q);
            if (ls < best) { best = ls; bk = q[k]; }
        }
        p[k] = bk;
    }
    free(ctx.yy);
    double *out = malloc(8 * sizeof(double));
    malt_cand(H, p, out);
    return out;
}

/* ---------------- mixDirect ---------------- */
int prism_mix_last_n;                       /* globalThis.__mxlog */
PrismMixCand prism_mix_last[8];

PrismMixResult *prism_mix_direct(const uint8_t *rgba, int W, int H) {
    if ((long)W * H > 800000) return NULL;
    const uint8_t *d = rgba;
    uint8_t *seen = calloc((size_t)W * H, 1);
    typedef struct { int x0, y0, w, h; long n; int seq; } Blob;
    Blob *blobs = malloc((size_t)W * H / 16 * sizeof(Blob) + sizeof(Blob)); int nb = 0;
    int *qq = malloc((size_t)W * H * sizeof(int));
    for (long k = 0; k < (long)W * H; k++) {
        if (seen[k]) continue;
        int m3 = d[k * 4] < d[k * 4 + 1] ? d[k * 4] : d[k * 4 + 1];
        if (d[k * 4 + 2] < m3) m3 = d[k * 4 + 2];
        if (m3 < 232) continue;
        long qn = 0;
        qq[qn++] = (int)k;
        seen[k] = 1;
        int x0 = W, y0 = H, x1 = 0, y1 = 0;
        for (long j = 0; j < qn; j++) {
            int p = qq[j], x = p % W, y = p / W;
            if (x < x0) x0 = x; if (x > x1) x1 = x;
            if (y < y0) y0 = y; if (y > y1) y1 = y;
            int ns[4] = {p - 1, p + 1, p - W, p + W};
            for (int t = 0; t < 4; t++) {
                int n = ns[t];
                if (n < 0 || n >= W * H || seen[n] || abs((n % W) - x) > 1) continue;
                seen[n] = 1;
                int m2 = d[n * 4] < d[n * 4 + 1] ? d[n * 4] : d[n * 4 + 1];
                if (d[n * 4 + 2] < m2) m2 = d[n * 4 + 2];
                if (m2 >= 232) qq[qn++] = n;
            }
        }
        int w = x1 - x0 + 1, h = y1 - y0 + 1;
        if (w >= 30 && h >= 30 && w < 200 && h < 200 && (double)w / h > 0.85 && (double)w / h < 1.15 && qn > (long)w * h * 0.12) {
            blobs[nb].x0 = x0; blobs[nb].y0 = y0; blobs[nb].w = w; blobs[nb].h = h; blobs[nb].n = qn; blobs[nb].seq = nb;
            nb++;
        }
    }
    free(qq); free(seen);
    /* sort by n desc, stable (index tiebreak) */
    for (int i = 1; i < nb; i++) {
        Blob v = blobs[i]; int j = i - 1;
        while (j >= 0 && blobs[j].n < v.n) { blobs[j + 1] = blobs[j]; j--; }
        blobs[j + 1] = v;
    }
    PrismFrame *A = frame_create(W, H, rgba);
    /* candidates */
    typedef struct { double fit[8]; int size; double score; int seq; } Cand;
    Cand cands[8]; int nc = 0;
    double q3 = 3 * sqrt(3);
    double one3[3] = {1, 1, 1};
    for (int bi = 0; bi < nb && bi < 2; bi++) {
        Blob *b = &blobs[bi];
        for (int size = 0; size < 4; size++) {
            const PrismLayout *L = layout_get(size);
            double sx = (double)b->w / (L->W + 2 * q3), sy = (double)b->h / (L->H + 2 * q3);
            double h[8] = {sx, 0, b->x0 + sx * q3, 0, sy, b->y0 + sy * q3, 0, 0};
            double *fit = prism_mix_fit(A, h, L);
            double score = 0; int count = 0;
            PrismMap fm; memset(&fm, 0, sizeof fm); memcpy(fm.h, fit, 64);
            for (int ki = 0; ki < L->n_known; ki++) {
                const PrismCell *c = L->known[ki];
                double v[3]; sample_cell_ex(A, &fm, c, one3, 0, 0, 1, v);
                double yy = 0;
                for (int z = 0; z < 3; z++) {
                    double gq = v[z] <= 0.0031308 ? 12.92 * v[z] : 1.055 * js_pow(v[z], 1 / 2.4) - 0.055;
                    v[z] = 255 * gq;
                }
                yy = 0.299 * v[0] + 0.587 * v[1] + 0.114 * v[2];
                int r = hex_byte(MIX_HEX[c->symbol], 1), g2 = hex_byte(MIX_HEX[c->symbol], 3), bb = hex_byte(MIX_HEX[c->symbol], 5);
                double ey = 0.299 * r + 0.587 * g2 + 0.114 * bb;
                double df = yy - ey;
                score += df * df < 2500 ? df * df : 2500;
                count++;
            }
            memcpy(cands[nc].fit, fit, 64); cands[nc].size = size; cands[nc].score = score / count; cands[nc].seq = nc;
            free(fit);
            nc++;
        }
    }
    free(blobs);
    /* sort score asc stable */
    for (int i = 1; i < nc; i++) {
        Cand t = cands[i]; int j = i - 1;
        while (j >= 0 && cands[j].score > t.score) { cands[j + 1] = cands[j]; j--; }
        cands[j + 1] = t;
    }
    prism_mix_last_n = nc;
    for (int i = 0; i < nc && i < 8; i++) {
        prism_mix_last[i].size = cands[i].size;
        memcpy(prism_mix_last[i].h, cands[i].fit, 64);
        prism_mix_last[i].score = cands[i].score;
    }
    PrismMixResult *result = NULL;
    for (int ci = 0; ci < nc && ci < 3; ci++) {
        if (cands[ci].score > 700) continue;
        const PrismLayout *L = layout_get(cands[ci].size);
        int *symbols = malloc((size_t)(L->n_cells + 1) * sizeof(int));
        PrismPayload *r = prism_mix_recover(A, cands[ci].fit, L, symbols);
        double hh[8]; memcpy(hh, cands[ci].fit, 64);
        for (int it = 0; !r && mix_symbols_valid && it < 3; it++) {
            double *nh = prism_mix_alternate(A, hh, L, symbols);
            memcpy(hh, nh, 64); free(nh);
            r = prism_mix_recover(A, hh, L, symbols);
        }
        free(symbols);
        if (r) {
            result = calloc(1, sizeof(PrismMixResult));
            result->payload = *r; free(r);
            result->quality = 1;
            memcpy(result->h, cands[ci].fit, 64);
            result->radius = js_hypot2(cands[ci].fit[0], cands[ci].fit[3]);
            result->sigma = 6;
            break;
        }
    }
    frame_free(A);
    return result;
}

void mix_result_free(PrismMixResult *r) {
    if (!r) return;
    payload_free(&r->payload);
    free(r);
}
