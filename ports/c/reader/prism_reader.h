/* prism_reader.h - r721 (Build 135) reader, C port. Foundations layer.
 * Bit-exact port of the r721 worker (fast-reader.html HEAD). */
#ifndef PRISM_READER_H
#define PRISM_READER_H

#include <stdint.h>
#include <stddef.h>

/* ---- GF(256), poly 0x11d ---- */
uint8_t gf_mul(uint8_t a, uint8_t b);
uint8_t gf_div(uint8_t a, uint8_t b);              /* b!=0 required */
uint8_t gf_peval(const uint8_t *p, int n, uint8_t x); /* constant-first Horner */
extern const uint8_t *gf_exp_table;                /* 512 */
extern const uint8_t *gf_log_table;                /* 256 */

/* poly ops on constant-first coefficient arrays */
void gf_poly_mul(const uint8_t *a, int na, const uint8_t *b, int nb, uint8_t *out); /* out len na+nb-1, zeroed by caller */

/* RS encode: msg[0..len) + e parity -> out[0..len+e) */
void rs_encode(const uint8_t *msg, int len, int e, uint8_t *out);
/* syndromes: out[0..e) */
void rs_syndromes(const uint8_t *cw, int len, int e, uint8_t *out);
/* rsDecode fallback d(): decodes in place into r (len n). eras may be NULL.
 * Returns corrected count >=0, or -1 on throw (err set to JS message). */
int rs_decode(uint8_t *r, int n, int e, const int *eras, int n_eras, const char **err);
/* rsRecoverBits y(): A = true bytes (len n), mask (len n). Solves masked bits.
 * Writes recovered bytes into out (len n). Returns corrected count or -1 (err). */
int rs_recover_bits(const uint8_t *A, const uint8_t *mask, int n, int t, uint8_t *out, const char **err);

/* ---- rng (mulberry32 variant, closure-seeded) ---- */
typedef struct { uint32_t s; } prism_rng;
void rng_seed(prism_rng *r, uint32_t seed);
double rng_next(prism_rng *r);                     /* [0,1) */

/* ---- crc ---- */
uint32_t crc32_bytes(const uint8_t *p, size_t n);  /* D() */
int crc4_bits(const uint8_t *bits, int n);         /* p() */

/* ---- bit writer: push v's top nbits MSB-first ---- */
void bits_push(uint8_t *bits, int *n, uint32_t v, int nbits); /* F() */

/* ---- sizes / layout / capacity / header ---- */
extern const int PRISM_SIZES[6][2];                /* [C, R] */
#define PRISM_SQRT3 1.7320508075688772
#define PRISM_Q (3.0 * PRISM_SQRT3)

enum { ROLE_DATA = 0, ROLE_GAP = 1, ROLE_RING = 2, ROLE_PILOT = 3, ROLE_HEADER = 4 };

typedef struct {
    int i, j;          /* col, row */
    double x, y;       /* lattice position */
    int role;
    int symbol;        /* gap=8, ring=(5j+3i)%8, pilot=(2pi+3pj)%9, data=-1 */
    double pi, pj;     /* pilot lattice coords (fractional on non-pilot cells) */
    int index;         /* position in cells[] */
    int header;        /* header bit index 0..71, else -1 */
} PrismCell;

typedef struct {
    int size, C, R;
    double W, H;
    int n_cells;
    PrismCell *cells;
    int n_headers;     /* 72 */
    PrismCell **headers;
    int n_data;        /* post-header, shuffled */
    PrismCell **data;
    int n_known;       /* ring+pilot, scan order */
    PrismCell **known;
} PrismLayout;

const PrismLayout *layout_get(int size);           /* G(), cached */

typedef struct { int n, nsym, k; } PrismBlock;
typedef struct {
    int n;             /* total stream bytes */
    int n_blocks;
    PrismBlock blocks[32];
    int k;             /* sum k */
    int payload;       /* k - 4 */
} PrismCapacity;

void capacity_get(int size, int ecc, int mode, PrismCapacity *out); /* b() */
/* header bits L(): 24 bits (size3|ecc2|mode1|type1|len13|crc4), MSB-first */
void header_bits(int size, int ecc, int mode, int type, int len, uint8_t out[24]);


/* ---- image layer (frame, sampling, scoring, geometry) ---- */
typedef struct {
    int w, h;
    float *p;              /* interleaved RGB, linear */
    const uint8_t *image;  /* original RGBA */
} PrismFrame;

PrismFrame *frame_create(int w, int h, const uint8_t *rgba); /* T() */
void frame_free(PrismFrame *f);
void stencil_get(double out[7][2]);
void frame_sample(const PrismFrame *f, double x, double y, double out[3]); /* Z() */

typedef struct {
    double h[8];
    int has_warp;
    double warpW, warpH, warpp[10];
} PrismMap;

void map_point(const PrismMap *m, double x, double y, double *ox, double *oy); /* P() */
int homography(const double src[4][2], const double dst[4][2], PrismMap *out); /* K(), 0 ok / -1 singular */
void corners_of(const PrismLayout *l, double out[4][2]); /* Y() */
int known_symbol(const PrismCell *c, int mode); /* R() */

void pal_init(void);
void lab_of(const double rgb[3], double out[3]); /* U() */
double lab_dist2(const double a[3], const double b[3]); /* H() */
int nearest_sym(const double rgb[3], int mode, double *d); /* _() */
extern const double (*PRISM_LAB)[3];

void white_balance(const PrismFrame *f, const PrismMap *m, const PrismLayout *l, double out[3]); /* j() */
void sample_cell(const PrismFrame *f, const PrismMap *m, const PrismCell *c, const double white[3], int center, double out[3]); /* V() */
void sample_cell_ex(const PrismFrame *f, const PrismMap *m, const PrismCell *c, const double white[3], double mdx, double mdy, int center, double out[3]); /* V() with mesh offset */
void hypothesis_score(const PrismFrame *f, const PrismMap *m, const PrismLayout *l, int mode, const double white[3], int center, double *cost, double *score); /* $() */
double refine_quad(const PrismFrame *f, PrismMap *m, const PrismLayout *l, int mode, double quad[4][2], const double white[3], int *err); /* AA() */
int prism_solve_n(int n, double *A, double *e, double *out); /* W(), 0 ok / -1 singular */
void pal_dump(double pal[9][3], double lab[9][3]); /* J and x */

/* ---- classify layer (CA/QA/X/BA/fA/uA) ---- */
extern int prism_flag_calmed, prism_flag_dd, prism_flag_veil, prism_flag_mix, prism_flag_pq;
extern int prism_flag_direct; /* worker __directOnly (e0ec151): mixDirect only */
extern double prism_page_cap_s; /* page __overallCap147 as absolute wall_s (0 = off) */
extern int prism_cap_stopped;   /* set when an attempt died to the overall cap ("stopped") */

typedef struct { double x, y, dx, dy; } PrismMeshPt;
typedef struct PrismMesh { int n, cap; PrismMeshPt *pts; void *tree; int tree_ok; } PrismMesh;
void mesh_eval(const PrismMesh *m, double x, double y, double out[2]); /* X() */
PrismMesh *qa_build_mesh(const PrismFrame *f, const PrismMap *m, const PrismLayout *l, int mode, const double white[3], const PrismMesh *prev); /* QA() */
PrismMesh *qa_build_dense_mesh(const PrismFrame *f, const PrismMap *m, const PrismLayout *l, int mode, const double white[3], const PrismMesh *prev); /* buildDenseMesh (0.8*g gate, all known) */
void mesh_free(PrismMesh *m);

typedef struct {
    const PrismCell *c;
    double o[3];    /* V() sample */
    double E[3];    /* expected palette J[R(c,mode)] */
    double res[3];  /* residual after correction */
} PrismRef;

typedef struct {
    double M[3][4];  /* s: per-channel affine */
    double sigma;
    PrismRef *refs; int n_refs;
    void *tree;      /* kdtree over refs keyed on cell x,y */
} PrismCalib;

int prism_calibrate(const PrismFrame *f, const PrismMap *m, const PrismLayout *l, int mode, const double white[3], const PrismMesh *mesh, PrismCalib *out, const char **err); /* CA() */
void calib_correction(const PrismCalib *cb, const double rgb[3], const PrismCell *c, double out[3]); /* E() */
void calib_free(PrismCalib *cb);

void llr_bits(const double rgb[3], int mode, double sigma, int glare, double out[3]); /* BA(): 1 value in binary mode, 3 in color */

typedef struct { int size, ecc, mode, type, length; } PrismHeader;
int header_decode24(const float *soft24, PrismHeader *out, const char **err); /* fA(): 0 ok / -1 throw */

typedef struct { double x, y, confidence; } PrismPointConf;
typedef struct { int at; double cv[3]; } PrismGlareSample;

/* ---- decode layer (prism_decode.c) ---- */
typedef struct { char stage[24]; char msg[160]; } PrismErr;

typedef struct PrismPayload {
    uint8_t *bytes; int n_bytes;
    char *text;              /* utf-8 copy when header.type == 0, else NULL */
    PrismHeader header;
    int corrected, erasures;
    const char *variant;     /* "original" | "generator-whitened" | "palette mixing" */
} PrismPayload;

void prism_budget_set(double seconds_from_now); /* 0 disables; e()/g deadline */
/* fb machinery: PrismFastDeadline/PrismOverallDeadline mirrors (0 = disabled) */
double prism_now_seconds(void);
void prism_fast_deadline_set(double abs_s);
double prism_fast_deadline_get(void);
void prism_overall_deadline_set(double abs_s);
double prism_overall_deadline_get(void);
int prism_fast_deadline_hit(void);
extern double prism_fb_ms; /* page __fastBudget posted per attempt (0 = default 950/700) */
int prism_decode_stream(const PrismHeader *h, const float *st, PrismPayload *out, PrismErr *err); /* dA() */
int prism_dAZ(const PrismHeader *h, const float *st, PrismPayload *out, PrismErr *err); /* dAZ(): padVote + dA2Z direct check, both paddings */
void payload_free(PrismPayload *p);
extern int prism_nologo;     /* globalThis.PRISM_NOLOGO */

/* ---- mix layer (prism_mix.c) ---- */
typedef struct { int size; double h[8]; double score; } PrismMixCand;
typedef struct {
    PrismPayload payload;    /* owned */
    int quality;
    double h[8];
    double radius, sigma;
} PrismMixResult;
double *prism_mix_fit(const PrismFrame *A, const double H[8], const PrismLayout *L); /* mixFit: malloc'd h */
PrismPayload *prism_mix_recover(const PrismFrame *A, const double h[8], const PrismLayout *L, int *symbols_out); /* mixRecover: NULL on failure */
double *prism_mix_alternate(const PrismFrame *A, const double H[8], const PrismLayout *L, const int *symbols); /* mixAlternate: software canvas reproduction */
PrismMixResult *prism_mix_direct(const uint8_t *rgba, int W, int H); /* mixDirect */
void mix_result_free(PrismMixResult *r);
extern int prism_mix_last_n;             /* globalThis.__mxlog */
extern PrismMixCand prism_mix_last[8];

typedef struct {
    PrismHeader header;
    PrismHeader headers[12]; int n_headers;
    float *stream; int n_stream;
    int *ext_glare; int n_ext_glare;              /* Q: stream offsets */
    PrismGlareSample *glare_samples; int n_glare; /* E */
    float hb[24];
    double sigma;
    PrismPointConf *points; int n_points;
    double known_match;
    PrismPayload *mix_decoded;   /* mix-mode predecoded result (mA shortcut) */
} PrismClassify;

int uA_classify(const PrismFrame *f, const PrismMap *m, const PrismLayout *l, int mode, const double white[3], const PrismMesh *mesh, PrismClassify *out, const char **err); /* uA(): 0 ok / -1 throw (err is stage:message) */
int uAZ_classify(const PrismFrame *f, const PrismMap *m, const PrismLayout *l, int mode, const double white[3], const PrismMesh *mesh, PrismClassify *out, const char **err); /* uAZ(): identity calib + center samples */
void classify_free(PrismClassify *c);
int prism_decode_class(const PrismClassify *A, PrismPayload *out, PrismErr *err); /* mA() */

/* ---- read layer (prism_read.c): readImage legacy flow + yA generator export ---- */
double srgb_q(double A);                        /* q() */
extern double prism_cfg_min_radius;             /* CFG.minRadius (4; 0.55 in mix mode) */

typedef struct {
    int ok;
    PrismPayload payload;                       /* owned when ok */
    double quality, radius, sigma;
    double quad[4][2];
    double h[8];
    int layout_size;
    const char *fallback;                       /* static string or NULL */
    double fit_skew, fit_curve, fit_loss;       /* yA only */
    double warp[10];                            /* DistFit success */
    const char *reader;                         /* DistFit success */
    PrismErr err;                               /* when !ok */
} PrismRead;

void prism_read_free(PrismRead *r);
/* readImage(): legacy hypothesis flow; export_fallback != 0 tries yA on failure. */
int prism_read_image(const uint8_t *rgba, int w, int h, int export_fallback, PrismRead *out);
/* yA(): full-canvas generator curve fit. */
int prism_read_generator(const uint8_t *rgba, int w, int h, PrismRead *out);

/* ---- DistFit bounded-search reader (prism_distfit.c) ---- */
double prism_lin_s(double A);                   /* S(): srgb -> linear */
/* PrismLocal.normalize(): ImageData -> ImageData (out = w*h*4). */
void prism_local_normalize(const uint8_t *rgba, int w, int h, uint8_t *out);
/* PrismDistFit.read(): nonlinear surface fit reader over normalized input. */
int prism_distfit_read(const uint8_t *rgba, int w, int h, PrismRead *out);
/* PrismFastReader.read(): mix gate -> readImage(no export fallback) -> DistFit. */
int prism_fast_read(const uint8_t *rgba, int w, int h, PrismRead *out);

#endif
