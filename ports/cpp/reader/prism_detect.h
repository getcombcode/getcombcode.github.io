#ifndef PRISM_DETECT_H
#define PRISM_DETECT_H
#include "prism_reader.h"
#include <stddef.h>
typedef struct { double p[4][2]; int sz; int r0; } PrismCand; /* sz=-1: unknown (legacy lA) */
typedef struct { PrismCand *v; int n, cap; } PrismCandList;
void cand_push(PrismCandList *l, const double q[4][2], int sz, int r0);
void cand_free(PrismCandList *l);
int detect_lapq(const PrismFrame *f, PrismCandList *out); /* lApq */
int detect_la(const PrismFrame *f, PrismCandList *out);   /* lA: 0 ok, -1 no code, -2 no edges */
int detect_lap(const PrismFrame *f, PrismCandList *out, char *err, size_t errlen); /* lAp */
double detect_gx(const PrismFrame *f, double x, double y);
#endif
