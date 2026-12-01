/* prism_chain.h - page-side retry chain port (see prism_chain.c header for fidelity notes) */
#ifndef PRISM_CHAIN_H
#define PRISM_CHAIN_H
#include <stdint.h>
#include "prism_reader.h"
typedef struct { int w, h; uint8_t* px; int borrowed; } CImg;
CImg* cimg_new(int w, int h);
CImg* cimg_wrap(const CImg* src);
CImg* cimg_clone(const CImg* src);
void cimg_free(CImg* c);
/* Full page flow: plain roiRead -> mix roiRead -> front stats + 27-filter chain -> second pass.
   Returns 0 with out->ok on read, -1 on failure (out->err set). Flags reset on every exit. */
int prism_chain_read(const uint8_t* rgba, int w, int h, PrismRead* out);
#endif
/* test hook: apply one named chain filter (NULL on skip). Not shipped API. */
CImg* prism_chain_apply(const char* nm, const CImg* img);
