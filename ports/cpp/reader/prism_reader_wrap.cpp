/* Prism Code, Copyright (c) 2026 Avi Shor. Free to use, with or without credit.
 * C++ wrapper over the C reader core. */
#include "prism_reader.hpp"
#include "../prism.hpp" // prism::Image
extern "C" {
#include "prism_reader.h"
#include "prism_chain.h"
}
#include <cstring>

namespace prism {

static ReadResult convert(PrismRead* r) {
    ReadResult out;
    out.ok = r->ok != 0;
    if (out.ok) {
        out.bytes.assign(r->payload.bytes, r->payload.bytes + r->payload.n_bytes);
        if (r->payload.text) out.text = r->payload.text;
        out.type = r->payload.header.type;
        out.size = r->payload.header.size;
        out.ecc = r->payload.header.ecc;
        out.mode = r->payload.header.mode;
        out.quality = r->quality;
        out.radius = r->radius;
        out.sigma = r->sigma;
        out.corrected = r->payload.corrected;
        out.erasures = r->payload.erasures;
        if (r->payload.variant) out.variant = r->payload.variant;
    } else {
        out.error = std::string(r->err.stage) + ": " + r->err.msg;
    }
    return out;
}

ReadResult readFast(const Image& img) {
    PrismRead r;
    prism_fast_read(img.rgba.data(), img.width, img.height, &r);
    ReadResult out = convert(&r);
    prism_read_free(&r);
    return out;
}

ReadResult readChain(const Image& img) {
    PrismRead r;
    prism_chain_read(img.rgba.data(), img.width, img.height, &r);
    ReadResult out = convert(&r);
    prism_read_free(&r);
    return out;
}

void setFlagMix(bool on) { prism_flag_mix = on; }
void setFlagCalmed(bool on) { prism_flag_calmed = on; }
void setFlagDD(bool on) { prism_flag_dd = on; }
void setFlagPQ(bool on) { prism_flag_pq = on; }
void setFlagVeil(bool on) { prism_flag_veil = on; }
void setFastBudgetMs(double ms) { prism_fb_ms = ms; }

} // namespace prism
