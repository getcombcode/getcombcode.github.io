/* prism-reader-cli: read a Comb Code from a raw RGBA file (8-byte LE w,h + RGBA).
 * usage: cli <raw> [--chain]   Prints OK <text> / OKBIN <hex> / FAIL <reason>.
 * Runs the full retry chain; --chain is accepted for explicitness. */
#include "prism_reader.hpp"
#include "../prism.hpp"
#include <cstdio>
#include <cstring>

int main(int argc, char** argv) {
    if (argc < 2) { fprintf(stderr, "usage: cli <raw> [--chain]\n"); return 2; }
    bool chain = true;
    FILE* f = fopen(argv[1], "rb");
    if (!f) { perror("open"); return 2; }
    uint8_t hdr[8];
    if (fread(hdr, 1, 8, f) != 8) return 2;
    prism::Image img;
    img.width = hdr[0] | hdr[1] << 8 | hdr[2] << 16 | (int)hdr[3] << 24;
    img.height = hdr[4] | hdr[5] << 8 | hdr[6] << 16 | (int)hdr[7] << 24;
    img.rgba.resize((size_t)img.width * img.height * 4);
    if (fread(img.rgba.data(), 1, img.rgba.size(), f) != img.rgba.size()) return 2;
    fclose(f);
    prism::ReadResult r = chain ? prism::readChain(img) : prism::readFast(img);
    if (!r.ok) { printf("FAIL %s\n", r.error.c_str()); return 0; }
    if (!r.text.empty()) printf("OK %s\n", r.text.c_str());
    else { printf("OKBIN "); for (uint8_t b : r.bytes) printf("%02x", b); printf("\n"); }
    return 0;
}
