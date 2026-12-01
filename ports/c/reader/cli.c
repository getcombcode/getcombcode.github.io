/* prism-reader-cli: read a Comb Code from a raw RGBA file (8-byte LE w,h + RGBA). */
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include "prism_chain.h"
int main(int argc, char **argv) {
    (void)argc;
    FILE *f = fopen(argv[1], "rb");
    if (!f) return 2;
    uint32_t w, h;
    if (fread(&w, 4, 1, f) != 1 || fread(&h, 4, 1, f) != 1) return 2;
    uint8_t *rgba = malloc((size_t)w * h * 4);
    if (fread(rgba, 4, (size_t)w * h, f) != (size_t)w * h) return 2;
    fclose(f);
    PrismRead r;
    if (prism_chain_read(rgba, (int)w, (int)h, &r) == 0 && r.ok) {
        if (r.payload.text) { printf("OK %s\n", r.payload.text); }
        else { printf("OKBIN "); for (int i = 0; i < r.payload.n_bytes; i++) printf("%02x", r.payload.bytes[i]); printf("\n"); }
        return 0;
    }
    printf("FAIL\n");
    return 0;
}
