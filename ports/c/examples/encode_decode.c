/* Comb Code C example: encode a text payload to a PNG, decode it back. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "../prism.h"

int main(void) {
    char err[256];
    const char *text = "Hello from Comb Code";

    /* Encode: automatic size, 20% repair data, color mode, 12 px per cell unit. */
    if (prism_encode_png((const uint8_t *)text, strlen(text), -1, 1,
                         PRISM_MODE_COLOR, PRISM_TYPE_TEXT, 12,
                         "hello.png", err, sizeof err) != 0) {
        fprintf(stderr, "encode failed: %s\n", err);
        return 1;
    }
    printf("encoded %zu bytes -> hello.png\n", strlen(text));

    /* Decode it back. */
    uint8_t *out; size_t out_len; int out_type;
    if (prism_decode_png("hello.png", &out, &out_len, &out_type, err, sizeof err) != 0) {
        fprintf(stderr, "decode failed: %s\n", err);
        return 1;
    }
    printf("decoded %zu bytes: %.*s\n", out_len, (int)out_len, out);

    int ok = out_len == strlen(text) && memcmp(out, text, out_len) == 0;
    free(out);
    printf("round-trip %s\n", ok ? "OK" : "MISMATCH");
    return ok ? 0 : 1;
}
