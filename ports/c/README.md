# Comb Code — C (C11) port

Comb Code by Avi Shor: https://getcombcode.github.io/
Source of truth: the live JavaScript in https://github.com/getcombcode/getcombcode.github.io

A port of the live Comb Code format: the color (and black-and-white) 2D code
that holds up to 4,561 bytes (color) / 1,523 bytes (black-and-white) at the
largest of its six sizes, with Reed-Solomon repair data and a CRC32 payload
checksum. A scan only shows a message when its checksum matches.

## What is in this port

- **Encoder**: payload bytes -> Comb code PNG. Color and black-and-white
  modes, all six sizes (21x24, 29x33, 41x47, 57x66, 81x94, 113x130 cells),
  all four repair levels (10/20/30/40%), automatic size selection, the same
  layout as the live version: fixed border ring, reference (pilot) cells,
  72 header cells, filled corner pattern, deterministic shuffle and padding.
  Byte-exact with the live JS encoder: the rendered PNGs are pixel-identical
  to the JS render geometry at the same scale.
- **Decoder**: reads a clean PNG produced by an encoder (this is not the
  robust phone-camera pipeline; on the website that is what the reader pages
  are for), verifies the header checksum, repairs with Reed-Solomon, verifies
  the payload CRC32, and returns the payload. Never shows a wrong result:
  if the checksum does not pass, it reports an error instead.
- **Comb Code Secure** (envelope v2, reads v1): AES-256-GCM payload locking with
  Argon2id (128 MiB, 3 passes — implemented from RFC 9106, no libraries) or
  PBKDF2-SHA256 (600,000 rounds), and ECDSA P-256 / SHA-256 signing with the
  site's raw public key + JWK private key format and XXXX-XXXX fingerprints.
  Password unlock, signing, sign+lock, trusted fingerprints, passphrase
  generator, and the site's password strength meter. All crypto
  (SHA-256/HMAC/PBKDF2, AES-GCM, Blake2b, Argon2id, P-256 with RFC 6979) is
  written from the public specifications in prism_crypto.c / prism_ecdsa.c.
  Byte-compatible with the live JS both directions (below). Password note:
  passwords are used as their UTF-8 bytes; the website normalizes Unicode
  (NFKC) first, so non-ASCII passwords should be in composed (NFC) form —
  what keyboards produce. ASCII passwords are unaffected.
- **CLI** and this README.

## Build

Requires a C11 compiler and zlib.

```
make        # produces ./prism
```

Free libraries only: standard C library + zlib for PNG compression.

## Use

```
./prism encode --text "Hello & shalom" -o hello.png
./prism encode --file data.bin -o data.png --mode color --ecc 1
./prism encode --text "big" -o big.png --size 5 --scale 20
./prism decode hello.png
./prism decode data.png -o data.out
./prism capacity
./prism secure-genkey -o key.json
./prism secure-seal data.bin -o locked.bin --password 'pw' --kdf argon2id --sign-key key.json
./prism secure-open locked.bin -o data.out --password 'pw'
```

Encode reads `--text` (UTF-8, stored as a text code) or `--file` (raw bytes,
stored as a binary code). Decode prints text payloads, or writes raw payload
bytes with `-o`.

## Verified compatibility with the live JavaScript

Tested against the live Comb module extracted from the repo (the same code
the website runs), on 16 cases: empty, 1 byte, text with `&` and Unicode,
~1 KB binary, every explicit size 0-4, 40% repair data, and the maximum
payload per mode (4,561 bytes color / 1,523 bytes black-and-white):

- **16/16** codes made by this port are decoded to identical bytes by the live JS reader.
- **16/16** codes made by the JS encoder are decoded to identical bytes by this port.
- **16/16** self round trips (this port encodes, this port decodes).
- PNGs are **pixel-identical** to the JS render (48/48 across all three ports).
- Cross-language: every port decodes every other port's PNGs (18/18).

All tests are simulated/automated on clean images; nothing was tested on a
real phone camera. One note: for the largest black-and-white code the live
reader's full-page auto-detection sometimes needs more than its built-in
processing budget in headless tests; the same PNG decodes through the
reader's guided-geometry path (known size/position), and every other case
passes through the normal page path.

Comb Code Secure is verified against the live JS module (the same code the
website runs) on empty, text-with-`&`-and-Unicode, and 1 KB payloads:

- **58/58** C-side checks: opens every JS-sealed envelope (PBKDF2, Argon2id,
  sign-only, lock+sign), fingerprint match, wrong-password /
  missing-password / tampered-ciphertext rejection.
- **18/18** JS-side checks: the live JS opens and trust-verifies every
  C-sealed envelope.
- The Argon2id core matches 12 differential vectors against the site's own
  hash-wasm build plus libargon2, including the production 128 MiB / 3-pass
  parameters (~0.25 s), and the AES-GCM and ECDSA implementations match
  WebCrypto both directions (sign in C, verify in JS, and vice versa).
- Full-code end-to-end: a locked+signed PNG made by this CLI is decoded by
  the live JS reader and opened by the live JS Secure module with a valid
  signature; a JS-sealed code decodes and opens here; wrong passwords are
  rejected. Signing keys are interchangeable with the C# port's key files.

## Features: verified issuers, big files in parts, tickets and cards

Byte-compatible with comb-issuers.js, comb-parts.js and comb-cards.js:

- `prism issuer IN.png|IN.bin [--list issuers.json]` verifies the ECDSA
  signature of a signed Comb Code Secure payload, prints the signer fingerprint,
  looks it up in an issuer list (normalized match), and prints the decoded
  message for valid unencrypted payloads (strict UTF-8, like the site's
  fatal TextDecoder). Tampered and unsigned payloads follow the site's
  semantics exactly.
- `prism parts-split IN -o OUTDIR [--name NAME] [--size 2-5]` splits a big
  file into PPT1 part payloads (encode each at `--ecc 2`, color mode);
  `prism parts-join PART.bin... [-o OUT]` reassembles them with the site's
  duplicate / other-file / damaged-part messages and the whole-file CRC-32
  check. Part geometry (room, total, name cleaning, 40-byte UTF-8 trim)
  matches the JS bit-for-bit.
- `prism card-build wifi|vcard|ticket ...` and `prism card-parse IN.txt`
  build and read the site's Wi-Fi, vCard 3.0 contact-card and expiring
  PRISM-TICKET/1 payloads; built payloads are byte-identical to the JS
  builders (escaping included).

## Library use

The public C API is `prism.h` (encoder/decoder), `prism_secure.h` (Comb Code
Secure), `prism_parts.h` (multi-part files), `prism_cards.h` (Wi-Fi / vCard /
ticket payloads) and `prism_issuers.h` (ticket issuers). All functions are
documented at their declarations. Example (`examples/encode_decode.c`,
build and run with `make example`):

```c
#include "prism.h"

char err[256];
const char *text = "Hello from Comb Code";
prism_encode_png((const uint8_t *)text, strlen(text), -1, 1,
                 PRISM_MODE_COLOR, PRISM_TYPE_TEXT, 12, "hello.png", err, sizeof err);
uint8_t *out; size_t out_len; int out_type;
prism_decode_png("hello.png", &out, &out_len, &out_type, err, sizeof err);
printf("%.*s
", (int)out_len, out);   /* Hello from Comb Code */
free(out);
```

### API reference (encoder/decoder, `prism.h`)

- `prism_encode_png(data, len, size, ecc, mode, type, scale, out_png, err, errlen)` —
  encode payload bytes and write a PNG. `size` -1 = automatic or 0..5;
  `ecc` 0..3 (10/20/30/40% repair data); `mode` color or black-and-white;
  `type` text or binary; `scale` pixels per cell unit.
- `prism_encode_rgba(...)` — same, to an in-memory RGBA image.
- `prism_decode_png(in_png, &out, &out_len, &out_type, err, errlen)` —
  decode a clean PNG; the payload is only returned when its CRC-32 passes.
- `prism_capacity_payload(size, ecc, mode)` — maximum payload bytes.

The phone-camera reader (photos: glare, blur, perspective) is in `reader/`,
with its own README.

## License

Comb Code, Copyright (c) 2026 Avi Shor. Free to use, with or without credit.
No warranty. See LICENSE.md in the Comb Code repo.
