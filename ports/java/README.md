# Comb Code — Java 17 port

A Java port of the live Comb Code JavaScript encoder/decoder
(source of truth: `comb.html` in https://github.com/getcombcode/getcombcode.github.io).

Comb Code by Avi Shor. Free to use, with or without credit. See LICENSE.md in the repo above. No warranty.

**Standard library only** (`javax.imageio` for PNG) — no dependencies. Java 17+.

## What it does

- **Encoder**: payload bytes → Comb Code PNG. Colour mode (8 colours, 3 bits/cell,
  cyclic Gray) and black-and-white mode, all six grid sizes (21x24 to 113x130 cells),
  auto-size, 4 ECC levels (10/20/30/40% repair data), GF(256)/0x11D Reed-Solomon,
  triplicated CRC-4 header, payload CRC-32, seeded cell shuffle, PADK padding,
  filled-corner gap pattern, fixed ring and pilot cells — exactly as the live site.
- **Decoder**: reads a clean/perfect PNG produced by any conforming encoder
  (this port, the Python port, or the live site's creator) and returns the payload
  bytes with header CRC-4 and payload CRC-32 verification. This is not the full
  robust camera pipeline (no perspective/glare/blur recovery).
- **CLI** for both.

## Build and use

```bash
javac -d out src/Prism.java src/PrismCli.java

# make a code (auto size, 20% repair data, colour)
java -cp out PrismCli encode --text "Hello from Comb & friends" --out code.png

# raw bytes, fixed size, black & white (mode 1), 30% repair data
java -cp out PrismCli encode --input payload.bin --out code.png --size 3 --ecc 2 --mode 1

# decode back to bytes
java -cp out PrismCli decode code.png --out payload.bin
```

Options: `--size -1..5` (-1 = auto grow to fit), `--ecc 0..3`, `--mode 0|1`
(0 = colour, 1 = black & white), `--radius N` (pixels per cell, default 12),
`--type 0|1`, `--logo 0|1`, `--symbols out.json` (dump the symbol grid, for testing).

As a library: `Prism.encode(byte[], size, ecc, mode, type, logo)`,
`Prism.render(code, radius)` → `BufferedImage`, `Prism.decodeImage(BufferedImage)`,
`Prism.capacity(size, ecc, mode)`, `Prism.layout(size)`.

## Compatibility with the live site (verified)

- The encoder produces **bit-identical symbol grids** to the live JS encoder
  (`Prism.encode`) on every tested case — same RS codewords, same shuffle,
  same padding, same header.
- PNGs written by this port **decode to identical bytes in the live JS reader**
  (`fast-reader.html` worker, run unmodified) on every case the live reader can
  handle (see limits below).
- This decoder reads **PNGs created by the live JS creator** back to the exact
  original bytes, on the full test set: empty, 1 byte, text with `&` and
  unicode, ~1 KB, and maximum-size payloads (4,561 bytes colour / 1,523 bytes
  black-and-white at size 5, ECC 0).

## Known limits (honest)

- The decoder expects a clean, axis-aligned PNG straight from an encoder. Photos
  of codes need the site's full reader.
- The live site's own readers currently fail on the largest multi-block clean
  codes (e.g. ~1 KB+ at size 4-5) **even on PNGs the site's own creator made**;
  this decoder reads those fine. That is a live-reader limitation, not a port
  difference.
- `--logo 1` (centre-out data order) is a dormant upstream flag: the live UI
  never emits it and the live readers reject it. This port encodes and decodes
  it for completeness.
- CLI `--text` with non-ASCII needs a UTF-8 locale (`LANG=C.UTF-8`); `--input`
  files are always raw bytes.

## Comb Code Secure (password lock + maker signatures)

`PrismSecure.java` ports the live site's Comb Code Secure module (`comb-secure.html`),
standard library only, including a from-scratch Argon2id (RFC 9106) and Blake2b
(RFC 7693). Wire format is byte-compatible with the live site, v2 and legacy v1.

- **Password lock**: AES-256-GCM, key from Argon2id (128 MiB, 3 passes, default)
  or PBKDF2-SHA256 600,000 iterations. Whole header authenticated as AAD.
- **Signatures**: ECDSA P-256/SHA-256, raw 64-byte r||s signatures, maker
  fingerprint = first 8 hex of SHA-256(public key), dashed.
- **Passphrase generator** (140 bits) and **password strength** estimate, same as the site.

```bash
javac -d out src/PrismSecure.java src/PrismSecureCli.java

java -Xmx2g -cp out PrismSecureCli keygen --out maker.json        # prints fingerprint
java -Xmx2g -cp out PrismSecureCli seal --in file --out file.psc --password 'S3cret' [--kdf argon2id|pbkdf2] [--signkey maker.json]
java -Xmx2g -cp out PrismSecureCli open --in file.psc --out file --password 'S3cret' [--trusted FING-ERPR-INTS,...]
java -cp out PrismSecureCli passphrase
```

`-Xmx2g` is for the default 128 MiB Argon2id memory; PBKDF2 needs no extra heap.
Key files accept both this port's `{"publicKey":[...],"privateScalar":[...]}` and the
live site's `{"publicKey":{...},"privateJwk":{...}}` JSON.

### Compatibility with the live JS module (verified)

- Java-sealed codes open in the live JS module and JS-sealed codes open here,
  for Argon2id, PBKDF2, sign-only and encrypt+sign (empty and 1000-byte payloads,
  ASCII and non-ASCII passwords — passwords are NFKC-normalised exactly as the site).
- Legacy v1 (PBKDF2-only) codes open identically in both.
- From-scratch Argon2id matches hash-wasm/argon2-cffi byte for byte
  (8192 KiB t=1/t=3 and 131072 KiB t=3 vectors); Blake2b matches RFC 7693 vectors.
- Wrong-password, tampered-code and forged-signature rejection verified both directions.
- Full suite: 15/15 cross-compat checks pass, plus v1 parity.

## Install

No dependencies. Java 17+.

```bash
javac -d out src/*.java examples/EncodeDecode.java
java -cp out EncodeDecode
```

`pom.xml` carries the package metadata (`mvn package` builds the jar from `src/`).

## Example

`examples/EncodeDecode.java`:

```java
byte[] payload = "Hello from Comb Code".getBytes(StandardCharsets.UTF_8);
Comb.Code code = Comb.encode(payload, -1, 1, 0, 0, 0);
ImageIO.write(Comb.render(code, 12), "png", new File("hello.png"));
Comb.Decoded d = Comb.decodeImage(ImageIO.read(new File("hello.png")));
System.out.println(new String(d.payload, StandardCharsets.UTF_8));
```

## API reference (`Comb`)

- `Comb.encode(payload, size, ecc, mode, type, logo)` returns a `Comb.Code`.
  `size` -1 is automatic, 0..5 fixed; `ecc` 0..3 is 10/20/30/40% repair data;
  `mode` 0 color, 1 black-and-white; `type` 0 text, 1 binary; `logo` 0.
  `Comb.encode(payload)` uses the defaults.
- `Comb.render(code, radius)` returns a `BufferedImage`; `radius` is pixels per cell unit.
- `Comb.decodeImage(image)` returns a `Comb.Decoded`; the payload is only returned
  when the header CRC-4 and payload CRC-32 pass.
- `Comb.capacity(size, ecc, mode)` returns the payload capacity.

## Photo reader

`src/PrismReader.java` reads codes from photos: detection, hypothesis search,
Reed-Solomon recovery, distance-fit recovery and the page retry chain. It is a
port of the live reader (`fast-reader.html`) and needs only the JDK.

```bash
java -cp out PrismReader scene.rgba WIDTH HEIGHT chain
```

`scene.rgba` is raw RGBA bytes. Modes: `chain` (full retry chain), `fast`
(single worker pass), `mix` (palette-mix attempt); with no mode it runs the
first detection stage only. The output is one JSON line with `ok`, and on
success the payload.

Limits: the reader has no `dd`, `pq` or `veil` recovery variants (the C, C++ and
C# readers have them), canvas resizes are approximated, and there is no
wall-clock cap. Synthetic bench scenes only, no physical-camera tests.

## License

Comb Code, Copyright (c) 2026 Avi Shor. Free to use, with or without credit.
No warranty.
