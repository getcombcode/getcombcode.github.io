# Comb Code camera reader — C++ (C++17) port

A C++17 port of the live Comb Code photo/camera reader: detection, hypothesis
search, palette-mix recovery, distance-fit recovery and the full retry chain.
It reads real photos, not only clean PNGs. The clean-PNG encoder/decoder is in
the parent folder.

Build: `make` (produces `cli` and `libprism_reader.a`; the C++ wrapper is
`prism_reader.hpp`). The Makefile passes `-ffp-contract=off` so floating point
stays bit-identical with the JavaScript reader.

Run: `./cli scene.raw`, where the file is 8 bytes little-endian width and
height followed by RGBA bytes. Prints `OK <text>`, `OKBIN <hex>` or `FAIL`.
A result is only returned when the header CRC and payload CRC-32 pass.

## Verified status

Method: 772 synthetic scenes from the bench kit, run sequentially, each result
compared to the live JavaScript reader's result for the same image
(`../../reader-verify/verify_vs_live.py`).

| Result | Scenes |
|---|---|
| Read, payload identical to live reader | 728 |
| Both fail | 44 |
| Live reader reads, port does not | 0 |
| Wrong payload | 0 |
| Port reads, live reader does not | 0 |

The live reader reads 728 of the 772 scenes; the port matches it on every
scene, with per-scene classification identical to the C port. Timing: the
reader stops a page read after 6 seconds, as the live one does. Run
verification one process at a time; under heavy parallel load a few borderline
scenes time out. This is a synthetic-scene result, not a physical-camera
result.

Comb Code, Copyright (c) 2026 Avi Shor. Free to use, with or without credit.
No warranty.
