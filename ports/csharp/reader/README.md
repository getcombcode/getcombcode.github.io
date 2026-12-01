# Comb Code camera reader — C# (.NET 8)

A .NET 8 port of the live Comb Code photo/camera reader: detection, hypothesis
search, palette-mix recovery, distance-fit recovery and the full retry chain.
It reads real photos, not only clean PNGs. Standard library only, no NuGet
packages. The clean-PNG encoder/decoder is in the parent folder.

Build: `dotnet build -c Release -o build` (produces `build/prism-reader`).

Run: `./build/prism-reader scene.raw`, where the file is 8 bytes little-endian
width and height followed by RGBA bytes. Prints `OK <text>`, `OKBIN <hex>` or
`FAIL <stage>`. A result is only returned when the header CRC and payload
CRC-32 pass.

## Verified status

Method: 772 synthetic scenes from the bench kit, run sequentially, each result
compared to the live JavaScript reader's result for the same image
(`../../reader-verify/verify_vs_live.py`).

| Result | Scenes |
|---|---|
| Read, payload identical to live reader | 722-723 |
| Both fail | 44 |
| Live reader reads, port does not | 5-6 |
| Wrong payload | 0 |
| Port reads, live reader does not | 0 |

The live reader reads 728 of the 772 scenes. The 5 to 6 scenes the port misses are
wall-clock budget cutoffs, not wrong reads: the retry chain gives each attempt
a 450 ms budget and each page 6 seconds (as the live reader does), and the
managed distance-fit read runs about 2x slower than the C port, so those
attempts are cut off. Timing: run verification one process at a time; under
heavy parallel load more borderline scenes time out. This is a
synthetic-scene result, not a physical-camera result.

Comb Code, Copyright (c) 2026 Avi Shor. Free to use, with or without credit.
No warranty.
