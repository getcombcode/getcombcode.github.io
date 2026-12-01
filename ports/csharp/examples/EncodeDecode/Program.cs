// Comb Code C# example: encode a text payload to a PNG, decode it back.
using System;
using PrismCode;

const string text = "Hello from Comb Code";
byte[] payload = System.Text.Encoding.UTF8.GetBytes(text);

// Encode: automatic size, 20% repair data, color mode, 12 px per cell unit.
Comb.EncodePng(payload, "hello.png", -1, 1, PrismMode.Color, PrismType.Text, 12);
Console.WriteLine($"encoded {payload.Length} bytes -> hello.png");

// Decode it back. The payload is only returned when its CRC-32 passes.
PrismDecodeResult r = Comb.DecodePng("hello.png");
string outText = System.Text.Encoding.UTF8.GetString(r.Bytes);
Console.WriteLine($"decoded {r.Bytes.Length} bytes: {outText}");

bool ok = outText == text;
Console.WriteLine("round-trip " + (ok ? "OK" : "MISMATCH"));
return ok ? 0 : 1;
