// Comb Code camera-reader CLI: read a Comb Code from a raw RGBA file.
// usage: prism-reader <raw> [--chain]
// raw = 8 bytes little-endian width and height followed by RGBA bytes.
// Runs the full retry chain; --chain is accepted for explicitness.
// Prints OK <text> / OKBIN <hex> / FAIL <stage>. A result is only printed
// when the header CRC and payload CRC-32 pass.
using System;

namespace Prism.Reader
{
    internal static class Program
    {
        private static int Main(string[] args)
        {
            if (args.Length < 1) { Console.Error.WriteLine("usage: prism-reader <raw> [--chain]"); return 2; }
            byte[] raw;
            if (args[0] == "/dev/stdin") { using var ms = new System.IO.MemoryStream(); Console.OpenStandardInput().CopyTo(ms); raw = ms.ToArray(); }
            else if (System.IO.File.Exists(args[0])) raw = System.IO.File.ReadAllBytes(args[0]);
            else { Console.Error.WriteLine("usage: prism-reader <raw> [--chain]"); return 2; }
            if (raw.Length < 8) return 2;
            int w = BitConverter.ToInt32(raw, 0), h = BitConverter.ToInt32(raw, 4);
            if (w <= 0 || h <= 0 || raw.Length != 8L + (long)w * h * 4) return 2;
            byte[] px = new byte[checked(w * h * 4)]; Array.Copy(raw, 8, px, 0, px.Length);
            var result = new PrismRead();
            int rc = Chain.Read(px, w, h, result);
            if (rc == 0 && result.Ok)
            {
                if (result.Payload.Text != null) Console.WriteLine("OK " + result.Payload.Text);
                else Console.WriteLine("OKBIN " + Convert.ToHexString(result.Payload.Bytes, 0, result.Payload.NBytes).ToLowerInvariant());
            }
            else Console.WriteLine("FAIL " + result.Err.Stage);
            return 0;
        }
    }
}
