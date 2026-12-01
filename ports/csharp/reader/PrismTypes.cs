// PrismTypes.cs - shared reader types, worker-global flags, deadlines.
// Transliterated from ports/c/reader/prism_reader.h and prism_decode.c.
using System;
using System.Diagnostics;

namespace Prism.Reader
{
    internal struct PrismHeader : IEquatable<PrismHeader>
    {
        public int Size, Ecc, Mode, Type, Length;
        public bool Equals(PrismHeader o) => Size == o.Size && Ecc == o.Ecc && Mode == o.Mode && Type == o.Type && Length == o.Length;
        public override bool Equals(object o) => o is PrismHeader h && Equals(h);
        public override int GetHashCode() => HashCode.Combine(Size, Ecc, Mode, Type, Length);
    }

    internal sealed class PrismErr { public string Stage = ""; public string Msg = ""; }

    internal sealed class PrismPayload
    {
        public byte[] Bytes;
        public int NBytes;
        public string Text;          // utf-8 text when header.type == 0, else null
        public PrismHeader Header;
        public int Corrected, Erasures;
        public string Variant;       // "original" | "generator-whitened" | "palette mixing"
    }

    internal struct PrismPointConf { public double X, Y, Confidence; }
    internal struct PrismGlareSample { public int At; public double[] Cv; }

    internal sealed class PrismClassify
    {
        public PrismHeader Header;
        public PrismHeader[] Headers = new PrismHeader[12]; public int NHeaders;
        public float[] Stream; public int NStream;
        public int[] ExtGlare; public int NExtGlare;
        public PrismGlareSample[] GlareSamples; public int NGlare;
        public float[] Hb = new float[24];
        public double Sigma;
        public PrismPointConf[] Points; public int NPoints;
        public double KnownMatch;
        public PrismPayload MixDecoded;
    }

    internal static class Flags
    {
        public static int Calmed, Dd, Veil, Mix, Pq, Direct;
        public static double PageCapS;
        public static int CapStopped;
        public static double CfgMinRadius = 4;
        public static int NoLogo;
        public static double FbMs;
    }

    internal static class Budget
    {
        private static readonly Stopwatch SW = Stopwatch.StartNew();
        public static double Now() => SW.Elapsed.TotalSeconds + 1000.0;
        private static double budgetDeadline, fastDeadline, overallDeadline;
        public static void BudgetSet(double secondsFromNow) { budgetDeadline = secondsFromNow > 0 ? Now() + secondsFromNow : 0; }
        public static double BudgetDeadline => budgetDeadline;
        public static void FastDeadlineSet(double v) { fastDeadline = v; }
        public static double FastDeadlineGet() => fastDeadline;
        public static void OverallDeadlineSet(double v) { overallDeadline = v; }
        public static double OverallDeadlineGet() => overallDeadline;
        public static bool FastDeadlineHit() => fastDeadline != 0 && Now() > fastDeadline;
        public static bool BudgetExceeded() => budgetDeadline != 0 && Now() > budgetDeadline;
    }

    /* C fmax/fmin semantics: a NaN operand yields the other operand. */
    internal static class Cm
    {
        public static double Fmax(double a, double b) { if (double.IsNaN(a)) return b; if (double.IsNaN(b)) return a; return a > b ? a : b; }
        public static double Fmin(double a, double b) { if (double.IsNaN(a)) return b; if (double.IsNaN(b)) return a; return a < b ? a : b; }
        public static double Clamp01(double a) => Fmax(0, Fmin(1, a));
    }
}
