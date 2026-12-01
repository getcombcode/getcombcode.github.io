// Comb Code photo reader - Java port.
// Port of the live JavaScript reader (fast-reader.html): detection, hypothesis
// search, Reed-Solomon recovery, distance-fit recovery and the page retry chain.
// No dependencies beyond the JDK.
// Floating point follows the JS reference: doubles everywhere except float stores
// (Float32Array); Math.round = floor(x+0.5); Uint8ClampedArray = clamp + round-half-even.
import java.util.*;

public final class PrismReader {
    static final double S3 = Math.sqrt(3.0);
    static final double Q = 3 * S3;
    static final int[][] SIZES = {{21, 24}, {29, 33}, {41, 47}, {57, 66}, {81, 94}, {113, 130}};

    static double clamp(double x) { return Math.max(0.0, Math.min(1.0, x)); }

    static int u8(double v) { // Uint8ClampedArray store semantics
        return (int) Math.rint(Math.min(255.0, Math.max(0.0, v)));
    }

    static int jsround(double x) { return (int) Math.floor(x + 0.5); }

    // JS mulberry-style rng
    static final class Rng {
        long state;
        Rng(long seed) { state = seed & 0xFFFFFFFFL; }
        double next() {
            state = (state + 0x6D2B79F5L) & 0xFFFFFFFFL;
            long s = state;
            long t = ((s ^ (s >>> 15)) * (1 | s)) & 0xFFFFFFFFL;
            t = (((t + (((t ^ (t >>> 7)) * (61 | t)) & 0xFFFFFFFFL)) & 0xFFFFFFFFL)) ^ t;
            return (double) ((t ^ (t >>> 14)) & 0xFFFFFFFFL) / 4294967296.0;
        }
    }

    static double median(double[] a) {
        double[] b = a.clone();
        Arrays.sort(b);
        return b[b.length >> 1];
    }

    // GF(256) 0x11D
    static final int[] EXP = new int[512];
    static final int[] LOG = new int[256];
    static {
        int z = 1;
        for (int i = 0; i < 255; i++) {
            EXP[i] = z;
            LOG[z] = i;
            z <<= 1;
            if ((z & 256) != 0) z ^= 0x11d;
        }
        for (int i = 255; i < 512; i++) EXP[i] = EXP[i - 255];
    }

    static int gfMul(int a, int b) { return (a != 0 && b != 0) ? EXP[LOG[a] + LOG[b]] : 0; }

    static int gfDiv(int a, int b) {
        if (b == 0) throw new ArithmeticException("GF division by zero");
        return a != 0 ? EXP[(LOG[a] + 255 - LOG[b]) % 255] : 0;
    }

    static int peval(int[] p, int x) {
        int y = 0;
        for (int i = p.length - 1; i >= 0; i--) y = gfMul(y, x) ^ p[i];
        return y;
    }

    static int[] pmul(int[] a, int[] b) {
        int[] o = new int[a.length + b.length - 1];
        for (int i = 0; i < a.length; i++) {
            if (a[i] != 0)
                for (int j = 0; j < b.length; j++) o[i + j] ^= gfMul(a[i], b[j]);
        }
        return o;
    }

    static int[] syndromes(int[] r, int n) {
        int[] s = new int[n];
        for (int j = 0; j < n; j++) {
            int y = 0, ej = EXP[j];
            for (int v : r) y = gfMul(y, ej) ^ v;
            s[j] = y;
        }
        return s;
    }

    static int[] bm(int[] s) {
        int[] c = new int[s.length + 1];
        int[] b = new int[s.length + 1];
        c[0] = b[0] = 1;
        int L = 0, m = 1, bb = 1;
        for (int n = 0; n < s.length; n++) {
            int d = s[n];
            for (int i = 1; i <= L; i++) d ^= gfMul(c[i], s[n - i]);
            if (d == 0) { m++; continue; }
            int[] t = c.clone();
            int v = gfDiv(d, bb);
            for (int i = 0; i + m < c.length; i++) c[i + m] ^= gfMul(v, b[i]);
            if (2 * L <= n) {
                L = n + 1 - L;
                b = t;
                bb = d;
                m = 1;
            } else m++;
        }
        return Arrays.copyOf(c, L + 1);
    }

    static final class RsResult { int[] bytes; int corrected; }

    static RsResult rsDecode(int[] input, int nsym, int[] erasures) {
        int[] r = input.clone();
        int[] s = syndromes(r, nsym);
        boolean zero = true;
        for (int v : s) zero &= v == 0;
        if (zero) { RsResult o = new RsResult(); o.bytes = r; o.corrected = 0; return o; }
        if (erasures.length > nsym) throw new IllegalArgumentException("Too many erasures");
        int[] G = {1};
        int[] T = s.clone();
        for (int p : erasures) {
            if (p < 0 || p >= r.length) throw new IllegalArgumentException("Erasure index");
            int X = EXP[r.length - 1 - p];
            G = pmul(G, new int[]{1, X});
            for (int j = 0; j < T.length - 1; j++) T[j] = gfMul(T[j], X) ^ T[j + 1];
            T = Arrays.copyOf(T, T.length - 1);
        }
        int[] E = bm(T);
        if (2 * (E.length - 1) + erasures.length > nsym)
            throw new IllegalArgumentException("RS correction limit");
        int[] loc = pmul(G, E);
        List<Integer> pos = new ArrayList<>();
        for (int p = 0; p < r.length; p++) {
            int e = r.length - 1 - p;
            if (peval(loc, EXP[(255 - e) % 255]) == 0) pos.add(p);
        }
        if (pos.size() != loc.length - 1) throw new IllegalArgumentException("RS roots");
        int[] omega = Arrays.copyOf(pmul(s, loc), nsym);
        int[] der = new int[Math.max(1, loc.length - 1)];
        for (int i = 1; i < loc.length; i += 2) der[i - 1] = loc[i];
        for (int p : pos) {
            int e = r.length - 1 - p;
            int X = EXP[e];
            int xi = EXP[(255 - e) % 255];
            r[p] ^= gfDiv(gfMul(X, peval(omega, xi)), peval(der, xi));
        }
        for (int v : syndromes(r, nsym))
            if (v != 0) throw new IllegalArgumentException("RS syndrome check");
        RsResult o = new RsResult();
        o.bytes = r;
        o.corrected = pos.size();
        return o;
    }

    static final int[] CRC_TABLE = new int[256];
    static {
        for (int n = 0; n < 256; n++) {
            int c = n;
            for (int k = 0; k < 8; k++) c = ((c & 1) != 0) ? (0xEDB88320 ^ (c >>> 1)) : (c >>> 1);
            CRC_TABLE[n] = c;
        }
    }

    static long crc32(byte[] bytes) {
        int c = 0xFFFFFFFF;
        for (byte b : bytes) c = CRC_TABLE[(c ^ b) & 255] ^ (c >>> 8);
        return (c ^ 0xFFFFFFFF) & 0xFFFFFFFFL;
    }

    static int crc4(int[] bits) {
        int r = 0;
        for (int b : bits) {
            int f = ((r >> 3) & 1) ^ b;
            r = (r << 1) & 15;
            if (f != 0) r ^= 3;
        }
        return r;
    }

    // Bit-exact port of V8 12.4 (Node 22) Math.cbrt: FreeBSD-derived e_cbrt.
    static double cbrtExact(double x) {
        final double E = 1.41428571428571436819e+00;
        final double F = 1.60714285714285720630e+00;
        final double G = 3.57142857142857150787e-01;
        final double P0 = 1.87595182427177009643;
        final double P1 = -1.88497979543377169875;
        final double P2 = 1.621429720105354466140;
        final double P3 = -0.758397934778766047437;
        final double P4 = 0.145996192886612446982;
        if (Double.isNaN(x) || Double.isInfinite(x)) return x + x;
        long bits = Double.doubleToRawLongBits(x);
        long hx = (bits >>> 32) & 0xFFFFFFFFL;
        long low = bits & 0xFFFFFFFFL;
        long sign = hx & 0x80000000L;
        hx ^= sign;
        if (hx >= 0x7FF00000L) return x + x;
        double t;
        if (hx < 0x00100000L) {
            if ((hx | low) == 0) return x;
            t = Double.longBitsToDouble(0x43500000L << 32) * x;
            long high = (Double.doubleToRawLongBits(t) >>> 32) & 0xFFFFFFFFL;
            t = Double.longBitsToDouble(((sign | ((high & 0x7FFFFFFFL) / 3 + 696219795L)) << 32));
        } else {
            t = Double.longBitsToDouble(((sign | (hx / 3 + 715094163L)) << 32));
        }
        double r = (t * t) * (t / x);
        t = t * ((P0 + r * (P1 + r * P2)) + ((r * r) * r) * (P3 + r * P4));
        t = Double.longBitsToDouble((Double.doubleToRawLongBits(t) + 0x80000000L) & 0xFFFFFFFFC0000000L);
        double s = t * t;
        r = x / s;
        double w = t + t;
        r = (r - t) / (w + r);
        return t + t * r;
    }

    static double lin(double x) { return x <= .04045 ? x / 12.92 : Math.pow((x + .055) / 1.055, 2.4); }
    static double srgb(double x) { return x <= .0031308 ? 12.92 * x : 1.055 * Math.pow(x, 1 / 2.4) - .055; }

    static final float[] LUT = new float[256];
    static {
        for (int i = 0; i < 256; i++) LUT[i] = (float) lin(i / 255.0);
    }

    // Exact JS doubles (V8 pow differs 1 ulp; captured from the live reader)
    static final double[][] PAL = {
        {0x1.6723eea8d3709p-7, 0x1.6723eea8d3709p-7, 0x1.6723eea8d3709p-7},
        {0x1.bfa0200597bdap-6, 0x1.ac82559cb3644p-4, 0x1.0000000000000p+0},
        {0x0.0p+0, 0x1.ead2e8faec526p-2, 0x1.634328d4bbe97p-1},
        {0x1.adefa9761c020p-6, 0x1.cd9ac9cb2aef2p-2, 0x1.a2c83a3e6566cp-4},
        {0x1.d381aa9ef2e82p-1, 0x1.1ddecaa307b85p-1, 0x1.2b4e09b3f0ae3p-7},
        {0x1.dc377d8cc0fd5p-1, 0x1.b2a60a1263b0ap-3, 0x0.0p+0},
        {0x1.5becfd96a2698p-1, 0x1.3d8f839b79c0bp-6, 0x1.7e47c775d2428p-5},
        {0x1.d92ab686ff782p-2, 0x1.18c2a5a8a8044p-7, 0x1.5e1ed0a40daacp-2},
        {0x1.0000000000000p+0, 0x1.0000000000000p+0, 0x1.0000000000000p+0},
    };

    static double[] lab(double[] c) {
        double x = (.4124564 * c[0] + .3575761 * c[1] + .1804375 * c[2]) / .95047;
        double y = .2126729 * c[0] + .7151522 * c[1] + .072175 * c[2];
        double z = (.0193339 * c[0] + .119192 * c[1] + .9503041 * c[2]) / 1.08883;
        double a = f2(x), b = f2(y), d = f2(z);
        return new double[]{116 * b - 16, 500 * (a - b), 200 * (b - d)};
    }
    private static double f2(double v) { return v > .008856 ? cbrtExact(v) : 7.787 * v + 16.0 / 116; }

    static final double[][] LAB = {
        {0x1.388abb756f4ecp+3, -0x1.f0e4c11d40000p-19, 0x1.8d83cd9800000p-20},
        {0x1.701fff75d39efp+5, 0x1.5ef317ac27601p+5, -0x1.544c9f90db45cp+6},
        {0x1.13d57192abe16p+6, -0x1.b0f9e39eca274p+4, -0x1.b7b360bee678ap+4},
        {0x1.025d357027ea8p+6, -0x1.b64762c21c7cap+5, 0x1.1ab1016fd7203p+5},
        {0x1.461393c5e005ep+6, 0x1.9fab821148ad2p+1, 0x1.4060baa61786bp+6},
        {0x1.06ddaae2901f5p+6, 0x1.419a38eeff187p+5, 0x1.228a962cc0506p+6},
        {0x1.79a02ad399a36p+5, 0x1.0960f5d9e62fdp+6, 0x1.079ae1cc6d591p+5},
        {0x1.54fd74a5d8299p+5, 0x1.17bfea572e3b4p+6, -0x1.0f68a1fb2d32bp+5},
        {0x1.900001037cd35p+6, -0x1.179ec93cc0000p-16, 0x1.bf64752e00000p-18},
    };

    static double dist(double[] a, double[] b) {
        return (a[0] - b[0]) * (a[0] - b[0]) + (a[1] - b[1]) * (a[1] - b[1]) + (a[2] - b[2]) * (a[2] - b[2]);
    }
    // ===== geometry =====

    static final class Warp { double W, H; double[] p; }

    static final class Hm { // homography (+ optional nonlinear warp)
        final double[] v = new double[8];
        Warp warp;
    }

    static double[] solve(double[][] a, double[] b) {
        int n = b.length;
        double[][] m = new double[n][n + 1];
        for (int i = 0; i < n; i++) {
            System.arraycopy(a[i], 0, m[i], 0, n);
            m[i][n] = b[i];
        }
        for (int j = 0; j < n; j++) {
            int p = j;
            for (int k = j + 1; k < n; k++)
                if (Math.abs(m[k][j]) > Math.abs(m[p][j])) p = k;
            if (Math.abs(m[p][j]) < 1e-10) throw new IllegalArgumentException("Singular geometry");
            double[] tmp = m[j]; m[j] = m[p]; m[p] = tmp;
            double v = m[j][j];
            for (int k = j; k <= n; k++) m[j][k] /= v;
            for (int i = 0; i < n; i++) {
                if (i != j) {
                    v = m[i][j];
                    for (int k = j; k <= n; k++) m[i][k] -= v * m[j][k];
                }
            }
        }
        double[] out = new double[n];
        for (int i = 0; i < n; i++) out[i] = m[i][n];
        return out;
    }

    static Hm homography(double[][] src, double[][] dst) {
        double[][] a = new double[8][8];
        double[] b = new double[8];
        for (int i = 0; i < 4; i++) {
            double x = src[i][0], y = src[i][1], u = dst[i][0], v = dst[i][1];
            a[2 * i] = new double[]{x, y, 1, 0, 0, 0, -u * x, -u * y};
            a[2 * i + 1] = new double[]{0, 0, 0, x, y, 1, -v * x, -v * y};
            b[2 * i] = u;
            b[2 * i + 1] = v;
        }
        Hm h = new Hm();
        double[] r = solve(a, b);
        System.arraycopy(r, 0, h.v, 0, 8);
        return h;
    }

    static double[] mapH(Hm h, double x, double y) {
        Warp w = h.warp;
        if (w != null) {
            double[] p = w.p;
            double u = 2 * x / w.W - 1, v2 = 2 * y / w.H - 1;
            double p6 = p.length > 6 ? p[6] : 0, p7 = p.length > 7 ? p[7] : 0;
            double p8 = p.length > 8 ? p[8] : 0, p9 = p.length > 9 ? p[9] : 0;
            x += (1 - u * u) * (p[0] + p[1] * v2) + p[2] * (1 - v2 * v2) + p6 * u * (1 - u * u) + p8 * u * (1 - v2 * v2);
            y += (1 - v2 * v2) * (p[3] + p[4] * u) + p[5] * (1 - u * u) + p7 * v2 * (1 - u * u) + p9 * v2 * (1 - v2 * v2);
        }
        double[] A = h.v;
        double o = A[6] * x + A[7] * y + 1;
        return new double[]{(A[0] * x + A[1] * y + A[2]) / o, (A[3] * x + A[4] * y + A[5]) / o};
    }

    // ===== layout =====

    static final int ROLE_DATA = 0, ROLE_RING = 1, ROLE_PILOT = 2, ROLE_GAP = 3, ROLE_HEADER = 4;

    static final class Cell {
        int i, j;
        double x, y;
        int role;
        int symbol;
        int pi, pj;
        int index;
        int header;
    }

    static final class Layout {
        int size, C, R;
        double W, H;
        Cell[] cells, headers, data, known;
        java.util.Map<Integer, Integer> dataPos;
        Cell[] cd;
    }

    private static final Layout[] LAYOUT_CACHE = new Layout[6];

    static Layout layout(int size) {
        if (LAYOUT_CACHE[size] != null) return LAYOUT_CACHE[size];
        if (size < 0 || size >= SIZES.length) throw new IllegalArgumentException("Unknown size");
        int C = SIZES[size][0], R = SIZES[size][1];
        List<Cell> cells = new ArrayList<>(), M = new ArrayList<>(), known = new ArrayList<>();
        for (int j = 0; j < R; j++) {
            for (int i = 0; i < C; i++) {
                int role = ROLE_DATA, symbol = -1;
                int pi = (i - 2) / 5, pj = (j - 2) / 5;
                if (j <= 2 && i <= 2) { role = ROLE_GAP; symbol = 8; }
                else if (j == 0 || j == R - 1 || i == 0 || i == C - 1) { role = ROLE_RING; symbol = (j * 5 + i * 3) % 8; }
                else if (i % 5 == 2 && j % 5 == 2) { role = ROLE_PILOT; symbol = (pi * 2 + pj * 3) % 9; }
                Cell c = new Cell();
                c.i = i; c.j = j;
                c.x = S3 * (i + .5 + .5 * (j & 1));
                c.y = 1 + 1.5 * j;
                c.role = role; c.symbol = symbol; c.pi = pi; c.pj = pj;
                c.index = cells.size();
                cells.add(c);
                if (role == ROLE_DATA) M.add(c);
                else if (role != ROLE_GAP) known.add(c);
            }
        }
        List<Cell> headers = new ArrayList<>();
        for (int n = 0; n < 72; n++) {
            Cell c = M.get((int) ((n + .5) * M.size() / 72));
            c.role = ROLE_HEADER;
            c.header = n;
            headers.add(c);
        }
        List<Cell> data = new ArrayList<>();
        for (Cell c : cells) if (c.role == ROLE_DATA) data.add(c);
        Rng rand = new Rng(0x5EED ^ size);
        for (int i = data.size() - 1; i > 0; i--) {
            int j = (int) (rand.next() * (i + 1));
            Cell t = data.get(i);
            data.set(i, data.get(j));
            data.set(j, t);
        }
        Layout l = new Layout();
        l.size = size; l.C = C; l.R = R;
        l.W = S3 * (C + .5);
        l.H = 2 + 1.5 * (R - 1);
        l.cells = cells.toArray(new Cell[0]);
        l.headers = headers.toArray(new Cell[0]);
        l.data = data.toArray(new Cell[0]);
        l.known = known.toArray(new Cell[0]);
        LAYOUT_CACHE[size] = l;
        return l;
    }

    static int knownSymbol(Cell c, int mode) {
        if (mode != 0) {
            if (c.role == ROLE_RING) return 0;
            return (c.pi + c.pj) % 2 == 0 ? 0 : 8;
        }
        return c.symbol;
    }

    static double[][] corners(Layout l) {
        return new double[][]{{0, 0}, {l.W, 0}, {l.W, l.H}, {0, l.H}};
    }

    // ===== image sampling =====

    static final class Frame {
        int w, h;
        float[] p; // linear RGB, 3 per pixel
        byte[] rgba; // original pixels (mix-mode palette fit reads these)
        Frame(int w, int h, byte[] rgba) {
            this.w = w;
            this.h = h;
            this.rgba = rgba;
            p = new float[w * h * 3];
            for (int i = 0; i < w * h; i++) {
                p[3 * i] = LUT[rgba[4 * i] & 0xFF];
                p[3 * i + 1] = LUT[rgba[4 * i + 1] & 0xFF];
                p[3 * i + 2] = LUT[rgba[4 * i + 2] & 0xFF];
            }
        }
    }

    static double[] pixel(Frame f, double x, double y) {
        if (x < 0 || y < 0 || x >= f.w - 1 || y >= f.h - 1) return new double[]{1, 1, 1};
        int i = (int) Math.floor(x), j = (int) Math.floor(y);
        double a = x - i, b = y - j;
        int k = (j * f.w + i) * 3;
        float[] p = f.p;
        double[] o = new double[3];
        for (int c = 0; c < 3; c++)
            o[c] = (p[k + c] * (1 - a) + p[k + 3 + c] * a) * (1 - b)
                 + (p[k + f.w * 3 + c] * (1 - a) + p[k + f.w * 3 + 3 + c] * a) * b;
        return o;
    }

    static final double[][] OFF = new double[7][2];
    static {
        OFF[0] = new double[]{0, 0};
        for (int k = 0; k < 6; k++)
            OFF[k + 1] = new double[]{.45 * Math.cos(k * Math.PI / 3), .45 * Math.sin(k * Math.PI / 3)};
    }

    static final class MeshPt { double x, y, dx, dy; }

    static double[] meshAt(List<MeshPt> mesh, double x, double y) {
        if (mesh == null || mesh.isEmpty()) return new double[]{0, 0};
        List<double[]> lst = new ArrayList<>(); // (d, index) kept sorted, max 4
        List<MeshPt> pts = new ArrayList<>();
        for (MeshPt m : mesh) {
            double d = (m.x - x) * (m.x - x) + (m.y - y) * (m.y - y);
            if (lst.size() < 4 || d < lst.get(3)[0]) {
                lst.add(new double[]{d});
                pts.add(m);
                // sort by d stable
                for (int k = lst.size() - 1; k > 0 && lst.get(k)[0] < lst.get(k - 1)[0]; k--) {
                    double[] td = lst.get(k); lst.set(k, lst.get(k - 1)); lst.set(k - 1, td);
                    MeshPt tm = pts.get(k); pts.set(k, pts.get(k - 1)); pts.set(k - 1, tm);
                }
                if (lst.size() > 4) { lst.remove(4); pts.remove(4); }
            }
        }
        double sx = 0, sy = 0, sw = 0;
        for (int k = 0; k < lst.size(); k++) {
            double w = 1 / (lst.get(k)[0] + .05);
            sx += pts.get(k).dx * w;
            sy += pts.get(k).dy * w;
            sw += w;
        }
        return new double[]{sx / sw, sy / sw};
    }

    static double[] sample(Frame f, Hm h, Cell c, double[] white, List<MeshPt> mesh, boolean fast) {
        double[] of = meshAt(mesh, c.x, c.y);
        double[][] a = new double[3][];
        int n = fast ? 1 : 7;
        for (int k = 0; k < 3; k++) a[k] = new double[n];
        for (int oi = 0; oi < n; oi++) {
            double[] q = mapH(h, c.x + OFF[oi][0], c.y + OFF[oi][1]);
            double[] v = pixel(f, q[0] + of[0], q[1] + of[1]);
            for (int k = 0; k < 3; k++) a[k][oi] = v[k] / white[k];
        }
        return new double[]{median(a[0]), median(a[1]), median(a[2])};
    }

    static double[] whiteBalance(Frame f, Hm h, Layout l) {
        List<Double>[] a = new List[]{new ArrayList<>(), new ArrayList<>(), new ArrayList<>()};
        for (int t = 0; t < 24; t++) {
            double u = (t + .5) / 24;
            double[][] pts = {{u * l.W, -2.5}, {u * l.W, l.H + 2.5}, {-2.5, u * l.H}, {l.W + 2.5, u * l.H}};
            for (double[] pt : pts) {
                double[] q = mapH(h, pt[0], pt[1]);
                if (q[0] < 0 || q[1] < 0 || q[0] >= f.w - 1 || q[1] >= f.h - 1) continue;
                double[] v = pixel(f, q[0], q[1]);
                for (int k = 0; k < 3; k++) a[k].add(v[k]);
            }
        }
        double[] out = new double[3];
        for (int k = 0; k < 3; k++) {
            if (a[k].isEmpty()) out[k] = Math.max(.08, 1);
            else {
                double[] arr = a[k].stream().mapToDouble(Double::doubleValue).toArray();
                out[k] = Math.max(.08, median(arr));
            }
        }
        return out;
    }

    static int nearest(double[] c, int mode) {
        double[] v = lab(c);
        int best = -1;
        double d = Double.POSITIVE_INFINITY;
        for (int i = 0; i < 9; i++) {
            if (mode != 0 && i != 0 && i != 8) continue;
            double q = dist(v, LAB[i]);
            if (q < d) { d = q; best = i; }
        }
        return best;
    }
    // ===== scoring / refine =====

    static final class Score { double cost, score; }

    static Score hypothesisScore(Frame f, Hm h, Layout l, int mode, double[] white, boolean fast) {
        double cost = 0;
        int n = 0, match = 0;
        Cell[] known = l.known;
        int stride = Math.max(1, known.length / 120);
        for (int z = 0; z < known.length; z += stride) {
            Cell c = known[z];
            if (mode != 0 && c.role == ROLE_RING) continue;
            double[] v = sample(f, h, c, white, null, fast);
            int expect = knownSymbol(c, mode);
            int near = nearest(v, mode);
            double d = Math.sqrt(dist(lab(v), LAB[expect]));
            cost += Math.min(d / 30, 1);
            match += near == expect ? 1 : 0;
            n++;
        }
        Score s = new Score();
        s.cost = cost / n;
        s.score = (double) match / n;
        return s;
    }

    static final class RefineResult { Hm h; double[][] quad; double cost; }

    static RefineResult refine(Frame f, Hm h, Layout l, int mode, double[][] quad, double[] white) {
        double[][] q = new double[4][];
        for (int i = 0; i < 4; i++) q[i] = quad[i].clone();
        double radius = Math.hypot(q[1][0] - q[0][0], q[1][1] - q[0][1]) / l.W;
        double step = radius * .5;
        double best = hypothesisScore(f, h, l, mode, white, false).cost;
        while (step > radius * .03) {
            for (int pass = 0; pass < 2; pass++) {
                boolean changed = false;
                for (int i = 0; i < 4; i++) {
                    for (int j = 0; j < 2; j++) {
                        double v = q[i][j], win = v;
                        for (int s = -1; s <= 1; s += 2) {
                            q[i][j] = v + s * step;
                            Hm hh = homography(corners(l), q);
                            double cost = hypothesisScore(f, hh, l, mode, white, false).cost;
                            if (cost < best) {
                                best = cost;
                                win = q[i][j];
                                h = hh;
                                changed = true;
                            }
                        }
                        q[i][j] = win;
                    }
                }
                if (!changed) break;
            }
            step *= .5;
        }
        RefineResult r = new RefineResult();
        r.h = h;
        r.quad = q;
        r.cost = best;
        return r;
    }

    // ===== errors =====


    static class StageError extends RuntimeException {
        final String stage;
        StageError(String stage, String message) {
            super(message);
            this.stage = stage;
        }
    }

    static String stageOf(Exception e) {
        if (e instanceof StageError) return ((StageError) e).stage;
        String m = e.getMessage();
        if (m != null && m.startsWith("stageError ")) return m.split(":", 2)[0].substring("stageError ".length());
        return null;
    }

    // ===== detect support =====

    static double cross(double[] a, double[] b, double[] c) {
        return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
    }

    static List<double[]> hull(List<double[]> points) {
        points = new ArrayList<>(points);
        points.sort((p, q) -> p[0] != q[0] ? Double.compare(p[0], q[0]) : Double.compare(p[1], q[1]));
        List<double[]> a = new ArrayList<>(), b = new ArrayList<>();
        for (double[] p : points) {
            while (a.size() > 1 && cross(a.get(a.size() - 2), a.get(a.size() - 1), p) <= 0) a.remove(a.size() - 1);
            a.add(p);
        }
        for (int i = points.size() - 1; i >= 0; i--) {
            double[] p = points.get(i);
            while (b.size() > 1 && cross(b.get(b.size() - 2), b.get(b.size() - 1), p) <= 0) b.remove(b.size() - 1);
            b.add(p);
        }
        a.remove(a.size() - 1);
        b.remove(b.size() - 1);
        a.addAll(b);
        return a;
    }

    static double area(List<double[]> q) {
        double s = 0;
        for (int i = 0; i < q.size(); i++) {
            double[] p = q.get(i), n = q.get((i + 1) % q.size());
            s += p[0] * n[1] - p[1] * n[0];
        }
        return Math.abs(s) / 2;
    }

    static byte[] morph(byte[] a, int w, int h, int r, boolean max) {
        byte[] tmp = new byte[a.length];
        byte[] out = new byte[a.length];
        for (int y = 0; y < h; y++)
            for (int x = 0; x < w; x++) {
                int v = max ? 0 : 1;
                for (int d = -r; d <= r; d++) {
                    int xx = Math.min(Math.max(x + d, 0), w - 1);
                    if (max) v |= a[y * w + xx];
                    else v &= a[y * w + xx];
                }
                tmp[y * w + x] = (byte) v;
            }
        for (int y = 0; y < h; y++)
            for (int x = 0; x < w; x++) {
                int v = max ? 0 : 1;
                for (int d = -r; d <= r; d++) {
                    int yy = Math.min(Math.max(y + d, 0), h - 1);
                    if (max) v |= tmp[yy * w + x];
                    else v &= tmp[yy * w + x];
                }
                out[y * w + x] = (byte) v;
            }
        return out;
    }

    static float[] smoothFilter(float[] a, int w, int h, int r, boolean isMax) {
        float[] tmp = new float[a.length];
        float[] out = new float[a.length];
        int[] dqX = new int[w + 2 * r + 2];
        double[] dqV = new double[w + 2 * r + 2];
        for (int y = 0; y < h; y++) {
            int head = 0, tail = 0;
            double sum = 0;
            for (int x = -r; x < w + r; x++) {
                double v = a[y * w + Math.min(Math.max(x, 0), w - 1)];
                if (isMax) {
                    while (tail > head && dqV[tail - 1] <= v) tail--;
                    dqX[tail] = x; dqV[tail] = v; tail++;
                    while (dqX[head] < x - 2 * r) head++;
                } else {
                    sum += v;
                    if (x > r) sum -= a[y * w + Math.min(Math.max(x - 2 * r - 1, 0), w - 1)];
                }
                if (x >= r) tmp[y * w + x - r] = (float) (isMax ? dqV[head] : sum / (2 * r + 1));
            }
        }
        int[] dqY = new int[h + 2 * r + 2];
        double[] dqW = new double[h + 2 * r + 2];
        for (int x = 0; x < w; x++) {
            int head = 0, tail = 0;
            double sum = 0;
            for (int y = -r; y < h + r; y++) {
                double v = tmp[Math.min(Math.max(y, 0), h - 1) * w + x];
                if (isMax) {
                    while (tail > head && dqW[tail - 1] <= v) tail--;
                    dqY[tail] = y; dqW[tail] = v; tail++;
                    while (dqY[head] < y - 2 * r) head++;
                } else {
                    sum += v;
                    if (y > r) sum -= tmp[Math.min(Math.max(y - 2 * r - 1, 0), h - 1) * w + x];
                }
                if (y >= r) out[(y - r) * w + x] = (float) (isMax ? dqW[head] : sum / (2 * r + 1));
            }
        }
        return out;
    }
    static double[] fitLine(List<double[]> points) {
        double x = 0, y = 0;
        for (double[] p : points) { x += p[0]; y += p[1]; }
        x /= points.size();
        y /= points.size();
        double xx = 0, xy = 0, yy = 0;
        for (double[] p : points) {
            double a = p[0] - x, b = p[1] - y;
            xx += a * a; xy += a * b; yy += b * b;
        }
        double t = .5 * Math.atan2(2 * xy, xx - yy);
        double nx = -Math.sin(t), ny = Math.cos(t);
        return new double[]{nx, ny, nx * x + ny * y};
    }

    static double[] intersect(double[] a, double[] b) {
        double d = a[0] * b[1] - a[1] * b[0];
        if (Math.abs(d) < 1e-6) throw new IllegalArgumentException("Parallel edges");
        return new double[]{(a[2] * b[1] - a[1] * b[2]) / d, (a[0] * b[2] - a[2] * b[0]) / d};
    }

    static final class Candidate {
        List<double[]> hu;
        int tail;
        List<double[]> boundary;
        double ar;
    }

    static List<double[][]> detect(Frame f) {
        double scale = Math.min(1, 320.0 / Math.max(f.w, f.h));
        int w = jsround(f.w * scale), h = jsround(f.h * scale);
        float[] V = new float[w * h], sat = new float[w * h];
        for (int y = 0; y < h; y++) {
            for (int x = 0; x < w; x++) {
                double[] pv = pixel(f, x / scale, y / scale);
                double mx = Math.max(srgb(pv[0]), Math.max(srgb(pv[1]), srgb(pv[2])));
                double mn = Math.min(srgb(pv[0]), Math.min(srgb(pv[1]), srgb(pv[2])));
                V[y * w + x] = (float) mx;
                sat[y * w + x] = (float) (mx != 0 ? (mx - mn) / mx : 0);
            }
        }
        float[] paper = smoothFilter(smoothFilter(V, w, h, 7, true), w, h, 15, false);
        byte[] mask = new byte[w * h];
        for (int k = 0; k < w * h; k++) {
            double s = sat[k], v = V[k];
            mask[k] = (s > .25 && v > .15) || v < .55 * Math.max(paper[k], .4) ? (byte) 1 : 0;
        }
        mask = morph(morph(mask, w, h, 2, true), w, h, 2, false);
        byte[] seen = new byte[mask.length];
        int[] queue = new int[mask.length];
        List<Candidate> candidates = new ArrayList<>();
        for (int k = 0; k < mask.length; k++) {
            if (mask[k] == 0 || seen[k] != 0) continue;
            int head = 0, tail = 1;
            List<double[]> boundary = new ArrayList<>();
            queue[0] = k;
            seen[k] = 1;
            while (head < tail) {
                int p = queue[head++];
                int x = p % w, y = p / w;
                boolean edge = false;
                int[] nbs = {x > 0 ? p - 1 : -1, x < w - 1 ? p + 1 : -1, y > 0 ? p - w : -1, y < h - 1 ? p + w : -1};
                for (int q : nbs) {
                    if (q < 0 || mask[q] == 0) { edge = true; continue; }
                    if (seen[q] == 0) { seen[q] = 1; queue[tail++] = q; }
                }
                if (edge) boundary.add(new double[]{x, y});
            }
            if (tail < 100) continue;
            List<double[]> hu = hull(boundary);
            double ar = area(hu);
            double mnx = Double.MAX_VALUE, mxx = -Double.MAX_VALUE, mny = Double.MAX_VALUE, mxy = -Double.MAX_VALUE;
            for (double[] p : hu) {
                mnx = Math.min(mnx, p[0]); mxx = Math.max(mxx, p[0]);
                mny = Math.min(mny, p[1]); mxy = Math.max(mxy, p[1]);
            }
            double aspect = (mxx - mnx) / (mxy - mny);
            if (tail / ar < .04 || aspect < .4 || aspect > 2.5) continue;
            Candidate c = new Candidate();
            c.hu = hu; c.tail = tail; c.boundary = boundary; c.ar = ar;
            candidates.add(c);
        }
        candidates.sort((a, b) -> Double.compare(b.ar, a.ar));
        if (candidates.isEmpty())
            throw new StageError("detect", "No code found. Use a plain background with a wide white margin.");
        List<double[][]> out = new ArrayList<>();
        for (Candidate cc : candidates) {
            List<double[]> poly = new ArrayList<>();
            for (double[] p : cc.hu) poly.add(p.clone());
            while (poly.size() > 4) {
                double min = Double.POSITIVE_INFINITY;
                int at = 0;
                for (int i = 0; i < poly.size(); i++) {
                    double[] a = poly.get((i + poly.size() - 1) % poly.size());
                    double[] b = poly.get((i + 1) % poly.size());
                    double v = Math.abs(cross(a, poly.get(i), b)) / Math.hypot(b[0] - a[0], b[1] - a[1]);
                    if (v < min) { min = v; at = i; }
                }
                if (min > .7) break;
                poly.remove(at);
            }
            List<double[]> edges = new ArrayList<>();
            for (int i = 0; i < poly.size(); i++) {
                double[] p = poly.get(i), q = poly.get((i + 1) % poly.size());
                edges.add(new double[]{i, Math.hypot(p[0] - q[0], p[1] - q[1])});
            }
            edges.sort((a, b) -> Double.compare(b[1], a[1]));
            List<double[]> top4 = new ArrayList<>(edges.subList(0, 4));
            top4.sort(Comparator.comparingDouble(a -> a[0]));
            List<double[]> lines = new ArrayList<>();
            for (int i = 0; i < 4; i++) {
                int ei = (int) top4.get(i)[0];
                double[] a = poly.get(ei), b = poly.get((ei + 1) % poly.size());
                double dx = b[0] - a[0], dy = b[1] - a[1];
                double ln = Math.hypot(dx, dy);
                List<double[]> pts = new ArrayList<>();
                for (double[] p : cc.boundary)
                    if (Math.abs(cross(a, b, p)) / ln < 2) pts.add(p);
                lines.add(fitLine(pts.size() >= 2 ? pts : List.of(a, b)));
            }
            try {
                double[][] quad = new double[4][];
                for (int i = 0; i < 4; i++)
                    quad[i] = intersect(lines.get((i + 3) % 4), lines.get(i));
                for (int i = 0; i < 4; i++)
                    quad[i] = new double[]{(quad[i][0] + .5) / scale, (quad[i][1] + .5) / scale};
                out.add(quad);
            } catch (IllegalArgumentException ignored) {}
        }
        if (out.isEmpty())
            throw new StageError("detect", "Could not fit four edges");
        return out;
    }
    // ===== capacity / headers =====

    static final class CapBlock { int n, nsym, k; }

    static final class Capacity {
        int n, k, payload;
        CapBlock[] blocks;
    }

    static Capacity capacity(int size, int ecc, int mode) {
        Layout l = layout(size);
        int n = l.data.length * (mode != 0 ? 1 : 3) / 8;
        int B = (n + 254) / 255;
        CapBlock[] blocks = new CapBlock[B];
        for (int i = 0; i < B; i++) {
            int ln = n / B + (i < n % B ? 1 : 0);
            CapBlock b = new CapBlock();
            b.n = ln;
            b.nsym = Math.max(4, 2 * jsround(ln * new double[]{.1, .2, .3, .4}[ecc] / 2));
            b.k = ln - b.nsym;
            blocks[i] = b;
        }
        Capacity c = new Capacity();
        c.n = n;
        c.blocks = blocks;
        for (CapBlock b : blocks) c.k += b.k;
        c.payload = Math.max(0, c.k - 4);
        return c;
    }

    static final class Header { int size, ecc, mode, type, length; }

    static Header parseHeader(float[] hb) {
        int[] bits = new int[24];
        for (int i = 0; i < 24; i++) bits[i] = hb[i] < 0 ? 1 : 0;
        int[] at = {0};
        java.util.function.IntSupplier rd = () -> 0; // unused
        int size = 0, ecc = 0, mode = 0, type = 0, length = 0, crc = 0;
        for (int k = 0; k < 3; k++) size = (size << 1) | bits[at[0]++];
        for (int k = 0; k < 2; k++) ecc = (ecc << 1) | bits[at[0]++];
        mode = bits[at[0]++];
        type = bits[at[0]++];
        for (int k = 0; k < 13; k++) length = (length << 1) | bits[at[0]++];
        for (int k = 0; k < 4; k++) crc = (crc << 1) | bits[at[0]++];
        int[] first20 = Arrays.copyOf(bits, 20);
        if (crc4(first20) != crc || size > 5)
            throw new IllegalArgumentException("stageError header: Header checksum did not pass");
        if (length > capacity(size, ecc, mode).payload)
            throw new IllegalArgumentException("stageError header: Invalid length");
        Header h = new Header();
        h.size = size; h.ecc = ecc; h.mode = mode; h.type = type; h.length = length;
        return h;
    }

    static List<Header> headerCandidates(float[] hb, int size, int mode) {
        float[] soft = hb.clone();
        for (int k = 0; k < 3; k++) soft[k] = ((size >> (2 - k)) & 1) != 0 ? -36f : 36f;
        soft[5] = mode != 0 ? -36f : 36f;
        List<Integer> uncertain = new ArrayList<>();
        for (int i = 0; i < 24; i++) if (i != 0 && i != 1 && i != 2 && i != 5) uncertain.add(i);
        uncertain.sort((a, b) -> Double.compare(Math.abs(hb[a]), Math.abs(hb[b])));
        uncertain = uncertain.subList(0, 12);
        List<double[]> out = new ArrayList<>(); // (cost, headerIdx)
        List<Header> hs = new ArrayList<>();
        java.util.function.Consumer<int[]> test = flips -> {
            float[] b = soft.clone();
            double cost = 0;
            for (int i : flips) { b[i] = -b[i]; cost += Math.abs(hb[i]); }
            try {
                Header h = parseHeader(b);
                if (h.size == size && h.mode == mode) {
                    out.add(new double[]{cost, hs.size()});
                    hs.add(h);
                }
            } catch (IllegalArgumentException ignored) {}
        };
        test.accept(new int[]{});
        for (int i = 0; i < uncertain.size(); i++) {
            test.accept(new int[]{uncertain.get(i)});
            for (int j = i + 1; j < uncertain.size(); j++) {
                test.accept(new int[]{uncertain.get(i), uncertain.get(j)});
                for (int k = j + 1; k < uncertain.size(); k++)
                    test.accept(new int[]{uncertain.get(i), uncertain.get(j), uncertain.get(k)});
            }
        }
        out.sort(Comparator.comparingDouble(a -> a[0]));
        Set<String> seen = new LinkedHashSet<>();
        List<Header> res = new ArrayList<>();
        for (double[] o : out) {
            Header h = hs.get((int) o[1]);
            String key = h.size + "," + h.ecc + "," + h.mode + "," + h.type + "," + h.length;
            if (seen.add(key)) {
                res.add(h);
                if (res.size() >= 12) break;
            }
        }
        return res;
    }

    // ===== calibrate =====

    static final class Ref { Cell c; double[] o, E, res; int sym; }

    interface CorrectionFn { double[] correct(double[] o, Cell c); }

    static final class CalResult {
        double sigma;
        List<Ref> refs;
        double[][] M;
        CorrectionFn fn;
        double[] correct(double[] o, Cell c) { return fn.correct(o, c); }
    }

    static boolean PRISM_CALMED = false;
    static boolean PRISM_MIX = false;   // globalThis.PrismMixMode (palette-mix first attempt)
    static int[] MIX_SYMBOLS = null;    // globalThis.__mixSymbols
    // Set by the chain; the dd, pq and veil variants have no worker block in this port.
    static boolean PRISM_DD = false;
    static boolean PRISM_PQ = false;
    static boolean PRISM_VEIL = false;

    static CalResult calibrate(Frame f, Hm h, Layout l, int mode, double[] white, List<MeshPt> mesh) {
        List<Ref> refs = new ArrayList<>();
        for (Cell c : l.known) {
            int sym = knownSymbol(c, mode);
            double[] o = sample(f, h, c, white, mesh, false);
            Ref v = new Ref();
            v.c = c; v.o = o; v.E = PAL[sym]; v.sym = sym;
            refs.add(v);
        }
        refs.removeIf(v -> v.sym != 8 && v.o[0] > .90 && v.o[1] > .90 && v.o[2] > .90);
        double[][] A = new double[4][4];
        double[][] b = new double[3][4];
        for (Ref v : refs) {
            double[] o = {v.o[0], v.o[1], v.o[2], 1.0};
            for (int i = 0; i < 4; i++) {
                for (int j = 0; j < 4; j++) A[i][j] += o[i] * o[j];
                for (int k = 0; k < 3; k++) b[k][i] += o[i] * v.E[k];
            }
        }
        for (int i = 0; i < 4; i++) A[i][i] += .001;
        double[][] M = new double[3][];
        for (int k = 0; k < 3; k++) M[k] = solve(A, b[k]);
        for (Ref v : refs) {
            double[] a = new double[3];
            for (int k = 0; k < 3; k++) a[k] = M[k][0] * v.o[0] + M[k][1] * v.o[1] + M[k][2] * v.o[2] + M[k][3];
            v.res = new double[]{v.E[0] - a[0], v.E[1] - a[1], v.E[2] - a[2]};
        }
        CalResult cr = new CalResult();
        cr.M = M;
        cr.refs = refs;
        final int rn = refs.size();
        final double[] rx = new double[rn], ry = new double[rn];
        for (int j = 0; j < rn; j++) { rx[j] = refs.get(j).c.x; ry[j] = refs.get(j).c.y; }
        cr.fn = (o, c) -> {
            double[] a = new double[3];
            for (int k = 0; k < 3; k++) a[k] = M[k][0] * o[0] + M[k][1] * o[1] + M[k][2] * o[2] + M[k][3];
            // partial selection of the nearest refs, exact (d, index) order like the JS KD tree
            int maxCnt = Math.min(PRISM_CALMED ? 10 : 6, rn);
            int[] top = new int[maxCnt];
            double[] td = new double[maxCnt];
            int filled = 0;
            for (int j = 0; j < rn; j++) {
                double d = (rx[j] - c.x) * (rx[j] - c.x) + (ry[j] - c.y) * (ry[j] - c.y);
                if (filled == maxCnt && !(d < td[maxCnt - 1])) continue;
                int i = filled < maxCnt ? filled : maxCnt - 1;
                while (i > 0 && d < td[i - 1]) { // strict: keeps earlier index first on ties
                    if (i < maxCnt) { td[i] = td[i - 1]; top[i] = top[i - 1]; }
                    i--;
                }
                td[i] = d; top[i] = j;
                if (filled < maxCnt) filled++;
            }
            double[] out = new double[3];
            if (PRISM_CALMED) {
                for (int k = 0; k < 3; k++) {
                    double[] rr = new double[maxCnt];
                    for (int i = 0; i < maxCnt; i++) rr[i] = refs.get(top[i]).res[k];
                    out[k] = clamp(a[k] + median(rr));
                }
                return out;
            }
            double sw = 0;
            double[] res = new double[3];
            for (int i = 0; i < maxCnt; i++) {
                Ref v = refs.get(top[i]);
                double w = 1 / (td[i] + .05);
                sw += w;
                for (int k = 0; k < 3; k++) res[k] += w * v.res[k];
            }
            for (int k = 0; k < 3; k++) out[k] = clamp(a[k] + res[k] / sw);
            return out;
        };
        List<Double> errors = new ArrayList<>();
        for (Ref v : refs)
            if (v.c.role == ROLE_PILOT)
                errors.add(Math.sqrt(dist(lab(cr.correct(v.o, v.c)), lab(v.E))));
        double[] ea = errors.stream().mapToDouble(Double::doubleValue).toArray();
        cr.sigma = Math.max(6, 1.4 * median(ea.length != 0 ? ea : new double[]{6}));
        return cr;
    }
    // ===== LLR / classify =====

    static double[] llr(double[] c, int mode, double sigma, boolean glare) {
        if (glare) return mode != 0 ? new double[]{0} : new double[]{0, 0, 0};
        double[] v = lab(c);
        int[] classes = mode != 0 ? new int[]{0, 8} : new int[]{0, 1, 2, 3, 4, 5, 6, 7};
        double[] logp = new double[classes.length];
        for (int i = 0; i < classes.length; i++)
            logp[i] = -dist(v, LAB[classes[i]]) / (2 * sigma * sigma);
        double mx = Double.NEGATIVE_INFINITY;
        for (double x : logp) mx = Math.max(mx, x);
        double[] p = new double[classes.length];
        for (int i = 0; i < classes.length; i++) p[i] = Math.exp(logp[i] - mx);
        int nb = mode != 0 ? 1 : 3;
        double[] out = new double[nb];
        for (int b = 0; b < nb; b++) {
            double a = 1e-6, z = 1e-6;
            for (int i = 0; i < classes.length; i++) {
                int sym = classes[i];
                int bit = mode != 0 ? (sym == 0 ? 1 : 0) : ((sym ^ (sym >> 1)) >> (2 - b)) & 1;
                if (bit != 0) a += p[i];
                else z += p[i];
            }
            out[b] = Math.max(-12, Math.min(12, Math.log(z / a)));
        }
        return out;
    }

    static final class GlareSample { int at; double[] cv; }

    static final class Hyp {
        Hm h; Layout l; int mode, rot; double[][] quad; double[] white; double score, cost;
        boolean pp;
    }

    static final double MIN_SCORE = .5;
    static double MIN_RADIUS = 4; // worker onmessage sets .55 in mix mode

    static final class ClassifyResult {
        DecodeResult mixDecoded; // set by the classify mix hook, short-circuits decodeClass
        Header header;
        List<Header> headers;
        float[] stream;
        float[] hb;
        double sigma;
        List<double[]> points; // (x, y, confidence)
        List<Integer> extendedGlare;
        List<GlareSample> glareSamples;
        double knownMatch;
        ClassifyResult copyWithHeaders(float[] newStream, int n) {
            ClassifyResult c = copyWith(newStream);
            if (headers != null && headers.size() > n) {
                c.headers = new ArrayList<>(headers.subList(0, n));
            }
            return c;
        }
        ClassifyResult copyWith(float[] newStream) {
            ClassifyResult c = new ClassifyResult();
            c.header = header; c.headers = headers; c.stream = newStream; c.hb = hb;
            c.sigma = sigma; c.points = points; c.extendedGlare = null; c.glareSamples = null;
            c.knownMatch = knownMatch;
            return c;
        }
    }

    static ClassifyResult classify(Frame f, Hm h, Layout l, int mode, double[] white, List<MeshPt> mesh) {
        if (PRISM_MIX && mode == 0) {
            // palette-mixing recovery before the normal path.
            try {
                DecodeResult z = mixRecover(f, mixFit(f, h, l), l);
                if (z != null) {
                    ClassifyResult cr = new ClassifyResult();
                    cr.mixDecoded = z;
                    cr.header = z.header;
                    cr.headers = new ArrayList<>(List.of(z.header));
                    cr.stream = new float[0];
                    cr.knownMatch = 1;
                    cr.sigma = 6;
                    return cr;
                }
            } catch (Exception ignore) { }
        }
        CalResult cal = calibrate(f, h, l, mode, white, mesh);
        float[] hb = new float[24];
        for (Cell c : l.headers) {
            double[] v = sample(f, h, c, white, mesh, false);
            double[] corrected = cal.correct(v, c);
            int idx = c.header % 24;
            hb[idx] = (float) (hb[idx] + llr(corrected, 1, cal.sigma, false)[0]);
        }
        List<Header> headers = new ArrayList<>();
        for (Header hd : headerCandidates(hb, l.size, mode)) {
            if (hd.length != 0 || headerMatchesDirect(hb, hd)) headers.add(hd);
        }
        Header header = headers.isEmpty() ? null : headers.get(0);
        if (header == null)
            throw new IllegalArgumentException("stageError header: Header checksum did not pass");
        if (header.size != l.size || header.mode != mode)
            throw new IllegalArgumentException("stageError header: Header conflicts with geometry");
        float[] stream = new float[l.data.length * (mode != 0 ? 1 : 3)];
        List<double[]> points = new ArrayList<>();
        List<Integer> extGlare = null;
        List<GlareSample> glareSamples = null;
        int at = 0;
        for (Cell c : l.data) {
            double[] v = sample(f, h, c, white, mesh, false);
            double[] cv = cal.correct(v, c);
            boolean glare = mode == 0 && v[0] > .90 && v[1] > .90 && v[2] > .90;
            double[] soft = llr(cv, mode, cal.sigma, glare);
            if (mode == 0 && l.size <= 1 && !glare && v[0] > .7 && v[1] > .7 && v[2] > .7) {
                if (extGlare == null) extGlare = new ArrayList<>();
                extGlare.add(at);
            }
            if (glare && l.size <= 1) {
                if (glareSamples == null) glareSamples = new ArrayList<>();
                GlareSample gs = new GlareSample();
                gs.at = at;
                gs.cv = cv;
                glareSamples.add(gs);
            }
            double mn = Double.POSITIVE_INFINITY;
            for (double q : soft) {
                stream[at++] = (float) q;
                mn = Math.min(mn, Math.abs(q));
            }
            points.add(new double[]{c.x, c.y, mn / 12});
        }
        if (PRISM_VEIL && mode == 0) {
            try { veil(f, h, l, white, mesh, stream, points); } catch (Exception ex) { }
        }
        if (PRISM_DD && mode == 0) {
            ddRescore(f, h, l, white, mesh, cal, stream, points);
        }
        int matched = 0;
        for (Ref v : cal.refs)
            if (nearest(cal.correct(v.o, v.c), mode) == knownSymbol(v.c, mode)) matched++;
        ClassifyResult r = new ClassifyResult();
        r.header = header;
        r.headers = headers;
        r.stream = stream;
        r.hb = hb;
        r.sigma = cal.sigma;
        r.points = points;
        r.extendedGlare = extGlare;
        r.glareSamples = glareSamples;
        r.knownMatch = (double) matched / cal.refs.size();
        return r;
    }

    static boolean headerMatchesDirect(float[] hb, Header hd) {
        try {
            Header direct = parseHeader(hb);
            return direct.size == hd.size && direct.ecc == hd.ecc && direct.mode == hd.mode
                && direct.type == hd.type && direct.length == hd.length;
        } catch (IllegalArgumentException e) {
            return false;
        }
    }

    // ===== stream decode =====

    static int PADK(int o) {
        int x = (o + 0x9E3779B9); // int wraps like Math.imul inputs
        x = x * 0x85EBCA6B;
        x ^= x >>> 13;
        x = x * 0xC2B2AE35;
        x ^= x >>> 16;
        return x & 255;
    }

    static boolean padVote(Header h, float[] st) {
        if (!(h.length > 0)) return true;
        Capacity c = capacity(h.size, h.ecc, h.mode);
        int[] by = new int[c.n];
        for (int i = 0; i < c.n; i++) {
            int v = 0;
            for (int k = 0; k < 8; k++) v = (v << 1) | (st[8 * i + k] < 0 ? 1 : 0);
            by[i] = v;
        }
        int[] offs = new int[c.blocks.length];
        int a = 0;
        for (int i = 0; i < c.blocks.length; i++) { offs[i] = a; a += c.blocks[i].k; }
        int at = 0, z = 0, q = 0;
        int maxn = 0;
        for (CapBlock b : c.blocks) maxn = Math.max(maxn, b.n);
        for (int p = 0; p < maxn; p++)
            for (int j = 0; j < c.blocks.length; j++) {
                CapBlock b = c.blocks[j];
                if (p < b.n) {
                    if (p < b.k && offs[j] + p >= h.length + 4) {
                        int v = by[at];
                        if (v == 0) z++;
                        if (v == PADK(offs[j] + p)) q++;
                    }
                    at++;
                }
            }
        return q >= z;
    }

    interface StreamDecoder { DecodeResult apply(Header h, float[] st); }

    static DecodeResult PLfb(Header h, float[] st, StreamDecoder DEC) {
        Layout l = LAYOUT_EXT.get(h.size);
        Cell[] cd = PLcd(l);
        int N = l.data.length;
        int m = h.mode != 0 ? 1 : 3;
        if (st.length < N * m) throw new IllegalArgumentException();
        if (l.dataPos == null) {
            l.dataPos = new HashMap<>();
            for (int k = 0; k < N; k++) l.dataPos.put(l.data[k].index, k);
        }
        float[] s2 = new float[N * m];
        for (int k = 0; k < N; k++) {
            int p = l.dataPos.get(cd[k].index);
            for (int j = 0; j < m; j++) s2[k * m + j] = st[p * m + j];
        }
        int n1 = (int) (N * .12);
        double ga = 0, gb = 0, gc = 0, gd = 0;
        for (int k = 0; k < N; k++) {
            double v = 0;
            for (int j = 0; j < m; j++) v += Math.abs(s2[k * m + j]);
            if (k >= N - n1) { ga += v; gb++; }
            else if (k < N / 2) { gc += v; gd++; }
        }
        if (ga / gb > 0.9 * gc / gd) throw new IllegalArgumentException();
        Exception err = null;
        for (double f : new double[]{.1, .18, .26, .34}) {
            float[] s3 = s2.clone();
            for (int k = (int) (N * (1 - f)); k < N; k++)
                for (int j = 0; j < m; j++) s3[k * m + j] = 0;
            try {
                return DEC.apply(h, s3);
            } catch (Exception e) { err = e; }
        }
        throw err instanceof RuntimeException ? (RuntimeException) err : new RuntimeException(err);
    }

    static final java.util.Map<Integer, Layout> LAYOUT_EXT = new java.util.HashMap<>();

    static Cell[] PLcd(Layout l) {
        if (l.cd != null) return l.cd;
        double cx = l.W / 2, cy = l.H / 2;
        List<double[]> a = new ArrayList<>();
        for (int k = 0; k < l.data.length; k++) {
            Cell c = l.data[k];
            double dx = c.x - cx, dy = c.y - cy;
            a.add(new double[]{Math.sqrt(dx * dx + dy * dy) / 3, k});
        }
        // sort by (-band, k)
        a.sort((x, y) -> {
            int bx = (int) x[0], by = (int) y[0];
            if (bx != by) return Integer.compare(by, bx);
            return Double.compare(x[1], y[1]);
        });
        Cell[] out = new Cell[a.size()];
        for (int i = 0; i < a.size(); i++) out[i] = l.data[(int) a.get(i)[1]];
        l.cd = out;
        return out;
    }

    static final class DecodeResult {
        byte[] bytes;
        String text;
        Header header;
        int corrected, erasures;
        String variant;
    }

    static DecodeResult decodeStream(Header h, float[] st) {
        try {
            return decodeStream0(h, st);
        } catch (Exception e) {
            try {
                return PLfb(h, st, PrismReader::decodeStream0);
            } catch (Exception ignored) {}
            throw e instanceof RuntimeException ? (RuntimeException) e : new RuntimeException(e);
        }
    }

    static DecodeResult decodeStream0(Header header, float[] stream) {
        boolean t = padVote(header, stream);
        try {
            return decodeStreamP(header, stream, t);
        } catch (Exception e) {
            try {
                return decodeStreamP(header, stream, !t);
            } catch (Exception ignored) {
                throw e instanceof RuntimeException ? (RuntimeException) e : new RuntimeException(e);
            }
        }
    }

    static final class Block {
        int[] bytes;
        double[] conf;
        List<Cand> candidates = new ArrayList<>();
        Set<Integer> tried = new HashSet<>();
        int n, nsym, k, offset;
        int[] order;
    }

    static final class Cand { int[] data; int corrected, erasures; double score; }

    static DecodeResult decodeStreamP(Header header, float[] stream, boolean PK) {
        Capacity cap = capacity(header.size, header.ecc, header.mode);
        int n = cap.n;
        int[] bytes = new int[n];
        double[] conf = new double[n];
        for (int i = 0; i < n; i++) {
            int v = 0;
            double q = 12;
            for (int k = 0; k < 8; k++) {
                float s = stream[8 * i + k];
                v = (v << 1) | (s < 0 ? 1 : 0);
                q = Math.min(q, Math.abs(s));
            }
            bytes[i] = v;
            conf[i] = q;
        }
        Block[] blocks = new Block[cap.blocks.length];
        for (int i = 0; i < blocks.length; i++) {
            Block b = new Block();
            b.bytes = new int[cap.blocks[i].n];
            b.conf = new double[cap.blocks[i].n];
            b.n = cap.blocks[i].n;
            b.nsym = cap.blocks[i].nsym;
            b.k = cap.blocks[i].k;
            blocks[i] = b;
        }
        int at = 0;
        int maxn = 0;
        for (Block b : blocks) maxn = Math.max(maxn, b.n);
        for (int p = 0; p < maxn; p++)
            for (Block b : blocks)
                if (p < b.n) {
                    b.bytes[p] = bytes[at];
                    b.conf[p] = conf[at];
                    at++;
                }
        int messageOffset = 0;
        for (Block b : blocks) {
            b.offset = messageOffset;
            for (int p = 0; p < b.k; p++)
                if (header.length > 0 && messageOffset + p >= header.length + 4) {
                    b.bytes[p] = PK ? PADK(messageOffset + p) : 0;
                    b.conf[p] = 12;
                }
            messageOffset += b.k;
            final Block bb = b;
            Integer[] idx = new Integer[b.n];
            for (int i = 0; i < b.n; i++) idx[i] = i;
            Arrays.sort(idx, Comparator.comparingDouble(i -> bb.conf[i]));
            b.order = Arrays.stream(idx).mapToInt(Integer::intValue).toArray();
        }
        DecodeResult found;
        found = assemble(header, blocks, PK);
        if (found != null) return found;
        // erasure ladder handled inside attempt loop below; replicate JS order:
        return decodeStreamPSecond(header, blocks, PK);
    }

    private static void attempt(Header header, Block b, int m, boolean PK) {
        if (b.tried.contains(m)) return;
        b.tried.add(m);
        RsResult ok;
        try {
            ok = rsDecode(b.bytes, b.nsym, Arrays.copyOf(b.order, m));
        } catch (Exception e) { return; }
        for (int p = 0; p < b.k; p++)
            if (b.offset + p >= header.length + 4 && ok.bytes[p] != (PK ? PADK(b.offset + p) : 0)) return;
        int[] data = Arrays.copyOf(ok.bytes, b.k);
        for (Cand v : b.candidates) {
            boolean same = true;
            for (int i = 0; i < data.length; i++) same &= v.data[i] == data[i];
            if (same) return;
        }
        double score = 0;
        for (int p = 0; p < b.n; p++)
            if (ok.bytes[p] != b.bytes[p]) score += .02 + b.conf[p];
        Cand c = new Cand();
        c.data = data;
        c.corrected = ok.corrected;
        c.erasures = m;
        c.score = score;
        b.candidates.add(c);
        b.candidates.sort(Comparator.comparingDouble(x -> x.score));
        if (b.candidates.size() > 8) b.candidates.subList(8, b.candidates.size()).clear();
    }

    private static DecodeResult assemble(Header header, Block[] blocks, boolean PK) {
        int[] combinations = {0};
        DecodeResult[] found = {null};
        int cap = header.length + 4;
        for (Block b : blocks) cap += b.k + 8;
        int[] buf = new int[cap];
        java.util.function.Consumer<Object[]> visit = new java.util.function.Consumer<Object[]>() {
            void go(int i, int len, int corrected, int erasures) {
                if (found[0] != null || combinations[0] >= 1024) return;
                if (i == blocks.length) {
                    combinations[0]++;
                    byte[] payload = new byte[header.length];
                    for (int k = 0; k < header.length; k++) payload[k] = (byte) buf[k];
                    long crc = 0;
                    for (int k = header.length; k < header.length + 4; k++) crc = (crc << 8) | buf[k];
                    if (crc32(payload) == (crc & 0xFFFFFFFFL)) {
                        String text = null;
                        if (header.type == 0) {
                            try {
                                text = new String(payload, java.nio.charset.StandardCharsets.UTF_8);
                                // strict check: re-encode must roundtrip
                                if (!java.util.Arrays.equals(payload, text.getBytes(java.nio.charset.StandardCharsets.UTF_8))) return;
                            } catch (Exception e) { return; }
                        }
                        DecodeResult r = new DecodeResult();
                        r.bytes = payload;
                        r.text = text;
                        r.header = header;
                        r.corrected = corrected;
                        r.erasures = erasures;
                        found[0] = r;
                    }
                    return;
                }
                for (Cand c : blocks[i].candidates) {
                    for (int v : c.data) buf[len++] = v;
                    go(i + 1, len, corrected + c.corrected, erasures + c.erasures);
                    len -= c.data.length;
                }
            }
            @Override public void accept(Object[] o) { go((Integer) o[0], (Integer) o[1], (Integer) o[2], (Integer) o[3]); }
        };
        visit.accept(new Object[]{0, 0, 0, 0});
        return found[0];
    }

    private static DecodeResult decodeStreamPSecond(Header header, Block[] blocks, boolean PK) {
        // JS: first ladder [0,.25,.5,.75,1]*nsym rounded per block (break on first candidates),
        // then assemble, then densify m+=2, assemble, then stage errors.
        for (Block b : blocks) {
            List<Integer> seenQ = new ArrayList<>();
            for (double q : new double[]{0, .25, .5, .75, 1}) {
                int m = jsround(b.nsym * q);
                if (!seenQ.contains(m)) seenQ.add(m);
            }
            for (int m : seenQ) {
                attempt(header, b, m, PK);
                if (!b.candidates.isEmpty()) break;
            }
        }
        DecodeResult result = assemble(header, blocks, PK);
        if (result != null) return result;
        for (Block b : blocks)
            for (int m = 0; m <= b.nsym; m += 2) attempt(header, b, m, PK);
        result = assemble(header, blocks, PK);
        if (result != null) return result;
        for (Block b : blocks)
            if (b.candidates.isEmpty())
                throw new IllegalArgumentException("stageError RS: Error correction could not recover this image");
        throw new IllegalArgumentException("stageError CRC: Payload checksum did not pass");
    }

    // ===== mesh (warp offsets at pilot cells) =====

    static double[] mapDelta(Hm h, double x, double y, double dx, double dy) {
        double[] a = mapH(h, x, y);
        double[] b = mapH(h, x + dx, y + dy);
        return new double[]{b[0] - a[0], b[1] - a[1]};
    }

    static List<MeshPt> meshFilterOffsets(List<MeshPt> offsets, double lim) {
        List<MeshPt> out = new ArrayList<>();
        for (int idx = 0; idx < offsets.size(); idx++) {
            MeshPt m = offsets.get(idx);
            List<double[]> near = new ArrayList<>();
            for (int j = 0; j < offsets.size(); j++) {
                if (j == idx) continue;
                MeshPt n = offsets.get(j);
                double d = (n.x - m.x) * (n.x - m.x) + (n.y - m.y) * (n.y - m.y);
                near.add(new double[]{d, j});
            }
            near.sort((x, y) -> x[0] != y[0] ? Double.compare(x[0], y[0]) : Double.compare(x[1], y[1]));
            if (near.isEmpty()) { out.add(m); continue; }
            int cnt = Math.min(8, near.size());
            double[] dxs = new double[cnt], dys = new double[cnt];
            for (int i = 0; i < cnt; i++) {
                MeshPt n = offsets.get((int) near.get(i)[1]);
                dxs[i] = n.dx;
                dys[i] = n.dy;
            }
            double mdx = median(dxs), mdy = median(dys);
            if (Math.hypot(m.dx - mdx, m.dy - mdy) <= lim) out.add(m);
        }
        return out;
    }

    private static List<MeshPt> pilotOffsets(Frame f, Hm h, Layout l, int mode, double[] white,
                                             List<MeshPt> previous, boolean pilotsOnly) {
        double[] d = mapDelta(h, l.W / 2, l.H / 2, 1, 0);
        double scale = Math.hypot(d[0], d[1]);
        List<MeshPt> offsets = new ArrayList<>();
        for (Cell c : l.known) {
            if (pilotsOnly && c.role != ROLE_PILOT) continue;
            double[] base = mapH(h, c.x, c.y);
            double[] prior = meshAt(previous, c.x, c.y);
            double best = Double.POSITIVE_INFINITY;
            MeshPt win = null;
            double expect = knownSymbol(c, mode);
            for (int iy = -2; iy <= 2; iy++)
                for (int ix = -2; ix <= 2; ix++) {
                    double dx = prior[0] + ix * .3 * scale;
                    double dy = prior[1] + iy * .3 * scale;
                    double[] pv = pixel(f, base[0] + dx, base[1] + dy);
                    double[] v = {pv[0] / white[0], pv[1] / white[1], pv[2] / white[2]};
                    double dd = dist(lab(v), LAB[(int) expect]);
                    double reg = .2 * (dx * dx + dy * dy) / (scale * scale);
                    if (dd + reg < best) {
                        best = dd + reg;
                        win = new MeshPt();
                        win.x = c.x; win.y = c.y; win.dx = dx; win.dy = dy;
                    }
                }
            offsets.add(win);
        }
        return offsets;
    }

    static List<MeshPt> buildMesh(Frame f, Hm h, Layout l, int mode, double[] white, List<MeshPt> previous) {
        double[] d = mapDelta(h, l.W / 2, l.H / 2, 1, 0);
        double scale = Math.hypot(d[0], d[1]);
        return meshFilterOffsets(pilotOffsets(f, h, l, mode, white, previous, true), .3 * scale);
    }

    static List<MeshPt> buildDenseMesh(Frame f, Hm h, Layout l, int mode, double[] white, List<MeshPt> previous) {
        double[] d = mapDelta(h, l.W / 2, l.H / 2, 1, 0);
        double scale = Math.hypot(d[0], d[1]);
        return meshFilterOffsets(pilotOffsets(f, h, l, mode, white, previous, false), .8 * scale);
    }

    // ===== decodeClass / decodeWithGlare =====

    static DecodeResult decodeClass(ClassifyResult cls) {
        if (cls.mixDecoded != null) return cls.mixDecoded;
        Exception last = null;
        List<Header> hs = cls.headers != null && !cls.headers.isEmpty()
            ? cls.headers : new ArrayList<>(List.of(cls.header));
        for (Header header : hs) {
            for (int variant = 0; variant <= 1; variant++) {
                float[] stream = cls.stream;
                if (variant != 0) {
                    Rng random = new Rng(0xC0DE);
                    stream = new float[cls.stream.length];
                    for (int i = 0; i < stream.length; i++) {
                        float v = cls.stream[i];
                        stream[i] = (float) (random.next() < .5 ? -v : v);
                    }
                }
                try {
                    DecodeResult decoded = decodeStream(header, stream);
                    decoded.variant = variant != 0 ? "generator-whitened" : "original";
                    return decoded;
                } catch (Exception e) { last = e; }
            }
        }
        if (last != null) throw last instanceof RuntimeException ? (RuntimeException) last : new RuntimeException(last);
        throw new IllegalArgumentException("stageError header: Header checksum did not pass");
    }

    static DecodeResult decodeWithGlare(ClassifyResult cls) {
        try {
            try {
                return decodeClass(cls);
            } catch (RuntimeException t) {
                if (cls.glareSamples == null || cls.glareSamples.isEmpty() || cls.knownMatch < .85) throw t;
                float[] r = cls.stream.clone();
                for (GlareSample e : cls.glareSamples) {
                    double[] tt = llr(e.cv, 0, cls.sigma, false);
                    for (int k = 0; k < tt.length; k++) r[e.at + k] = (float) (.001 * tt[k]);
                }
                ClassifyResult c2 = cls.copyWith(r);
                return decodeClass(c2);
            }
        } catch (RuntimeException t) {
            if (cls.extendedGlare == null || cls.extendedGlare.isEmpty() || cls.knownMatch < .85) throw t;
            float[] r = cls.stream.clone();
            for (int e : cls.extendedGlare)
                for (int k = 0; k < 3; k++) r[e + k] = 0f;
            ClassifyResult c2 = cls.copyWith(r);
            return decodeClass(c2);
        }
    }

    // ===== readNormal / readImage =====

    static final class Known { int size, mode; double[][] quad; }

    static final class ReadResult {
        byte[] bytes;
        String text;
        Header header;
        int corrected, erasures;
        String variant;
        double quality, radius, sigma;
        double[][] quad;
        Hm h;
        Layout layout;
        String path = "bounded search";
        String reader;
    }

    private static final java.util.Map<String, Integer> STAGE_RANK = java.util.Map.of(
        "detect", 0, "hypothesis", 1, "too small", 1, "header", 2, "RS", 3, "CRC", 4);

    static ReadResult readNormal(Frame I, Known known, boolean meshOpt) {
        List<Hyp> hs = new ArrayList<>();
        if (known != null) {
            Layout A = layout(known.size);
            Hm t = homography(corners(A), known.quad);
            double[] r = whiteBalance(I, t, A);
            Hyp d = new Hyp();
            d.h = t; d.l = A; d.mode = known.mode;
            d.quad = new double[4][];
            for (int i = 0; i < 4; i++) d.quad[i] = known.quad[i].clone();
            d.white = r;
            Score sc = hypothesisScore(I, t, A, known.mode, r, false);
            d.score = sc.score; d.cost = sc.cost;
            hs.add(d);
        } else {
            List<PQEntry> cands = new ArrayList<>();
            if (PRISM_PQ) {
                try {
                    cands.addAll(detectPQ(I));
                } catch (Exception ex) { }
                try {
                    for (double[][] q : detect(I)) {
                        PQEntry e = new PQEntry();
                        e.quad = q; e.sz = -1; e.r0 = false;
                        cands.add(e);
                    }
                } catch (Exception ex) {
                    if (cands.isEmpty()) throw ex;
                }
            } else {
                for (double[][] q : detect(I)) {
                    PQEntry e = new PQEntry();
                    e.quad = q; e.sz = -1; e.r0 = false;
                    cands.add(e);
                }
            }
            for (PQEntry e : cands) {
                int sz0 = e.sz >= 0 ? e.sz : 0, sz1 = e.sz >= 0 ? e.sz : 5;
                int rots = e.r0 ? 1 : 4;
                for (int sz = sz0; sz <= sz1; sz++) {
                    Layout r2 = layout(sz);
                    for (int o = 0; o < rots; o++) {
                        double[][] i2 = new double[4][];
                        for (int t = 0; t < 4; t++) i2[t] = e.quad[(t + o) % 4];
                        Hm a;
                        try {
                            a = homography(corners(r2), i2);
                        } catch (Exception ex) { continue; }
                        double[] g2 = whiteBalance(I, a, r2);
                        for (int mode = 0; mode < 2; mode++) {
                            Score l2 = hypothesisScore(I, a, r2, mode, g2, true);
                            Hyp d = new Hyp();
                            d.h = a; d.l = r2; d.mode = mode; d.quad = i2; d.white = g2; d.rot = o;
                            d.pp = e.r0;
                            d.score = l2.score; d.cost = l2.cost;
                            hs.add(d);
                        }
                    }
                }
            }
            hs.sort((x, y) -> x.score != y.score ? Double.compare(y.score, x.score) : Double.compare(x.cost, y.cost));
            if (PRISM_PQ) {
                List<Hyp> sel = new ArrayList<>();
                for (Hyp d : hs) if (!d.pp) { sel.add(d); if (sel.size() == 4) break; }
                int add = 0;
                for (Hyp d : hs) if (d.pp) { sel.add(d); if (++add == 4) break; }
                hs = sel;
            } else if (hs.size() > 4) hs = new ArrayList<>(hs.subList(0, 4));
        }
        RuntimeException bestErr = null;
        RuntimeException qErr = new StageError("hypothesis", "Code pattern not recognized. Try better light or a closer photo.");
        for (Hyp hyp : hs) {
            try {
                Hm h = hyp.h;
                Layout n = hyp.l;
                int s = hyp.mode;
                double[][] Cq = hyp.quad;
                double[] E = hyp.white;
                if (known == null && hyp.score > .92) {
                    if (s == 0 && n.size < 4) {
                        try {
                            ClassifyResult cls = classify(I, h, n, s, E, null);
                            DecodeResult dec = decodeWithGlare(cls);
                            ReadResult r = toReadResult(dec);
                            r.quality = hyp.score; r.quad = Cq; r.h = h; r.layout = n; r.sigma = cls.sigma;
                            r.radius = Math.hypot(Cq[1][0] - Cq[0][0], Cq[1][1] - Cq[0][1]) / n.W;
                            return r;
                        } catch (RuntimeException ignored) {}
                    }
                }
                if (known == null) {
                    RefineResult rr = refine(I, h, n, s, Cq, E);
                    h = rr.h;
                    Cq = rr.quad;
                    E = whiteBalance(I, h, n);
                }
                double B = hypothesisScore(I, h, n, s, E, false).score;
                if (B < (s != 0 ? .75 : MIN_SCORE))
                    throw new StageError("hypothesis", "Known cells do not match");
                double[] md1 = mapDelta(h, n.W / 2, n.H / 2, 1, 0);
                double[] md2 = mapDelta(h, n.W / 2, n.H / 2, 0, 1);
                double frad = Math.min(Math.hypot(md1[0], md1[1]), Math.hypot(md2[0], md2[1]));
                if (frad < (n.size >= 4 ? 2 : MIN_RADIUS))
                    throw new StageError("too small", "Too small. Move closer or use a larger image.");
                ClassifyResult c = null;
                List<MeshPt> m = null;
                try {
                    c = classify(I, h, n, s, E, null);
                } catch (RuntimeException ex) {
                    if (!meshOpt) throw ex;
                    qErr = ex;
                }
                DecodeResult w = null;
                try {
                    if (c != null) w = decodeWithGlare(c);
                } catch (RuntimeException ex) { qErr = ex; }
                if (w == null && meshOpt) {
                    m = buildMesh(I, h, n, s, E, null);
                    m = buildMesh(I, h, n, s, E, m);
                    c = classify(I, h, n, s, E, m);
                    try {
                        w = decodeWithGlare(c);
                    } catch (RuntimeException ex) { qErr = ex; }
                }
                if (w != null) {
                    ReadResult r = toReadResult(w);
                    r.quality = B; r.radius = frad; r.quad = Cq; r.h = h; r.layout = n; r.sigma = c.sigma;
                    return r;
                }
                throw qErr;
            } catch (RuntimeException ex) {
                if (bestErr == null || STAGE_RANK.getOrDefault(stageOf(ex), 0) > STAGE_RANK.getOrDefault(stageOf(bestErr), 0))
                    bestErr = ex;
                String es = stageOf(ex), qs = stageOf(qErr);
                if (!(qErr != null && !("RS".equals(es) || "CRC".equals(es)) && ("RS".equals(qs) || "CRC".equals(qs))))
                    qErr = ex;
            }
        }
        throw bestErr != null ? bestErr : qErr;
    }

    private static ReadResult toReadResult(DecodeResult d) {
        ReadResult r = new ReadResult();
        r.bytes = d.bytes; r.text = d.text; r.header = d.header;
        r.corrected = d.corrected; r.erasures = d.erasures; r.variant = d.variant;
        return r;
    }

    static ReadResult readImage(Frame I) {
        return readImage(I, null);
    }

    static ReadResult readImage(Frame I, Known known) {
        try {
            ReadResult r = readNormal(I, known, true);
            if ((r.bytes == null || r.bytes.length == 0) && r.quality < .8)
                throw new StageError("hypothesis", "Empty result lacks a strong code-pattern match");
            return r;
        } catch (RuntimeException ex) {
            throw ex;
        }
    }

    // ===== localNormalize (PrismLocal.normalize JS fallback) =====

    static final class RawImage {
        int width, height;
        byte[] data; // RGBA
        RawImage(int w, int h, byte[] d) { width = w; height = h; data = d; }
    }

    static float[] slidingMaxRows(float[] A, int w, int h, int r) {
        float[] o = new float[A.length];
        int iSize = Math.max(w, h) + 2 * r + 1;
        int[] g = new int[iSize];
        double[] l = new double[iSize];
        for (int y = 0; y < h; y++) {
            int t = 0, i = 0;
            int I = y * w;
            for (int a = -r; a < w + r; a++) {
                int idx = I + Math.max(0, Math.min(w - 1, a));
                double hv = A[idx];
                while (i > t && l[i - 1] <= hv) i--;
                g[i] = a;
                l[i] = hv;
                i++;
                while (g[t] < a - 2 * r) t++;
                if (a >= r) o[I + a - r] = (float) l[t];
            }
        }
        return o;
    }

    static float[] slidingMaxCols(float[] inp, int w, int h, int r) {
        float[] out = new float[inp.length];
        int iSize = Math.max(w, h) + 2 * r + 1;
        int[] g = new int[iSize];
        double[] l = new double[iSize];
        for (int x = 0; x < w; x++) {
            int t = 0, i = 0;
            for (int hh = -r; hh < h + r; hh++) {
                int idx = Math.max(0, Math.min(h - 1, hh)) * w + x;
                double nv = inp[idx];
                while (i > t && l[i - 1] <= nv) i--;
                g[i] = hh;
                l[i] = nv;
                i++;
                while (g[t] < hh - 2 * r) t++;
                if (hh >= r) out[(hh - r) * w + x] = (float) l[t];
            }
        }
        return out;
    }

    static RawImage localNormalize(RawImage image) {
        int w = image.width, h = image.height;
        byte[] data = image.data;
        int[][] hist = new int[3][256];
        float[][] a = new float[3][w * h];
        for (int i = 0; i < w * h; i++)
            for (int c = 0; c < 3; c++) {
                hist[c][data[4 * i + c] & 0xFF]++;
                a[c][i] = data[4 * i + c] & 0xFF;
            }
        int[] black = new int[3];
        for (int c = 0; c < 3; c++) {
            int r = 0, v = 0;
            for (int o = 0; o < 256; o++) {
                r += hist[c][o];
                if (r > w * h * .02) { v = o; break; }
            }
            black[c] = v;
        }
        int r2 = jsround(.035 * Math.min(w, h));
        byte[] out = new byte[w * h * 4];
        for (int c = 0; c < 3; c++) {
            float[] gmap = slidingMaxCols(slidingMaxRows(a[c], w, h, r2), w, h, r2);
            for (int i = 0; i < w * h; i++) {
                double v = 255 * ((double) a[c][i] - black[c]) / Math.max(30, (double) gmap[i] - black[c]);
                out[4 * i + c] = (byte) u8(v);
            }
        }
        for (int i = 0; i < w * h; i++) out[4 * i + 3] = (byte) 255;
        return new RawImage(w, h, out);
    }

    // ===== distance fields (PrismDistance.fields JS fallback) =====

    static final class DistanceFields {
        float[][] maps;
        double scale;
        int w, h;
        DistanceFields(float[][] maps, double scale, int w, int h) {
            this.maps = maps; this.scale = scale; this.w = w; this.h = h;
        }
        double at(int sym, double x, double y) {
            y *= scale;
            x *= scale;
            if (x < 0 || y < 0 || x >= w - 1 || y >= h - 1) return 12;
            int i = (int) Math.floor(x), l = (int) Math.floor(y);
            double I = x - i, hh = y - l;
            float[] n = maps[sym];
            int s = l * w + i;
            return (n[s] * (1 - I) + n[s + 1] * I) * (1 - hh)
                + (n[s + w] * (1 - I) + n[s + w + 1] * I) * hh;
        }
    }

    static void chamfer(float[] A, int w, int h) {
        for (int y = 0; y < h; y++)
            for (int x = 0; x < w; x++) {
                int o = y * w + x;
                double a = A[o];
                if (x > 0) a = Math.min(a, A[o - 1] + 1);
                if (y > 0) a = Math.min(a, A[o - w] + 1);
                if (x > 0 && y > 0) a = Math.min(a, A[o - w - 1] + 1.414);
                if (x < w - 1 && y > 0) a = Math.min(a, A[o - w + 1] + 1.414);
                A[o] = (float) a;
            }
        for (int y = h - 1; y >= 0; y--)
            for (int x = w - 1; x >= 0; x--) {
                int o = y * w + x;
                double a = A[o];
                if (x < w - 1) a = Math.min(a, A[o + 1] + 1);
                if (y < h - 1) a = Math.min(a, A[o + w] + 1);
                if (x < w - 1 && y < h - 1) a = Math.min(a, A[o + w + 1] + 1.414);
                if (x > 0 && y < h - 1) a = Math.min(a, A[o + w - 1] + 1.414);
                A[o] = (float) a;
            }
    }

    static DistanceFields distFields(RawImage image) {
        int w0 = image.width, h0 = image.height;
        byte[] data = image.data;
        double e = Math.min(1, 240.0 / Math.max(w0, h0));
        int t = jsround(w0 * e), r = jsround(h0 * e);
        int[][] hist = new int[3][256];
        for (int off = 0; off < w0 * h0 * 4; off += 16)
            for (int c = 0; c < 3; c++) hist[c][data[off + c] & 0xFF]++;
        int aCount = (w0 * h0 * 4 + 15) / 16;
        int[][] levels = new int[3][2];
        for (int c = 0; c < 3; c++) {
            int lo = 0, hi = 255, acc = 0;
            for (int v = 0; v < 256; v++) {
                acc += hist[c][v];
                if (acc >= .02 * aCount) { lo = v; break; }
            }
            acc = 0;
            for (int v = 0; v < 256; v++) {
                acc += hist[c][v];
                if (acc >= .98 * aCount) { hi = v; break; }
            }
            levels[c][0] = lo;
            levels[c][1] = hi;
        }
        float[][] maps = new float[9][];
        for (int k = 0; k < 9; k++) {
            maps[k] = new float[t * r];
            Arrays.fill(maps[k], 1e3f);
        }
        java.util.Map<Integer, Integer> cache = new HashMap<>();
        for (int oy = 0; oy < r; oy++)
            for (int ox = 0; ox < t; ox++) {
                int off = 4 * ((int) (oy / e) * w0 + (int) (ox / e));
                double[] I = new double[3];
                for (int c = 0; c < 3; c++)
                    I[c] = Math.max(0.0, Math.min(1.0,
                        ((double) (data[off + c] & 0xFF) - levels[c][0]) / Math.max(20, levels[c][1] - levels[c][0])));
                int key = 32 * (32 * jsround(31 * I[0]) + jsround(31 * I[1])) + jsround(31 * I[2]);
                Integer sym = cache.get(key);
                if (sym == null) {
                    sym = nearest(new double[]{lin(I[0]), lin(I[1]), lin(I[2])}, 0);
                    cache.put(key, sym);
                }
                maps[sym][oy * t + ox] = 0f;
            }
        for (int k = 0; k < 9; k++) {
            float[] A = maps[k];
            chamfer(A, t, r);
            float[] einv = new float[A.length];
            for (int i = 0; i < A.length; i++) einv[i] = A[i] == 0 ? 1e3f : 0f;
            chamfer(einv, t, r);
            for (int i = 0; i < A.length; i++)
                A[i] = (float) (A[i] / .6 + .7 * Math.max(0.0, 1.7 - einv[i] / .6));
        }
        return new DistanceFields(maps, e, t, r);
    }

    // ===== detectTexture =====

    static double[] TEXTURE_CONFIG = null; // {threshold, edge}

    static List<double[][]> detectTexture(Frame f) {
        double edge = TEXTURE_CONFIG != null ? TEXTURE_CONFIG[1] : .13;
        double t = Math.min(1, 320.0 / Math.max(f.w, f.h));
        int i = jsround(f.w * t), g = jsround(f.h * t);
        float[] l = new float[i * g * 3];
        for (int yy = 0; yy < g; yy++)
            for (int xx = 0; xx < i; xx++) {
                double a = xx / t, gg = yy / t;
                int I = 3 * (yy * i + xx);
                if (a < 0 || gg < 0 || a >= f.w - 1 || gg >= f.h - 1) {
                    float v = (float) srgb(1);
                    l[I] = l[I + 1] = l[I + 2] = v;
                    continue;
                }
                int hx = (int) Math.floor(a), ny = (int) Math.floor(gg);
                double s = a - hx, C = gg - ny;
                int Q = 3 * (ny * f.w + hx);
                for (int c = 0; c < 3; c++) {
                    double v = ((f.p[Q + c]) * (1 - s) + (f.p[Q + 3 + c]) * s) * (1 - C)
                        + ((f.p[Q + 3 * f.w + c]) * (1 - s) + (f.p[Q + 3 * f.w + 3 + c]) * s) * C;
                    l[I + c] = (float) srgb(v);
                }
            }
        float[] edgeMap = new float[i * g];
        for (int yy = 1; yy < g - 1; yy++)
            for (int xx = 1; xx < i - 1; xx++) {
                int tt = 3 * (yy * i + xx);
                double best = 0;
                for (int A = 0; A < 2; A++) {
                    int off = tt + (A != 0 ? 3 * i : 3);
                    double o = 0;
                    for (int c = 0; c < 3; c++) o += (l[tt + c] - l[off + c]) * (l[tt + c] - l[off + c]);
                    best = Math.max(best, Math.sqrt(o));
                }
                edgeMap[yy * i + xx] = best > edge ? 1f : 0f;
            }
        float[] integ = new float[(i + 1) * (g + 1)];
        for (int yy = 0; yy < g; yy++) {
            double acc = 0;
            for (int xx = 0; xx < i; xx++) {
                acc += edgeMap[yy * i + xx];
                integ[(yy + 1) * (i + 1) + xx + 1] = (float) (integ[yy * (i + 1) + xx + 1] + acc);
            }
        }
        double thresh = TEXTURE_CONFIG != null ? TEXTURE_CONFIG[0] : .33;
        int radius = 4;
        byte[] h = new byte[i * g];
        for (int yy = 0; yy < g; yy++)
            for (int xx = 0; xx < i; xx++) {
                int t0 = Math.max(0, xx - radius), r0 = Math.min(i, xx + radius + 1);
                int o0 = Math.max(0, yy - radius), a0 = Math.min(g, yy + radius + 1);
                double cnt = integ[a0 * (i + 1) + r0] - integ[o0 * (i + 1) + r0]
                    - integ[a0 * (i + 1) + t0] + integ[o0 * (i + 1) + t0];
                h[yy * i + xx] = cnt / ((r0 - t0) * (a0 - o0)) > thresh ? (byte) 1 : 0;
            }
        h = morph(h, i, g, 1, true);
        h = morph(h, i, g, 1, false);
        // connected components
        byte[] seen = new byte[h.length];
        List<double[][]> out = new ArrayList<>();
        int[] cqueue = new int[h.length];
        List<int[]> cands = new ArrayList<>();
        List<TexCand> candList = new ArrayList<>();
        for (int start = 0; start < h.length; start++) {
            if (h[start] == 0 || seen[start] != 0) continue;
            int e2 = 0, t2 = 1;
            List<double[]> boundary = new ArrayList<>();
            cqueue[0] = start;
            seen[start] = 1;
            while (e2 < t2) {
                int cur = cqueue[e2++];
                int ox = cur % i, oy = cur / i;
                boolean isB = false;
                int[] nbs = {ox > 0 ? cur - 1 : -1, ox < i - 1 ? cur + 1 : -1,
                             oy > 0 ? cur - i : -1, oy < g - 1 ? cur + i : -1};
                for (int nb : nbs) {
                    if (nb < 0 || h[nb] == 0) isB = true;
                    else if (seen[nb] == 0) { seen[nb] = 1; cqueue[t2] = nb; t2++; }
                }
                if (isB) boundary.add(new double[]{ox, oy});
            }
            if (t2 < 100) continue;
            List<double[]> hu = hull(boundary);
            double ar = area(hu);
            double mnx = Double.POSITIVE_INFINITY, mxx = Double.NEGATIVE_INFINITY;
            double mny = Double.POSITIVE_INFINITY, mxy = Double.NEGATIVE_INFINITY;
            for (double[] p : hu) {
                mnx = Math.min(mnx, p[0]); mxx = Math.max(mxx, p[0]);
                mny = Math.min(mny, p[1]); mxy = Math.max(mxy, p[1]);
            }
            double aspect = (mxx - mnx) / (mxy - mny);
            if (t2 / ar < .04 || aspect < .4 || aspect > 2.5) continue;
            TexCand tc = new TexCand();
            tc.hu = hu; tc.tail = t2; tc.boundary = boundary; tc.ar = ar;
            candList.add(tc);
        }
        candList.sort((x, y) -> Double.compare(y.ar, x.ar));
        if (candList.isEmpty())
            throw new StageError("detect", "No code found. Use a plain background with a wide white margin.");
        List<double[][]> E = new ArrayList<>();
        for (int ci = 0; ci < Math.min(3, candList.size()); ci++) {
            TexCand cand = candList.get(ci);
            List<double[]> hu = cand.hu;
            // best rotated rect
            double bestArea = Double.POSITIVE_INFINITY;
            double[][] bestRect = null;
            for (int rr = 0; rr < hu.size(); rr++) {
                double[] p0 = hu.get(rr), p1 = hu.get((rr + 1) % hu.size());
                double gx = p1[0] - p0[0], gy = p1[1] - p0[1];
                double L = Math.hypot(gx, gy);
                gx /= L; gy /= L;
                double s0 = Double.POSITIVE_INFINITY, C0 = Double.NEGATIVE_INFINITY;
                double q0 = Double.POSITIVE_INFINITY, E0 = Double.NEGATIVE_INFINITY;
                for (double[] p : hu) {
                    double hs = p[0] * gx + p[1] * gy, ns = -p[0] * gy + p[1] * gx;
                    s0 = Math.min(s0, hs); C0 = Math.max(C0, hs);
                    q0 = Math.min(q0, ns); E0 = Math.max(E0, ns);
                }
                double B = (C0 - s0) * (E0 - q0);
                if (B < bestArea) {
                    bestArea = B;
                    double[][] rect = {{s0, q0}, {C0, q0}, {C0, E0}, {s0, E0}};
                    bestRect = new double[4][];
                    for (int k = 0; k < 4; k++) {
                        double A2 = rect[k][0], b2 = rect[k][1];
                        bestRect[k] = new double[]{(A2 * gx - b2 * gy + .5) / t, (A2 * gy + b2 * gx + .5) / t};
                    }
                }
            }
            if (bestRect != null) E.add(bestRect);
            // simplified quad (no min-area break)
            List<double[]> r = new ArrayList<>();
            for (double[] p : hu) r.add(p.clone());
            while (r.size() > 4) {
                double mn = Double.POSITIVE_INFINITY;
                int at = 0;
                for (int k = 0; k < r.size(); k++) {
                    double[] pa = r.get((k + r.size() - 1) % r.size());
                    double[] pb = r.get((k + 1) % r.size());
                    double v = Math.abs(cross(pa, r.get(k), pb)) / Math.max(.1, Math.hypot(pb[0] - pa[0], pb[1] - pa[1]));
                    if (v < mn) { mn = v; at = k; }
                }
                r.remove(at);
            }
            if (r.size() == 4) {
                double[][] q4 = new double[4][];
                for (int k = 0; k < 4; k++) q4[k] = new double[]{(r.get(k)[0] + .5) / t, (r.get(k)[1] + .5) / t};
                E.add(q4);
                List<double[]> lines = new ArrayList<>();
                for (int k = 0; k < 4; k++) {
                    double[] p0 = r.get(k), p1 = r.get((k + 1) % 4);
                    int i0 = -1, g0 = -1;
                    for (int ix = 0; ix < hu.size(); ix++) {
                        double[] p = hu.get(ix);
                        if (p[0] == p0[0] && p[1] == p0[1]) i0 = ix;
                        if (p[0] == p1[0] && p[1] == p1[1]) g0 = ix;
                    }
                    double[] longest = null, hp = p0, hn = p1;
                    double longestLen = 0;
                    int kk = i0;
                    while (kk != g0 && i0 >= 0) {
                        double[] pa = hu.get(kk), pb = hu.get((kk + 1) % hu.size());
                        double dd = Math.hypot(pa[0] - pb[0], pa[1] - pb[1]);
                        if (dd > longestLen) { longestLen = dd; hp = pa; hn = pb; }
                        kk = (kk + 1) % hu.size();
                    }
                    final double[] fhp = hp, fhn = hn, fl = {Math.max(1, longestLen)};
                    List<double[]> pts = new ArrayList<>();
                    for (double[] p : cand.boundary)
                        if (Math.abs(cross(fhp, fhn, p)) / fl[0] < 2) pts.add(p);
                    lines.add(fitLine(pts.size() > 2 ? pts : List.of(fhp, fhn)));
                }
                try {
                    double[][] quad = new double[4][];
                    for (int k = 0; k < 4; k++) quad[k] = intersect(lines.get((k + 3) % 4), lines.get(k));
                    double ar2 = area(Arrays.asList(quad));
                    if (.6 * cand.ar < ar2 && ar2 < 1.5 * cand.ar) {
                        double[][] q5 = new double[4][];
                        for (int k = 0; k < 4; k++) q5[k] = new double[]{(quad[k][0] + .5) / t, (quad[k][1] + .5) / t};
                        E.add(q5);
                    }
                } catch (Exception ignored) {}
            }
            // simplified quad with .7 break
            List<double[]> o = new ArrayList<>();
            for (double[] p : hu) o.add(p.clone());
            while (o.size() > 4) {
                double mn = Double.POSITIVE_INFINITY;
                int at = 0;
                for (int k = 0; k < o.size(); k++) {
                    double[] pa = o.get((k + o.size() - 1) % o.size());
                    double[] pb = o.get((k + 1) % o.size());
                    double v = Math.abs(cross(pa, o.get(k), pb)) / Math.hypot(pb[0] - pa[0], pb[1] - pa[1]);
                    if (v < mn) { mn = v; at = k; }
                }
                if (mn > .7) break;
                o.remove(at);
            }
            double[][] edges = new double[o.size()][];
            List<double[]> edgeList = new ArrayList<>();
            for (int k = 0; k < o.size(); k++) {
                double[] a = o.get(k), b = o.get((k + 1) % o.size());
                edgeList.add(new double[]{-Math.hypot(b[0] - a[0], b[1] - a[1]), k});
            }
            edgeList.sort(Comparator.comparingDouble(x -> x[0]));
            List<double[]> top4 = new ArrayList<>(edgeList.subList(0, Math.min(4, edgeList.size())));
            top4.sort(Comparator.comparingDouble(x -> x[1]));
            List<double[]> lines2 = new ArrayList<>();
            for (int k = 0; k < 4; k++) {
                int ki = (int) top4.get(k)[1];
                double[] pa = o.get(ki), pb = o.get((ki + 1) % o.size());
                double L = Math.hypot(pb[0] - pa[0], pb[1] - pa[1]);
                List<double[]> pts = new ArrayList<>();
                for (double[] p : cand.boundary)
                    if (Math.abs(cross(pa, pb, p)) / L < 2) pts.add(p);
                lines2.add(fitLine(pts.size() >= 2 ? pts : List.of(pa, pb)));
            }
            try {
                double[][] quad = new double[4][];
                for (int k = 0; k < 4; k++) quad[k] = intersect(lines2.get((k + 3) % 4), lines2.get(k));
                double[][] q6 = new double[4][];
                for (int k = 0; k < 4; k++) q6[k] = new double[]{(quad[k][0] + .5) / t, (quad[k][1] + .5) / t};
                E.add(q6);
            } catch (Exception ignored) {}
        }
        if (E.isEmpty()) throw new StageError("detect", "Could not fit four edges");
        return E;
    }

    static final class TexCand {
        List<double[]> hu, boundary;
        int tail;
        double ar;
    }

    // ===== PrismDistFit.read =====

    static final class FitCand {
        Hm h; Layout l; double[][] quad; double score, cost;
    }

    static double[] warpCostInit(Hm h, Layout l, DistanceFields fields) {
        double r = 0;
        int o = 0;
        Cell[] known = l.known;
        int step = Math.max(1, known.length / 48);
        for (int a = 0; a < known.length; a += step) {
            Cell cell = known[a];
            double[] g = mapH(h, cell.x, cell.y);
            double lv = fields.at((int) knownSymbol(cell, 0), g[0], g[1]);
            r += Math.min(25, lv * lv);
            o++;
        }
        return new double[]{r / o, 1 / (1 + r / o)}; // {cost, score}
    }

    static ReadResult distFitRead(RawImage image) {
        DistanceFields fields = distFields(image);
        Frame f = new Frame(image.width, image.height, image.data);
        List<double[][]> cands = new ArrayList<>();
        try {
            cands.addAll(detectTexture(f));
        } catch (Exception ignored) {}
        try {
            for (double[] cfg : new double[][]{{.5, .13}, {.4, .2}}) {
                TEXTURE_CONFIG = cfg;
                cands.addAll(detectTexture(f));
            }
            TEXTURE_CONFIG = null;
        } catch (Exception e) {
            TEXTURE_CONFIG = null;
        }
        List<double[][]> kept = new ArrayList<>();
        for (double[][] qd : cands) {
            boolean dup = false;
            for (double[][] prev : kept) {
                for (int rot = 0; rot < 4 && !dup; rot++) {
                    double s = 0;
                    for (int k = 0; k < 4; k++)
                        s += (qd[k][0] - prev[(k + rot) % 4][0]) * (qd[k][0] - prev[(k + rot) % 4][0])
                            + (qd[k][1] - prev[(k + rot) % 4][1]) * (qd[k][1] - prev[(k + rot) % 4][1]);
                    if (s < 100) dup = true;
                }
                if (dup) break;
            }
            if (!dup) kept.add(qd);
        }
        List<double[][]> scaled = new ArrayList<>();
        for (double[][] qd : kept)
            for (double sc : new double[]{1, 1.04, 1.08}) {
                double cx = 0, cy = 0;
                for (double[] p : qd) { cx += p[0]; cy += p[1]; }
                cx /= 4; cy /= 4;
                double[][] q2 = new double[4][];
                for (int k = 0; k < 4; k++)
                    q2[k] = new double[]{cx + (qd[k][0] - cx) * sc, cy + (qd[k][1] - cy) * sc};
                scaled.add(q2);
            }
        List<FitCand> o = new ArrayList<>();
        for (double[][] C : scaled)
            for (int Q = 0; Q < 6; Q++) {
                Layout E = layout(Q);
                for (int B = 0; B < 4; B++) {
                    double[][] fq = new double[4][];
                    for (int k = 0; k < 4; k++) fq[k] = C[(k + B) % 4].clone();
                    Hm c = homography(corners(E), fq);
                    double[] w = warpCostInit(c, E, fields);
                    double[] u = new double[10];
                    for (int d6 : new int[]{-6, 0, 6})
                        for (int y6 : new int[]{-6, 0, 6})
                            for (int M : new int[]{0, 6})
                                for (int D : new int[]{0, 3}) {
                                    c.warp = new Warp();
                                    c.warp.W = E.W; c.warp.H = E.H;
                                    c.warp.p = new double[]{d6, 0, 0, 0, 0, y6, M, D, 0, 0};
                                    double[] p = warpCostInit(c, E, fields);
                                    if (p[1] > w[1] || (p[1] == w[1] && p[0] < w[0])) {
                                        w = p;
                                        u = c.warp.p.clone();
                                    }
                                }
                    for (int F : new int[]{-6, 0, 6})
                        for (int k6 : new int[]{-6, 0, 6})
                            for (int G : new int[]{0, -3}) {
                                c.warp = new Warp();
                                c.warp.W = E.W; c.warp.H = E.H;
                                c.warp.p = new double[]{0, 0, F, k6, 0, 0, 0, 0, G, G};
                                double[] b = warpCostInit(c, E, fields);
                                if (b[1] > w[1]) {
                                    w = b;
                                    u = c.warp.p.clone();
                                }
                            }
                    c.warp = new Warp();
                    c.warp.W = E.W; c.warp.H = E.H;
                    c.warp.p = u;
                    FitCand d = new FitCand();
                    d.h = c; d.l = E; d.quad = fq;
                    d.cost = w[0]; d.score = w[1];
                    o.add(d);
                }
            }
        o.sort((x, y) -> x.score != y.score ? Double.compare(y.score, x.score) : Double.compare(x.cost, y.cost));
        List<FitCand> kept2 = new ArrayList<>();
        for (FitCand L : o) {
            boolean dup = false;
            for (FitCand prev : kept2) {
                if (L.l.size != prev.l.size) continue;
                double s = 0;
                for (int k = 0; k < 4; k++)
                    s += (L.quad[k][0] - prev.quad[k][0]) * (L.quad[k][0] - prev.quad[k][0])
                        + (L.quad[k][1] - prev.quad[k][1]) * (L.quad[k][1] - prev.quad[k][1]);
                if (s < 2) {
                    boolean close = true;
                    for (int k = 0; k < 10; k++)
                        if (Math.abs(L.h.warp.p[k] - prev.h.warp.p[k]) >= .1) { close = false; break; }
                    if (close) { dup = true; break; }
                }
            }
            if (!dup) kept2.add(L);
        }
        o = kept2;
        RuntimeException gErr = new RuntimeException("Nonlinear geometry did not decode");
        for (int li = 0; li < Math.min(20, o.size()); li++) {
            FitCand L = o.get(li);
            Hm[] R = {L.h};
            Layout S = L.l;
            double[][] N = L.quad;
            Warp U = R[0].warp;
            R[0].warp = U;
            Cell[] J;
            {
                int st = Math.max(1, S.known.length / 160);
                List<Cell> jl = new ArrayList<>();
                for (int k = 0; k < S.known.length; k++)
                    if (k % st == 0) jl.add(S.known[k]);
                J = jl.toArray(new Cell[0]);
            }
            List<List<Cell>> H = new ArrayList<>();
            for (int e2 = 0; e2 < 24; e2++) {
                List<Cell> hl = new ArrayList<>();
                for (Cell c : S.headers) if (c.header % 24 == e2) hl.add(c);
                H.add(hl);
            }
            final Cell[] fJ = J;
            final Layout fS = S;
            class Cost {
                double eval() {
                    double[] A = new double[fJ.length];
                    for (int ai = 0; ai < fJ.length; ai++) {
                        Cell cell = fJ[ai];
                        double[] pt = mapH(R[0], cell.x, cell.y);
                        double d2 = fields.at((int) knownSymbol(cell, 0), pt[0], pt[1]);
                        A[ai] = Math.min(64, d2 * d2);
                    }
                    Arrays.sort(A);
                    int t85 = (int) (.85 * A.length);
                    double r85 = 0;
                    for (int ai = 0; ai < t85; ai++) r85 += A[ai];
                    r85 /= t85;
                    double o24 = 0;
                    for (int A24 = 0; A24 < 24; A24++) {
                        double t2 = 0, r2 = 0;
                        for (Cell cell : H.get(A24)) {
                            double[] pt = mapH(R[0], cell.x, cell.y);
                            double a2 = fields.at(8, pt[0], pt[1]);
                            double i2 = fields.at(0, pt[0], pt[1]);
                            t2 += Math.min(36, a2 * a2);
                            r2 += Math.min(36, i2 * i2);
                        }
                        o24 += Math.min(t2, r2);
                    }
                    return r85 + o24 / 72 * .35;
                }
            }
            Cost costFn = new Cost();
            double W = costFn.eval();
            double[] K = R[0].warp.p;
            double[] P = K.clone();
            for (int Xv : new int[]{-8, -4, 0, 4, 8})
                for (int Ov : new int[]{-2, 0, 3, 6, 9}) {
                    boolean V = Math.abs(K[2]) + Math.abs(K[3]) > Math.abs(K[0]) + Math.abs(K[5]);
                    int j = V ? 8 : 6;
                    K[V ? 2 : 0] = Xv;
                    K[j] = V ? -Ov : Ov;
                    double sc = costFn.eval();
                    if (sc < W) {
                        W = sc;
                        P = K.clone();
                    }
                }
            System.arraycopy(P, 0, K, 0, 10);
            for (double step : new double[]{2, 1, .5, .25, .125}) {
                boolean br = false;
                for (int it = 0; it < 3 && !br; it++) {
                    boolean improved = false;
                    for (int oA = 0; oA < 10; oA++) {
                        double aA = K[oA], iA = aA;
                        for (int gA : new int[]{-1, 1}) {
                            K[oA] = aA + gA * step;
                            if (Math.abs(K[oA]) > 12) continue;
                            double sc = costFn.eval();
                            if (sc < W) {
                                W = sc;
                                iA = K[oA];
                                improved = true;
                            }
                        }
                        K[oA] = iA;
                    }
                    Warp tA = R[0].warp;
                    double rA = Math.hypot(N[1][0] - N[0][0], N[1][1] - N[0][1]) / fS.W;
                    for (int IA = 0; IA < 4; IA++)
                        for (int hA = 0; hA < 2; hA++) {
                            double nA = N[IA][hA], sA_ = nA;
                            for (int CA_ : new int[]{-1, 1}) {
                                N[IA][hA] = nA + CA_ * step * rA * .35;
                                Hm QA = homography(corners(fS), N);
                                QA.warp = tA;
                                Hm prevR = R[0];
                                R[0] = QA;
                                double sc = costFn.eval();
                                if (sc < W) {
                                    W = sc;
                                    sA_ = N[IA][hA];
                                    improved = true;
                                } else {
                                    R[0] = prevR;
                                }
                            }
                            N[IA][hA] = sA_;
                            R[0] = homography(corners(fS), N);
                            R[0].warp = tA;
                        }
                    if (!improved) br = true;
                }
            }
            double[] q = whiteBalance(f, R[0], S);
            try {
                ClassifyResult cA = null;
                DecodeResult fA;
                try {
                    cA = classify(f, R[0], S, 0, q, null);
                    if (cA.knownMatch < .65) throw new RuntimeException("Weak known-cell support");
                    fA = decodeWithGlare(cA.copyWithHeaders(cA.stream, 3));
                } catch (RuntimeException mAErr) {
                    if (cA == null || cA.knownMatch < .5 || W > 3.5) throw mAErr;
                    List<MeshPt> wA = buildDenseMesh(f, R[0], S, 0, q, null);
                    wA = buildDenseMesh(f, R[0], S, 0, q, wA);
                    cA = classify(f, R[0], S, 0, q, wA);
                    if (cA.knownMatch < .7) throw new RuntimeException("Weak mesh known-cell support");
                    fA = decodeWithGlare(cA.copyWithHeaders(cA.stream, 3));
                }
                if (fA.bytes == null || fA.bytes.length == 0)
                    throw new RuntimeException("Nonlinear recovery does not accept empty payload hypotheses");
                ReadResult r = toReadResult(fA);
                r.quality = cA.knownMatch;
                r.quad = N;
                r.h = R[0];
                r.layout = S;
                r.sigma = cA.sigma;
                r.radius = Math.hypot(N[1][0] - N[0][0], N[1][1] - N[0][1]) / S.W;
                r.path = "original cells + fitted nonlinear surface";
                r.reader = "original cells + fitted nonlinear surface";
                return r;
            } catch (RuntimeException uAErr) {
                gErr = uAErr;
            }
        }
        throw gErr;
    }

    // ===== PrismFastReader.read =====

    static ReadResult fastReaderRead(RawImage image) {
        MIN_RADIUS = PRISM_MIX ? .55 : 4; // worker onmessage sets CFG.minRadius from the mix flag
        if (PRISM_MIX) {
            ReadResult z = mixDirect(image);
            if (z != null) return z;
        }
        RuntimeException err;
        try {
            return readImage(new Frame(image.width, image.height, image.data));
        } catch (RuntimeException e) {
            err = e;
        }
        try {
            RawImage n = localNormalize(image);
            return distFitRead(n);
        } catch (RuntimeException e) {
            err = e;
        }
        throw err;
    }

    public static void main(String[] args) throws Exception {
        if (args.length < 3) {
            System.err.println("usage: java PrismReader.java file.rgba W H [fast|chain|mix]");
            System.exit(2);
        }
        String file = args[0];
        int w = Integer.parseInt(args[1]), h = Integer.parseInt(args[2]);
        boolean fast = args.length > 3 && args[3].equals("fast");
        byte[] buf = java.nio.file.Files.readAllBytes(java.nio.file.Paths.get(file));
        try {
            ReadResult r;
            if (args.length > 3 && args[3].equals("mix")) {
                PRISM_MIX = true;
                try { r = fastReaderRead(new RawImage(w, h, buf)); }
                finally { PRISM_MIX = false; }
            }
            else if (fast) r = fastReaderRead(new RawImage(w, h, buf));
            else if (args.length > 3 && args[3].equals("chain")) r = chainRead(w, h, buf);
            else r = readImage(new Frame(w, h, buf));
            String b64 = java.util.Base64.getEncoder().encodeToString(r.bytes);
            StringBuilder sb = new StringBuilder();
            sb.append("{\"ok\":true,\"bytes_b64\":\"").append(b64).append("\"");
            sb.append(",\"quality\":").append(r.quality);
            sb.append(",\"radius\":").append(r.radius);
            sb.append(",\"sigma\":").append(r.sigma);
            sb.append(",\"variant\":").append(r.variant == null ? "null" : "\"" + r.variant + "\"");
            sb.append(",\"corrected\":").append(r.corrected);
            sb.append(",\"erasures\":").append(r.erasures);
            sb.append(",\"reader\":\"").append(r.reader != null ? r.reader : "readImage").append("\"");
            sb.append(",\"text\":").append(r.text == null ? "null" : "\"" + r.text.replace("\\", "\\\\").replace("\"", "\\\"") + "\"");
            sb.append("}");
            System.out.println(sb);
        } catch (RuntimeException e) {
            String stage = stageOf(e);
            System.out.println("{\"ok\":false,\"stage\":" + (stage == null ? "null" : "\"" + stage + "\"")
                + ",\"message\":\"" + String.valueOf(e.getMessage()).replace("\"", "\\\"") + "\"}");
        }
    }


    // ================= page chain =================
    // Canvas drawImage resizes are approximated: smoothingQuality 'high' -> separable
    // Lanczos-3 (Pillow-style window, truncated at edges, weights renormalized),
    // smoothingEnabled false -> center-based nearest. Uint8ClampedArray store =
    // clamp + round-half-even (Math.rint).

    static final class CImg {
        int w, h;
        byte[] a; // RGBA row-major
        CImg(int w, int h) { this.w = w; this.h = h; this.a = new byte[w * h * 4]; }
        CImg(int w, int h, byte[] a) { this.w = w; this.h = h; this.a = a; }
    }

    static int u8c(double v) {
        double r = Math.rint(v);
        if (r < 0) r = 0; else if (r > 255) r = 255;
        return (int) r;
    }

    static double lanczos3(double x) {
        x = Math.abs(x);
        if (x < 1e-9) return 1;
        if (x >= 3) return 0;
        double px = Math.PI * x;
        return 3 * Math.sin(px) * Math.sin(px / 3) / (px * px);
    }

    static final class RSz { int[] start; double[][] wt; }

    static RSz resizePlan(int srcN, int dstN) {
        double scale = (double) srcN / dstN;
        double filt = scale > 1 ? scale : 1;
        double support = 3 * filt;
        RSz p = new RSz();
        p.start = new int[dstN];
        p.wt = new double[dstN][];
        for (int i = 0; i < dstN; i++) {
            double center = (i + 0.5) * scale;
            int lo = Math.max(0, (int) Math.ceil(center - support));
            int hi = Math.min(srcN - 1, (int) Math.floor(center + support));
            double[] w = new double[hi - lo + 1];
            double sum = 0;
            for (int j = lo; j <= hi; j++) {
                double v = lanczos3((j + 0.5 - center) / filt);
                w[j - lo] = v;
                sum += v;
            }
            if (sum != 0) for (int k = 0; k < w.length; k++) w[k] /= sum;
            p.start[i] = lo;
            p.wt[i] = w;
        }
        return p;
    }

    static CImg resizeLanczos(CImg s, int W, int H) {
        RSz px = resizePlan(s.w, W), py = resizePlan(s.h, H);
        double[] tmp = new double[s.h * W * 4];
        for (int y = 0; y < s.h; y++)
            for (int x = 0; x < W; x++) {
                double a0 = 0, a1 = 0, a2 = 0, a3 = 0;
                double[] w = px.wt[x];
                for (int k = 0; k < w.length; k++) {
                    int o = (y * s.w + px.start[x] + k) * 4;
                    a0 += w[k] * (s.a[o] & 0xFF); a1 += w[k] * (s.a[o + 1] & 0xFF);
                    a2 += w[k] * (s.a[o + 2] & 0xFF); a3 += w[k] * (s.a[o + 3] & 0xFF);
                }
                int o = (y * W + x) * 4;
                tmp[o] = a0; tmp[o + 1] = a1; tmp[o + 2] = a2; tmp[o + 3] = a3;
            }
        CImg out = new CImg(W, H);
        for (int y = 0; y < H; y++)
            for (int x = 0; x < W; x++) {
                double a0 = 0, a1 = 0, a2 = 0, a3 = 0;
                double[] w = py.wt[y];
                for (int k = 0; k < w.length; k++) {
                    int o = ((py.start[y] + k) * W + x) * 4;
                    a0 += w[k] * tmp[o]; a1 += w[k] * tmp[o + 1];
                    a2 += w[k] * tmp[o + 2]; a3 += w[k] * tmp[o + 3];
                }
                int o = (y * W + x) * 4;
                out.a[o] = (byte) u8c(a0); out.a[o + 1] = (byte) u8c(a1);
                out.a[o + 2] = (byte) u8c(a2); out.a[o + 3] = (byte) u8c(a3);
            }
        return out;
    }

    static CImg resizeNearest(CImg s, int W, int H) {
        CImg o = new CImg(W, H);
        for (int y = 0; y < H; y++) {
            int sy = Math.min(s.h - 1, (int) ((y + 0.5) * s.h / H));
            for (int x = 0; x < W; x++) {
                int sx = Math.min(s.w - 1, (int) ((x + 0.5) * s.w / W));
                System.arraycopy(s.a, (sy * s.w + sx) * 4, o.a, (y * W + x) * 4, 4);
            }
        }
        return o;
    }

    static CImg cropC(CImg s, int x0, int y0, int side) {
        CImg o = new CImg(side, side);
        for (int y = 0; y < side; y++)
            System.arraycopy(s.a, ((y0 + y) * s.w + x0) * 4, o.a, y * side * 4, side * 4);
        return o;
    }

    static CImg lift(CImg img) {
        int w = img.w, h = img.h, n = w * h;
        long[] hist = new long[256];
        for (int i = 0; i < n; i++) {
            int r = img.a[4 * i] & 0xFF, g = img.a[4 * i + 1] & 0xFF, b = img.a[4 * i + 2] & 0xFF;
            hist[(int) ((r * 299.0 + g * 587.0 + b * 114.0) / 1000.0)]++;
        }
        long acc = 0; int hi = 255; double th = n * 0.98;
        for (int v = 0; v < 256; v++) { acc += hist[v]; if (acc >= th) { hi = v; break; } }
        double g = 255.0 / Math.max(30, hi);
        CImg o = new CImg(w, h);
        for (int i = 0; i < n; i++) {
            for (int c = 0; c < 3; c++)
                o.a[4 * i + c] = (byte) u8c(Math.min(255, (img.a[4 * i + c] & 0xFF) * g));
            o.a[4 * i + 3] = (byte) 255;
        }
        return o;
    }

    static CImg liftdn(CImg img0) {
        CImg img = lift(img0);
        int w = img.w, h = img.h;
        double[] wt = {1, 4, 6, 4, 1};
        double[][] tmp = new double[h][w * 3];
        for (int y = 0; y < h; y++)
            for (int x = 0; x < w; x++)
                for (int dx = -2; dx <= 2; dx++) {
                    int xs = Math.min(w - 1, Math.max(0, x + dx));
                    for (int c = 0; c < 3; c++)
                        tmp[y][x * 3 + c] += (img.a[(y * w + xs) * 4 + c] & 0xFF) * wt[dx + 2];
                }
        // Float32Array store after horizontal pass
        for (int y = 0; y < h; y++)
            for (int i = 0; i < w * 3; i++)
                tmp[y][i] = (double) (float) (tmp[y][i] / 16.0);
        CImg o = new CImg(w, h);
        for (int y = 0; y < h; y++)
            for (int x = 0; x < w; x++) {
                for (int c = 0; c < 3; c++) {
                    double s = 0;
                    for (int dy = -2; dy <= 2; dy++) {
                        int ys = Math.min(h - 1, Math.max(0, y + dy));
                        s += tmp[ys][x * 3 + c] * wt[dy + 2];
                    }
                    o.a[(y * w + x) * 4 + c] = (byte) u8c(s / 16.0);
                }
                o.a[(y * w + x) * 4 + 3] = (byte) 255;
            }
        return o;
    }

    static CImg zoomcrop(CImg img, double frac, double scale) {
        int w = img.w, h = img.h;
        int s = (int) Math.round(Math.min(w, h) * frac);
        int x0 = (int) Math.round((w - s) / 2.0), y0 = (int) Math.round((h - s) / 2.0);
        int S = (int) Math.round(s * scale);
        return resizeLanczos(cropC(img, x0, y0, s), S, S);
    }

    static CImg zoom(CImg img) { return zoomcrop(img, 0.45, 3); }

    static CImg unsharp(CImg img, double amt) {
        int w = img.w, h = img.h;
        CImg o = new CImg(w, h);
        for (int y = 0; y < h; y++)
            for (int x = 0; x < w; x++) {
                for (int c = 0; c < 3; c++) {
                    double s = 0; int cnt = 0;
                    for (int dy = -1; dy <= 1; dy++)
                        for (int dx = -1; dx <= 1; dx++) {
                            int yy = y + dy, xx = x + dx;
                            if (yy < 0 || yy >= h || xx < 0 || xx >= w) continue;
                            s += img.a[(yy * w + xx) * 4 + c] & 0xFF;
                            cnt++;
                        }
                    double d = img.a[(y * w + x) * 4 + c] & 0xFF;
                    o.a[(y * w + x) * 4 + c] = (byte) u8c(d + amt * (d - s / cnt));
                }
                o.a[(y * w + x) * 4 + 3] = (byte) 255;
            }
        return o;
    }

    static float[] edgeGrid(CImg img, int[] gwh) {
        int w = img.w, h = img.h;
        int gw = Math.max(32, (int) Math.round(w / 8.0));
        int gh = Math.max(32, (int) Math.round(h / 8.0));
        float[] G = new float[gh * gw];
        for (int gy = 0; gy < gh; gy++)
            for (int gx = 0; gx < gw; gx++) {
                int x = Math.min(w - 2, (int) Math.round(gx * (double) w / gw));
                int y = Math.min(h - 2, (int) Math.round(gy * (double) h / gh));
                int o = (y * w + x) * 4, ox = o + 4, oy = o + w * 4;
                double l1 = .299 * (img.a[o] & 0xFF) + .587 * (img.a[o + 1] & 0xFF) + .114 * (img.a[o + 2] & 0xFF);
                double lx = .299 * (img.a[ox] & 0xFF) + .587 * (img.a[ox + 1] & 0xFF) + .114 * (img.a[ox + 2] & 0xFF);
                double ly = .299 * (img.a[oy] & 0xFF) + .587 * (img.a[oy + 1] & 0xFF) + .114 * (img.a[oy + 2] & 0xFF);
                G[gy * gw + gx] = (float) (Math.abs(l1 - lx) + Math.abs(l1 - ly));
            }
        gwh[0] = gw; gwh[1] = gh;
        return G;
    }

    static CImg zoomscan(CImg img, int cap, double mult, boolean smooth) {
        int w = img.w, h = img.h;
        int[] gwh = new int[2];
        float[] G = edgeGrid(img, gwh);
        int gw = gwh[0], gh = gwh[1];
        double bestNorm = -1; int bgx = 0, bgy = 0, bsg = 0;
        for (int sOrig : new int[]{50, 80, 120, 170}) {
            int sg = Math.max(3, (int) Math.round(sOrig / (double) w * gw));
            for (int gy = 0; gy + sg <= gh; gy += 2)
                for (int gx = 0; gx + sg <= gw; gx += 2) {
                    double s = 0;
                    for (int y = gy; y < gy + sg; y++)
                        for (int x = gx; x < gx + sg; x++) s += G[y * gw + x];
                    double norm = s / (sg * (double) sg);
                    if (norm > bestNorm) { bestNorm = norm; bgx = gx; bgy = gy; bsg = sg; }
                }
        }
        double px = bgx / (double) gw * w, py = bgy / (double) gh * h, ps = bsg / (double) gw * w;
        double m = ps * 0.8;
        int x0 = Math.max(0, (int) Math.round(px - m)), y0 = Math.max(0, (int) Math.round(py - m));
        int side = Math.min(Math.min(w - x0, h - y0), (int) Math.round(ps + 2 * m));
        int S = Math.min(cap, (int) Math.round(side * mult));
        CImg c = cropC(img, x0, y0, side);
        return smooth ? resizeLanczos(c, S, S) : resizeNearest(c, S, S);
    }

    static CImg zoomauto(CImg img) { return unsharp(zoomscan(img, 1200, 5, true), 1.0); }
    static CImg zooman(CImg img) { return zoomscan(img, 1400, 6, false); }

    static CImg crplain(CImg img) {
        int w = img.w, h = img.h;
        double[] lum = new double[w * h], amp = new double[w * h];
        for (int i = 0; i < w * h; i++) {
            double r = img.a[4 * i] & 0xFF, g = img.a[4 * i + 1] & 0xFF, b = img.a[4 * i + 2] & 0xFF;
            lum[i] = (double) (float) ((r + g + b) / 3);
            amp[i] = (double) (float) (Math.max(r, Math.max(g, b)) - Math.min(r, Math.min(g, b)));
        }
        int R = Math.max(4, (int) Math.round(Math.min(w, h) / 12.0));
        double[] bl = new double[w * h];
        for (int y = 0; y < h; y++) {
            double s = 0;
            for (int x = 0; x < w; x++) {
                if (x + R < w) s += amp[y * w + x + R];
                if (x - R - 1 >= 0) s -= amp[y * w + x - R - 1];
                bl[y * w + x] = (double) (float) (s / (Math.min(w - 1, x + R) - Math.max(0, x - R - 1)));
            }
        }
        double[] tmp = new double[w * h];
        for (int x = 0; x < w; x++) {
            double s = 0;
            for (int y = 0; y < h; y++) {
                if (y + R < h) s += bl[(y + R) * w + x];
                if (y - R - 1 >= 0) s -= bl[(y - R - 1) * w + x];
                tmp[y * w + x] = (double) (float) (s / (Math.min(h - 1, y + R) - Math.max(0, y - R - 1)));
            }
        }
        CImg o = new CImg(w, h);
        for (int i = 0; i < w * h; i++) {
            double k = Math.min(6, Math.max(1, 90 / Math.max(18, tmp[i])));
            if (lum[i] < 190) k = 1.0;
            double[] v = new double[3];
            double m2 = 0;
            for (int c = 0; c < 3; c++) {
                double d = img.a[4 * i + c] & 0xFF;
                v[c] = lum[i] + (d - lum[i]) * k;
                if (v[c] > m2) m2 = v[c];
            }
            if (m2 > 255) for (int c = 0; c < 3; c++) v[c] *= 255 / m2;
            for (int c = 0; c < 3; c++) o.a[4 * i + c] = (byte) u8c(v[c]);
            o.a[4 * i + 3] = (byte) 255;
        }
        return o;
    }

    static float[] gk(double sig, int[] rr) {
        int r = Math.min(16, (int) Math.ceil(sig * 3));
        double[] kd = new double[2 * r + 1];
        double s = 0;
        for (int i = -r; i <= r; i++) {
            double v = Math.exp(-i * i / (2 * sig * sig));
            kd[i + r] = v;
            s += v;
        }
        // JS: f64 kernel normalized in f64, THEN one cast to f32
        float[] k = new float[kd.length];
        for (int i = 0; i < kd.length; i++) k[i] = (float) (kd[i] / s);
        rr[0] = r;
        return k;
    }

    static float[] cv1(float[] src, int W, int H, float[] k, int r, boolean horiz) {
        float[] out = new float[W * H * 3];
        for (int y = 0; y < H; y++)
            for (int x = 0; x < W; x++) {
                double a0 = 0, a1 = 0, a2 = 0;
                for (int i = -r; i <= r; i++) {
                    double w = k[i + r];
                    int xx = horiz ? Math.min(W - 1, Math.max(0, x + i)) : x;
                    int yy = horiz ? y : Math.min(H - 1, Math.max(0, y + i));
                    int o = (yy * W + xx) * 3;
                    a0 += (double) src[o] * w; a1 += (double) src[o + 1] * w; a2 += (double) src[o + 2] * w;
                }
                int o = (y * W + x) * 3;
                out[o] = (float) a0; out[o + 1] = (float) a1; out[o + 2] = (float) a2;
            }
        return out;
    }

    static float[] gconv(float[] src, int W, int H, double sig) {
        int[] rr = new int[1];
        float[] k = gk(sig, rr);
        return cv1(cv1(src, W, H, k, rr[0], true), W, H, k, rr[0], false);
    }

    static float[] toF(CImg img) {
        int n = img.w * img.h;
        float[] f = new float[n * 3];
        for (int i = 0; i < n; i++)
            for (int c = 0; c < 3; c++) f[i * 3 + c] = img.a[i * 4 + c] & 0xFF;
        return f;
    }

    static CImg toImg(float[] f, int W, int H) {
        CImg o = new CImg(W, H);
        for (int i = 0; i < W * H; i++) {
            for (int c = 0; c < 3; c++) {
                double v = f[i * 3 + c];
                if (v < 0) v = 0; else if (v > 255) v = 255;
                o.a[i * 4 + c] = (byte) u8c(v);
            }
            o.a[i * 4 + 3] = (byte) 255;
        }
        return o;
    }

    static CImg unsharpG(CImg img, double sig, double amt) {
        float[] f = toF(img);
        float[] bl = gconv(f, img.w, img.h, sig);
        double[] o = new double[f.length];
        for (int i = 0; i < f.length; i++) o[i] = (double) f[i] + amt * ((double) f[i] - (double) bl[i]);
        return toImgD(o, img.w, img.h);
    }

    static CImg toImgD(double[] f, int W, int H) {
        CImg o = new CImg(W, H);
        for (int i = 0; i < W * H; i++) {
            for (int c = 0; c < 3; c++) {
                double v = f[i * 3 + c];
                if (v < 0) v = 0; else if (v > 255) v = 255;
                o.a[i * 4 + c] = (byte) u8c(v);
            }
            o.a[i * 4 + 3] = (byte) 255;
        }
        return o;
    }

    static CImg gs3a2(CImg img) { return unsharpG(img, 3, 2); }
    static CImg deblkS(CImg img) { return unsharpG(img, 1.2, 1.5); }

    static CImg zoomw(CImg img) {
        int w = img.w, h = img.h;
        int s = (int) Math.round(Math.min(w, h) * 0.6);
        int x0 = (int) Math.round((w - s) / 2.0), y0 = (int) Math.round((h - s) / 2.0);
        int S = (int) Math.round(s * 2.5);
        return resizeLanczos(cropC(img, x0, y0, s), S, S);
    }

    // saliencyCrop: median-distance outlier grid -> densest component -> square crop
    static CImg saliencyCrop(CImg img, double marginFrac) {
        int W = img.w, H = img.h;
        int g = Math.max(1, Math.max(W, H) / 200);
        int gw = (int) Math.ceil(W / (double) g), gh = (int) Math.ceil(H / (double) g);
        int n = gh * gw;
        int[][] px = new int[n][3];
        for (int y = 0; y < gh; y++)
            for (int x = 0; x < gw; x++) {
                int o = ((y * g) * W + x * g) * 4;
                for (int c = 0; c < 3; c++) px[y * gw + x][c] = img.a[o + c] & 0xFF;
            }
        double[] med = new double[3];
        for (int c = 0; c < 3; c++) {
            int[] v = new int[n];
            for (int i = 0; i < n; i++) v[i] = px[i][c];
            java.util.Arrays.sort(v);
            med[c] = v[n >> 1];
        }
        boolean[] out = new boolean[n];
        for (int i = 0; i < n; i++)
            out[i] = Math.abs(px[i][0] - med[0]) + Math.abs(px[i][1] - med[1]) + Math.abs(px[i][2] - med[2]) > 90;
        boolean[] den = new boolean[n];
        for (int y = 0; y < gh; y++)
            for (int x = 0; x < gw; x++) {
                if (!out[y * gw + x]) continue;
                int cnt = 0;
                for (int dy = -1; dy <= 1; dy++)
                    for (int dx = -1; dx <= 1; dx++) {
                        int yy = y + dy, xx = x + dx;
                        if (yy >= 0 && yy < gh && xx >= 0 && xx < gw && out[yy * gw + xx]) cnt++;
                    }
                if (cnt >= 3) den[y * gw + x] = true;
            }
        int[] lab = new int[n];
        java.util.Arrays.fill(lab, -1);
        java.util.List<Integer> sizes = new java.util.ArrayList<>();
        int[] stx = new int[n], sty = new int[n];
        for (int y = 0; y < gh; y++)
            for (int x = 0; x < gw; x++) {
                if (!den[y * gw + x] || lab[y * gw + x] >= 0) continue;
                int id = sizes.size(), sz = 0, sp = 0;
                stx[sp] = x; sty[sp] = y; sp++;
                lab[y * gw + x] = id;
                while (sp > 0) {
                    sp--; int cx = stx[sp], cy = sty[sp]; sz++;
                    int[] dxs = {1, -1, 0, 0}, dys = {0, 0, 1, -1};
                    for (int d = 0; d < 4; d++) {
                        int xx = cx + dxs[d], yy = cy + dys[d];
                        if (xx >= 0 && xx < gw && yy >= 0 && yy < gh && den[yy * gw + xx] && lab[yy * gw + xx] < 0) {
                            lab[yy * gw + xx] = id;
                            stx[sp] = xx; sty[sp] = yy; sp++;
                        }
                    }
                }
                sizes.add(sz);
            }
        if (sizes.isEmpty()) return null;
        int best = 0;
        for (int i = 1; i < sizes.size(); i++) if (sizes.get(i) > sizes.get(best)) best = i;
        if (sizes.get(best) < 16) return null;
        int x0 = gw, x1 = 0, y0 = gh, y1 = 0;
        for (int y = 0; y < gh; y++)
            for (int x = 0; x < gw; x++)
                if (lab[y * gw + x] == best) {
                    if (x < x0) x0 = x; if (x > x1) x1 = x;
                    if (y < y0) y0 = y; if (y > y1) y1 = y;
                }
        int w = (x1 - x0 + 1) * g, h = (y1 - y0 + 1) * g;
        int mg = (int) Math.round(Math.max(w, h) * marginFrac);
        double cx = x0 * g + w / 2.0, cy = y0 * g + h / 2.0;
        double s = Math.max(w, h) + 2.0 * mg;
        int sx = Math.max(0, (int) Math.round(cx - s / 2)), sy = Math.max(0, (int) Math.round(cy - s / 2));
        int ex = Math.min(W, (int) Math.round(cx + s / 2)), ey = Math.min(H, (int) Math.round(cy + s / 2));
        if ((ex - sx) * (double) (ey - sy) > 0.6 * W * H) return null;
        CImg o = new CImg(ex - sx, ey - sy);
        for (int y = sy; y < ey; y++)
            System.arraycopy(img.a, (y * W + sx) * 4, o.a, (y - sy) * o.w * 4, o.w * 4);
        return o;
    }

    static float[] blurG(float[] e, int W, int H, float[] k, int r) {
        return cv1(cv1(e, W, H, k, r, true), W, H, k, r, false);
    }

    static CImg lrG(CImg img, double sig, int iters) {
        int W = img.w, H = img.h;
        float[] y = toF(img);
        int[] rr = new int[1];
        float[] k = gk(sig, rr);
        float[] est = y.clone();
        for (int it = 0; it < iters; it++) {
            float[] c = blurG(est, W, H, k, rr[0]);
            float[] ratio = new float[y.length];
            for (int i = 0; i < y.length; i++) ratio[i] = (float) (y[i] / Math.max(8, c[i]));
            float[] cr = blurG(ratio, W, H, k, rr[0]);
            for (int i = 0; i < y.length; i++) {
                double v = (double) est[i] * cr[i];
                if (v < 0) v = 0; else if (v > 255) v = 255;
                est[i] = (float) v;
            }
        }
        return toImg(est, W, H);
    }

    static CImg lrLine(CImg img, int L, double angDeg, int iters) {
        int W = img.w, H = img.h;
        float[] y = toF(img);
        double ang = angDeg * Math.PI / 180;
        double dx = Math.cos(ang), dy = Math.sin(ang);
        java.util.List<int[]> offs = new java.util.ArrayList<>();
        for (int t = (int) (-(L - 1) / 2.0); t <= (L - 1) / 2.0; t++) {
            int ox = (int) Math.round(dx * t), oy = (int) Math.round(dy * t);
            boolean dup = false;
            for (int[] p : offs) if (p[0] == ox && p[1] == oy) { dup = true; break; }
            if (!dup) offs.add(new int[]{ox, oy});
        }
        double kw = 1.0 / offs.size();
        float[] est = y.clone();
        for (int it = 0; it < iters; it++) {
            float[] c = lrConv(est, W, H, offs, kw);
            float[] ratio = new float[y.length];
            for (int i = 0; i < y.length; i++) ratio[i] = (float) (y[i] / Math.max(8, c[i]));
            float[] cr = lrConv(ratio, W, H, offs, kw);
            for (int i = 0; i < y.length; i++) {
                double v = (double) est[i] * cr[i];
                if (v < 0) v = 0; else if (v > 255) v = 255;
                est[i] = (float) v;
            }
        }
        return toImg(est, W, H);
    }

    static float[] lrConv(float[] e, int W, int H, java.util.List<int[]> offs, double kw) {
        float[] out = new float[W * H * 3];
        for (int y = 0; y < H; y++)
            for (int x = 0; x < W; x++) {
                double a0 = 0, a1 = 0, a2 = 0;
                for (int[] p : offs) {
                    int xx = Math.min(W - 1, Math.max(0, x + p[0]));
                    int yy = Math.min(H - 1, Math.max(0, y + p[1]));
                    int o = (yy * W + xx) * 3;
                    a0 += e[o]; a1 += e[o + 1]; a2 += e[o + 2];
                }
                int o = (y * W + x) * 3;
                out[o] = (float) (a0 * kw); out[o + 1] = (float) (a1 * kw); out[o + 2] = (float) (a2 * kw);
            }
        return out;
    }

    static CImg lr2(CImg img) {
        CImg c = saliencyCrop(img, .15);
        return lrG(c != null ? c : img, 2, 6);
    }

    static CImg mlA(CImg img, double ang) {
        CImg c = saliencyCrop(img, .15);
        return lrLine(c != null ? c : img, 19, ang, 8);
    }

    static CImg ml45(CImg img) { return mlA(img, 45); }
    static CImg ml0(CImg img) { return mlA(img, 0); }
    static CImg ml90(CImg img) { return mlA(img, 90); }
    static CImg ml135(CImg img) { return mlA(img, 135); }
    static CImg ml22(CImg img) { return mlA(img, 22); }
    static CImg ml68(CImg img) { return mlA(img, 68); }
    static CImg ml112(CImg img) { return mlA(img, 112); }
    static CImg ml158(CImg img) { return mlA(img, 158); }

    // estMotionAngle: min ratio of directional shift-difference at perpendicular
    static double lastRatio;

    static double estMotionAngle(CImg img) {
        int W = img.w, H = img.h;
        double[] g = new double[W * H];
        for (int i = 0; i < W * H; i++)
            g[i] = .299 * (img.a[4 * i] & 0xFF) + .587 * (img.a[4 * i + 1] & 0xFF) + .114 * (img.a[4 * i + 2] & 0xFF);
        int step = 3, dist = 3;
        double[] E = new double[180 / step];
        for (int t = 0; t < 180; t += step) {
            double aa = t * Math.PI / 180;
            double fx = Math.cos(aa) * dist, fy = Math.sin(aa) * dist;
            int ix = (int) Math.floor(fx), iy = (int) Math.floor(fy);
            double ax = fx - ix, ay = fy - iy;
            double w00 = (1 - ax) * (1 - ay), w10 = ax * (1 - ay), w01 = (1 - ax) * ay, w11 = ax * ay;
            int y0 = Math.max(0, -iy), y1 = Math.min(H - 1, H - 1 - iy);
            int x0 = Math.max(0, -ix), x1 = Math.min(W - 1, W - 1 - ix);
            int qy = y0 + iy, qx = x0 + ix;
            double s = 0;
            for (int y = 0; y < y1 - y0; y++)
                for (int x = 0; x < x1 - x0; x++) {
                    double base = g[(y0 + y) * W + x0 + x];
                    double q0 = g[(qy + y) * W + qx + x], q1 = g[(qy + y) * W + qx + 1 + x];
                    double q2 = g[(qy + 1 + y) * W + qx + x], q3 = g[(qy + 1 + y) * W + qx + 1 + x];
                    s += Math.abs(base - (q0 * w00 + q1 * w10 + q2 * w01 + q3 * w11));
                }
            int n = (y1 - y0) * (x1 - x0);
            E[t / step] = s / Math.max(1, n);
        }
        int h_ = 90 / step;
        int best = 0; double bv = 1e9;
        for (int i = 0; i < E.length; i++) {
            double r_ = E[i] / E[(i + h_) % E.length];
            if (r_ < bv) { bv = r_; best = i; }
        }
        lastRatio = bv;
        return best * step;
    }

    // exact FFT port: bit-reversal perm + cached recurrence twiddles
    static final java.util.Map<Long, FFTPlan> fftCache = new java.util.HashMap<>();

    static final class FFTPlan {
        int[] perm;
        int[] lens, halfs;
        double[][] crs, cis;
    }

    static FFTPlan fftSetup(int n, boolean inv) {
        long key = ((long) n << 1) | (inv ? 1 : 0);
        FFTPlan p = fftCache.get(key);
        if (p != null) return p;
        p = new FFTPlan();
        p.perm = new int[n];
        for (int i = 0; i < n; i++) p.perm[i] = i;
        int j = 0;
        for (int i = 1; i < n; i++) {
            int bit = n >> 1;
            while ((j & bit) != 0) { j ^= bit; bit >>= 1; }
            j ^= bit;
            if (i < j) { int t = p.perm[i]; p.perm[i] = p.perm[j]; p.perm[j] = t; }
        }
        java.util.List<double[]> crL = new java.util.ArrayList<>(), ciL = new java.util.ArrayList<>();
        java.util.List<Integer> lenL = new java.util.ArrayList<>(), halfL = new java.util.ArrayList<>();
        int len = 2;
        while (len <= n) {
            double ang = 2 * Math.PI / len * (inv ? 1 : -1);
            double wr = Math.cos(ang), wi = Math.sin(ang);
            int half = len / 2;
            double[] crs = new double[half], cis = new double[half];
            double cr = 1.0, ci = 0.0;
            for (int jj = 0; jj < half; jj++) {
                crs[jj] = cr; cis[jj] = ci;
                double ncr = cr * wr - ci * wi, nci = cr * wi + ci * wr;
                cr = ncr; ci = nci;
            }
            lenL.add(len); halfL.add(half); crL.add(crs); ciL.add(cis);
            len <<= 1;
        }
        p.lens = new int[lenL.size()]; p.halfs = new int[halfL.size()];
        p.crs = new double[crL.size()][]; p.cis = new double[ciL.size()][];
        for (int i = 0; i < lenL.size(); i++) {
            p.lens[i] = lenL.get(i); p.halfs[i] = halfL.get(i);
            p.crs[i] = crL.get(i); p.cis[i] = ciL.get(i);
        }
        fftCache.put(key, p);
        return p;
    }

    static void fft1(double[] re, double[] im, boolean inv) {
        int n = re.length;
        FFTPlan p = fftSetup(n, inv);
        double[] re2 = new double[n], im2 = new double[n];
        for (int i = 0; i < n; i++) { re2[i] = re[p.perm[i]]; im2[i] = im[p.perm[i]]; }
        System.arraycopy(re2, 0, re, 0, n);
        System.arraycopy(im2, 0, im, 0, n);
        for (int st = 0; st < p.lens.length; st++) {
            int len = p.lens[st], half = p.halfs[st];
            double[] crs = p.crs[st], cis = p.cis[st];
            for (int base = 0; base < n; base += len)
                for (int jj = 0; jj < half; jj++) {
                    int a = base + jj, b = base + half + jj;
                    double xr = re[b] * crs[jj] - im[b] * cis[jj];
                    double xi = re[b] * cis[jj] + im[b] * crs[jj];
                    re[b] = re[a] - xr; im[b] = im[a] - xi;
                    re[a] += xr; im[a] += xi;
                }
        }
        if (inv) for (int i = 0; i < n; i++) { re[i] /= n; im[i] /= n; }
    }

    static void fft2(double[] re, double[] im, int N, boolean inv) {
        double[] rr = new double[N], ri = new double[N];
        for (int y = 0; y < N; y++) {
            System.arraycopy(re, y * N, rr, 0, N);
            System.arraycopy(im, y * N, ri, 0, N);
            fft1(rr, ri, inv);
            System.arraycopy(rr, 0, re, y * N, N);
            System.arraycopy(ri, 0, im, y * N, N);
        }
        for (int x = 0; x < N; x++) {
            for (int y = 0; y < N; y++) { rr[y] = re[y * N + x]; ri[y] = im[y * N + x]; }
            fft1(rr, ri, inv);
            for (int y = 0; y < N; y++) { re[y * N + x] = rr[y]; im[y * N + x] = ri[y]; }
        }
    }

    static CImg wienerLine(CImg img, int L, double angDeg, double nsr) {
        int W = img.w, H = img.h;
        int N = 1;
        while (N < Math.max(W, H)) N <<= 1;
        double ang = angDeg * Math.PI / 180;
        double dx = Math.cos(ang), dy = Math.sin(ang);
        double[] kr = new double[N * N], ki = new double[N * N];
        double tot = 0.0;
        double t = -(L - 1) / 2.0;
        while (t <= (L - 1) / 2.0 + 1e-9) {
            double fx = dx * t, fy = dy * t;
            int x0 = (int) Math.floor(fx), y0 = (int) Math.floor(fy);
            double ax = fx - x0, ay = fy - y0;
            double[][] uw = {{0, 0, (1 - ax) * (1 - ay)}, {1, 0, ax * (1 - ay)}, {0, 1, (1 - ax) * ay}, {1, 1, ax * ay}};
            for (double[] q : uw) {
                int yy = (int) q[1], xx = (int) q[0];
                kr[(((y0 + yy) % N + N) % N) * N + (((x0 + xx) % N + N) % N)] += q[2];
                tot += q[2];
            }
            t += .25;
        }
        for (int i = 0; i < N * N; i++) kr[i] /= tot;
        fft2(kr, ki, N, false);
        CImg out = new CImg(W, H);
        for (int c = 0; c < 3; c++) {
            double[] re = new double[N * N], im = new double[N * N];
            for (int y = 0; y < N; y++) {
                int yy = Math.min(H - 1, y);
                for (int x = 0; x < N; x++)
                    re[y * N + x] = img.a[(yy * W + Math.min(W - 1, x)) * 4 + c] & 0xFF;
            }
            fft2(re, im, N, false);
            for (int i = 0; i < N * N; i++) {
                double k2 = kr[i] * kr[i] + ki[i] * ki[i] + nsr;
                double r = re[i] * kr[i] + im[i] * ki[i];
                double m = im[i] * kr[i] - re[i] * ki[i];
                re[i] = r / k2; im[i] = m / k2;
            }
            fft2(re, im, N, true);
            for (int y = 0; y < H; y++)
                for (int x = 0; x < W; x++) {
                    double v = re[y * N + x];
                    if (v < 0) v = 0; else if (v > 255) v = 255;
                    out.a[(y * W + x) * 4 + c] = (byte) u8c(v);
                }
        }
        for (int i = 0; i < W * H; i++) out.a[4 * i + 3] = (byte) 255;
        return out;
    }

    static CImg mlb(CImg img, int L, int it) {
        CImg c = saliencyCrop(img, .15);
        if (c == null) c = img;
        return lrLine(c, L, estMotionAngle(c), it);
    }

    static CImg mlw(CImg img, int L, double nsr) {
        CImg c = saliencyCrop(img, .15);
        if (c == null) c = img;
        return wienerLine(c, L, estMotionAngle(c), nsr);
    }

    static CImg mlw19(CImg img) { return mlw(img, 19, .003); }
    static CImg mlw31(CImg img) { return mlw(img, 31, .003); }
    static CImg mlw9(CImg img) { return mlw(img, 9, .003); }
    static CImg mlf19(CImg img) { return wienerLine(img, 19, estMotionAngle(img), .003); }
    static CImg mlf31(CImg img) { return wienerLine(img, 31, estMotionAngle(img), .003); }
    static CImg mlb19(CImg img) { return mlb(img, 19, 8); }
    static CImg mlb31(CImg img) { return mlb(img, 31, 8); }
    static CImg mlb9(CImg img) { return mlb(img, 9, 8); }
    static CImg mlb19b(CImg img) { return mlb(img, 19, 16); }
    static CImg mlb31b(CImg img) { return mlb(img, 31, 16); }

    // mlg: gated motion Wiener; sets calmed10 flag when the gate passes
    static int mlgKey = -1;
    static double mlgAng, mlgRt;

    static CImg mlg(CImg img, int L, ChainFlags flags) {
        CImg c = saliencyCrop(img, .15);
        if (c == null) c = img;
        int key = System.identityHashCode(img);
        double ang, rt;
        if (mlgKey == key) { ang = mlgAng; rt = mlgRt; }
        else {
            ang = estMotionAngle(c); rt = lastRatio;
            mlgKey = key; mlgAng = ang; mlgRt = rt;
        }
        if (!(rt < 0.72)) return null;
        flags.calmed10 = true;
        return wienerLine(c, L, ang, .003);
    }

    static CImg glNorm(CImg img) {
        int W = img.w, H = img.h;
        int hw = W >> 1, hh = H >> 1, K = 10;
        double[][][] ch = new double[3][hh][hw];
        for (int c = 0; c < 3; c++)
            for (int y = 0; y < hh; y++)
                for (int x = 0; x < hw; x++)
                    ch[c][y][x] = ((img.a[(2 * y * W + 2 * x) * 4 + c] & 0xFF)
                            + (img.a[(2 * y * W + 2 * x + 1) * 4 + c] & 0xFF)
                            + (img.a[((2 * y + 1) * W + 2 * x) * 4 + c] & 0xFF)
                            + (img.a[((2 * y + 1) * W + 2 * x + 1) * 4 + c] & 0xFF)) / 4.0;
        double[][][] lo = new double[3][][], hi = new double[3][][];
        for (int c = 0; c < 3; c++) {
            lo[c] = glBlur(glSep(ch[c], hw, hh, K, true), hw, hh, 7);
            hi[c] = glBlur(glSep(ch[c], hw, hh, K, false), hw, hh, 7);
        }
        CImg out = new CImg(W, H);
        for (int y = 0; y < H; y++) {
            double fy = Math.min(hh - 1.001, Math.max(0, (y - .5) / 2));
            int y0 = (int) fy; double ty = fy - y0;
            for (int x = 0; x < W; x++) {
                double fx = Math.min(hw - 1.001, Math.max(0, (x - .5) / 2));
                int x0 = (int) fx; double tx = fx - x0;
                for (int c = 0; c < 3; c++) {
                    double[][] Lc = lo[c], Hc = hi[c];
                    double l = (Lc[y0][x0] * (1 - tx) + Lc[y0][x0 + 1] * tx) * (1 - ty)
                            + (Lc[y0 + 1][x0] * (1 - tx) + Lc[y0 + 1][x0 + 1] * tx) * ty;
                    double hg = (Hc[y0][x0] * (1 - tx) + Hc[y0][x0 + 1] * tx) * (1 - ty)
                            + (Hc[y0 + 1][x0] * (1 - tx) + Hc[y0 + 1][x0 + 1] * tx) * ty;
                    double v = ((img.a[(y * W + x) * 4 + c] & 0xFF) - l) / Math.max(hg - l, 25) * 255;
                    int r = (int) Math.rint(v);
                    out.a[(y * W + x) * 4 + c] = (byte) Math.min(255, Math.max(0, r));
                }
                out.a[(y * W + x) * 4 + 3] = (byte) 255;
            }
        }
        return out;
    }

    static double[][] glSep(double[][] ac, int hw, int hh, int K, boolean isMin) {
        double[][] t = new double[hh][hw];
        for (int y = 0; y < hh; y++)
            for (int x = 0; x < hw; x++) {
                int j0 = Math.max(0, x - K), j1 = Math.min(hw - 1, x + K);
                double v = ac[y][j0];
                for (int j = j0 + 1; j <= j1; j++) v = isMin ? Math.min(v, ac[y][j]) : Math.max(v, ac[y][j]);
                t[y][x] = v;
            }
        double[][] r = new double[hh][hw];
        for (int y = 0; y < hh; y++)
            for (int x = 0; x < hw; x++) {
                int j0 = Math.max(0, y - K), j1 = Math.min(hh - 1, y + K);
                double v = t[j0][x];
                for (int j = j0 + 1; j <= j1; j++) v = isMin ? Math.min(v, t[j][x]) : Math.max(v, t[j][x]);
                r[y][x] = v;
            }
        return r;
    }

    static double[][] glBlur(double[][] ac, int hw, int hh, double sg) {
        int R = (int) Math.ceil(sg * 2);
        double[] k = new double[2 * R + 1];
        for (int i = -R; i <= R; i++) k[i + R] = Math.exp(-i * i / (2 * sg * sg));
        double[][] t = new double[hh][hw];
        for (int y = 0; y < hh; y++)
            for (int x = 0; x < hw; x++) {
                double v = 0, wt = 0;
                for (int j = -R; j <= R; j++) {
                    int xx = x + j;
                    if (xx >= 0 && xx < hw) { v += ac[y][xx] * k[j + R]; wt += k[j + R]; }
                }
                t[y][x] = (double) (float) (v / wt);
            }
        double[][] r = new double[hh][hw];
        for (int y = 0; y < hh; y++)
            for (int x = 0; x < hw; x++) {
                double v = 0, wt = 0;
                for (int j = -R; j <= R; j++) {
                    int yy = y + j;
                    if (yy >= 0 && yy < hh) { v += t[yy][x] * k[j + R]; wt += k[j + R]; }
                }
                r[y][x] = (double) (float) (v / wt);
            }
        return r;
    }

    static CImg gln(CImg img) { return glNorm(img); }

    // _glmk: block-min background, 2 smoothing passes, gamma lift
    static CImg glmk(CImg img, int blk, int sm, int gam) {
        int W = img.w, H = img.h;
        double[] mn = new double[W * H];
        for (int i = 0; i < W * H; i++)
            mn[i] = Math.min(img.a[4 * i] & 0xFF, Math.min(img.a[4 * i + 1] & 0xFF, img.a[4 * i + 2] & 0xFF));
        int gw = (int) Math.ceil(W / (double) blk), gh = (int) Math.ceil(H / (double) blk);
        double[][] g = new double[gh][gw];
        for (int y = 0; y < gh; y++) java.util.Arrays.fill(g[y], 255.0);
        for (int y = 0; y < H; y++)
            for (int x = 0; x < W; x++) {
                int k2 = (y / blk) * gw + x / blk;
                if (mn[y * W + x] < g[k2 / gw][k2 % gw]) g[k2 / gw][k2 % gw] = mn[y * W + x];
            }
        for (int pass = 0; pass < 2; pass++) {
            double[][] t = new double[gh][gw];
            for (int y = 0; y < gh; y++)
                for (int x = 0; x < gw; x++) {
                    int y0 = Math.max(0, y - sm), y1 = Math.min(gh - 1, y + sm);
                    int x0 = Math.max(0, x - sm), x1 = Math.min(gw - 1, x + sm);
                    double s2 = 0; int cnt = 0;
                    for (int yy = y0; yy <= y1; yy++)
                        for (int xx = x0; xx <= x1; xx++) { s2 += g[yy][xx]; cnt++; }
                    t[y][x] = (double) (float) (s2 / cnt);
                }
            g = t;
        }
        CImg o = new CImg(W, H);
        for (int y = 0; y < H; y++) {
            double fy = Math.min(gh - 1, Math.max(0, y / (double) blk - .5));
            int y0 = (int) Math.floor(fy);
            int y1 = Math.min(gh - 1, y0 + 1);
            double ty = fy - y0;
            for (int x = 0; x < W; x++) {
                double fx = Math.min(gw - 1, Math.max(0, x / (double) blk - .5));
                int x0 = (int) Math.floor(fx);
                int x1 = Math.min(gw - 1, x0 + 1);
                double tx = fx - x0;
                double B = (g[y0][x0] * (1 - tx) + g[y0][x1] * tx) * (1 - ty)
                        + (g[y1][x0] * (1 - tx) + g[y1][x1] * tx) * ty;
                double Bc = Math.max(0, B - gam);
                double sc = 255 / Math.max(40, 255 - Bc);
                for (int c = 0; c < 3; c++)
                    o.a[(y * W + x) * 4 + c] = (byte) u8c(((img.a[(y * W + x) * 4 + c] & 0xFF) - Bc) * sc);
                o.a[(y * W + x) * 4 + 3] = (byte) 255;
            }
        }
        return o;
    }

    static CImg gl1(CImg img) { return glmk(img, 12, 1, 0); }
    static CImg gl2(CImg img) { return glmk(img, 8, 1, 8); }
    static CImg gl3(CImg img) { return glmk(img, 16, 2, 10); }
    static CImg gl4(CImg img) { return glmk(img, 16, 2, 14); }
    static CImg gl5(CImg img) { return glmk(img, 20, 2, 10); }
    static CImg gl6(CImg img) { return glmk(img, 12, 3, 10); }
    static CImg gl7(CImg img) { return glmk(img, 8, 1, 20); }

    static final class ChainFlags { boolean calmed10, dd, pq, veil, mix; }

    // llBoost: dark-scene stretch; null gates
    static CImg llBoost(CImg img) {
        int W = img.w, H = img.h, n = W * H;
        double s = 0;
        int cnt = 0;
        for (int i = 0; i < n; i += 7) {
            s += (img.a[4 * i] & 0xFF) + (img.a[4 * i + 1] & 0xFF) + (img.a[4 * i + 2] & 0xFF);
            cnt++;
        }
        if (s / (cnt * 3.0) > 45) return null;
        int r = (int) Math.ceil(4.5);
        double[] k = new double[2 * r + 1];
        double ks = 0;
        for (int i = -r; i <= r; i++) { k[i + r] = Math.exp(-i * i / (2 * 1.5 * 1.5)); ks += k[i + r]; }
        for (int i = 0; i < k.length; i++) k[i] /= ks;
        double[] b = new double[W * H * 3];
        for (int y = 0; y < H; y++)
            for (int x = 0; x < W; x++)
                for (int i = -r; i <= r; i++) {
                    int xs = Math.min(W - 1, Math.max(0, x + i));
                    for (int c = 0; c < 3; c++)
                        b[(y * W + x) * 3 + c] += (img.a[(y * W + xs) * 4 + c] & 0xFF) * k[i + r];
                }
        for (int i = 0; i < b.length; i++) b[i] = (double) (float) b[i];
        double[] out3 = new double[W * H * 3];
        for (int y = 0; y < H; y++)
            for (int x = 0; x < W; x++)
                for (int i = -r; i <= r; i++) {
                    int ys = Math.min(H - 1, Math.max(0, y + i));
                    for (int c = 0; c < 3; c++)
                        out3[(y * W + x) * 3 + c] += b[(ys * W + x) * 3 + c] * k[i + r];
                }
        for (int i = 0; i < out3.length; i++) out3[i] = (double) (float) out3[i];
        long[] hist = new long[256];
        for (int i = 0; i < out3.length; i++) {
            int v = (int) Math.floor(out3[i] + 0.5);
            if (v < 0) v = 0; else if (v > 255) v = 255;
            hist[v]++;
        }
        double pl = n * 3 * .02;
        int lo = 0, hi = 255;
        long acc = 0;
        for (int v = 0; v < 256; v++) { acc += hist[v]; if (acc >= pl) { lo = v; break; } }
        acc = 0;
        for (int v = 255; v >= 0; v--) { acc += hist[v]; if (acc >= pl) { hi = v; break; } }
        if (hi - lo < 4) return null;
        double[] lut = new double[256];
        for (int v = 0; v < 256; v++) {
            double t = (v - lo) / (double) (hi - lo);
            t = Math.min(1, Math.max(0, t));
            lut[v] = Math.pow(t, .6) * 255;
        }
        CImg o = new CImg(W, H);
        for (int i = 0; i < n; i++) {
            for (int c = 0; c < 3; c++) {
                int ai = (int) Math.floor(out3[i * 3 + c] + 0.5);
                if (ai < 0) ai = 0; else if (ai > 255) ai = 255;
                o.a[4 * i + c] = (byte) u8c(lut[ai]);
            }
            o.a[4 * i + 3] = (byte) 255;
        }
        return o;
    }

    static CImg llb(CImg img) { return llBoost(img); }

    // ===== PrismRoi (exact port) =====
    static int[] roiBbox(CImg img) {
        int W = img.w, H = img.h;
        int g = Math.max(1, Math.max(W, H) / 200);
        int gw = (int) Math.ceil(W / (double) g), gh = (int) Math.ceil(H / (double) g);
        int N = gw * gh;
        int[][] P = new int[N][3];
        long[] h0 = new long[256], h1 = new long[256], h2 = new long[256];
        int k = 0;
        for (int y = 0; y < gh; y++)
            for (int x = 0; x < gw; x++) {
                int i = ((y * g) * W + x * g) * 4;
                P[k][0] = img.a[i] & 0xFF; P[k][1] = img.a[i + 1] & 0xFF; P[k][2] = img.a[i + 2] & 0xFF;
                h0[P[k][0]]++; h1[P[k][1]]++; h2[P[k][2]]++;
                k++;
            }
        long half = N >> 1;
        int m0 = roiMed(h0, half), m1 = roiMed(h1, half), m2 = roiMed(h2, half);
        boolean[] out = new boolean[N];
        for (int kk = 0; kk < N; kk++)
            if (Math.abs(P[kk][0] - m0) + Math.abs(P[kk][1] - m1) + Math.abs(P[kk][2] - m2) > 90)
                out[kk] = true;
        boolean[] den = new boolean[N];
        for (int y = 0; y < gh; y++)
            for (int x = 0; x < gw; x++) {
                if (!out[y * gw + x]) continue;
                int nn = 0;
                for (int dy = -1; dy <= 1; dy++) {
                    int yy = y + dy;
                    if (yy < 0 || yy >= gh) continue;
                    for (int dx = -1; dx <= 1; dx++) {
                        int xx = x + dx;
                        if (xx >= 0 && xx < gw && out[yy * gw + xx]) nn++;
                    }
                }
                if (nn >= 3) den[y * gw + x] = true;
            }
        int[] lab = new int[N];
        java.util.Arrays.fill(lab, -1);
        java.util.List<Integer> sizes = new java.util.ArrayList<>();
        int[] stk = new int[N];
        for (int y = 0; y < gh; y++)
            for (int x = 0; x < gw; x++) {
                if (!den[y * gw + x] || lab[y * gw + x] >= 0) continue;
                int id = sizes.size(), sz = 0, sp = 0;
                stk[sp++] = y * gw + x;
                lab[y * gw + x] = id;
                while (sp > 0) {
                    int p = stk[--sp];
                    int cx = p % gw, cy = p / gw;
                    sz++;
                    if (cx + 1 < gw && den[cy * gw + cx + 1] && lab[cy * gw + cx + 1] < 0) { lab[cy * gw + cx + 1] = id; stk[sp++] = p + 1; }
                    if (cx - 1 >= 0 && den[cy * gw + cx - 1] && lab[cy * gw + cx - 1] < 0) { lab[cy * gw + cx - 1] = id; stk[sp++] = p - 1; }
                    if (cy + 1 < gh && den[(cy + 1) * gw + cx] && lab[(cy + 1) * gw + cx] < 0) { lab[(cy + 1) * gw + cx] = id; stk[sp++] = p + gw; }
                    if (cy - 1 >= 0 && den[(cy - 1) * gw + cx] && lab[(cy - 1) * gw + cx] < 0) { lab[(cy - 1) * gw + cx] = id; stk[sp++] = p - gw; }
                }
                sizes.add(sz);
            }
        if (sizes.isEmpty()) return null;
        int best = 0;
        for (int i = 1; i < sizes.size(); i++) if (sizes.get(i) > sizes.get(best)) best = i;
        if (sizes.get(best) < 16) return null;
        int x0 = gw, x1 = 0, y0 = gh, y1 = 0;
        for (int y = 0; y < gh; y++)
            for (int x = 0; x < gw; x++)
                if (lab[y * gw + x] == best) {
                    if (x < x0) x0 = x; if (x > x1) x1 = x;
                    if (y < y0) y0 = y; if (y > y1) y1 = y;
                }
        int w = (x1 - x0 + 1) * g, h = (y1 - y0 + 1) * g;
        int mg = (int) Math.round(Math.max(w, h) * .25);
        double cx = x0 * g + w / 2.0, cy = y0 * g + h / 2.0;
        double sq = Math.max(w, h) + 2.0 * mg;
        int sx = Math.max(0, (int) Math.round(cx - sq / 2)), sy = Math.max(0, (int) Math.round(cy - sq / 2));
        int ex = Math.min(W, (int) Math.round(cx + sq / 2)), ey = Math.min(H, (int) Math.round(cy + sq / 2));
        if ((ex - sx) * (double) (ey - sy) > 0.4 * W * H) return null;
        return new int[]{sx, sy, ex - sx, ey - sy};
    }

    static int roiMed(long[] h, long half) {
        long s = 0;
        for (int v = 0; v < 256; v++) { s += h[v]; if (s > half) return v; }
        return 255;
    }

    static CImg cropB(CImg img, int[] b) {
        CImg o = new CImg(b[2], b[3]);
        for (int y = 0; y < b[3]; y++)
            System.arraycopy(img.a, ((b[1] + y) * img.w + b[0]) * 4, o.a, y * b[2] * 4, b[2] * 4);
        return o;
    }

    static CImg upNN(CImg img, double s) {
        int W2 = (int) Math.round(img.w * s), H2 = (int) Math.round(img.h * s);
        CImg o = new CImg(W2, H2);
        for (int y = 0; y < H2; y++) {
            int sy = Math.min(img.h - 1, (int) (y / s));
            for (int x = 0; x < W2; x++) {
                int sx = Math.min(img.w - 1, (int) (x / s));
                System.arraycopy(img.a, (sy * img.w + sx) * 4, o.a, (y * W2 + x) * 4, 4);
            }
        }
        for (int i = 0; i < W2 * H2; i++) o.a[4 * i + 3] = (byte) 255;
        return o;
    }

    // ===== front features (exact port) =====
    static java.util.List<String> frontList(CImg img) {
        int W = img.w, H = img.h;
        long[] hh = new long[256], hn = new long[1100];
        long sm = 0, gxs = 0, gys = 0, sts = 0;
        long[][] rowL = new long[3][W];
        for (int y = 0; y < H; y++) {
            long[] sRow = rowL[y % 3];
            for (int x = 0; x < W; x++) {
                int o = (y * W + x) * 4;
                int r = img.a[o] & 0xFF, g = img.a[o + 1] & 0xFF, b = img.a[o + 2] & 0xFF;
                sRow[x] = r + g + b;
                sts += Math.max(r, Math.max(g, b)) - Math.min(r, Math.min(g, b));
                sm += sRow[x];
                hh[(int) Math.rint(sRow[x] / 3.0)]++;
            }
            if (y > 0) {
                for (int x = 1; x < W; x++) gxs += Math.abs(sRow[x] - sRow[x - 1]);
                long[] prev = rowL[(y + 2) % 3];
                for (int x = 0; x < W; x++) gys += Math.abs(sRow[x] - prev[x]);
            }
            if (y > 1) {
                long[] c = rowL[(y + 2) % 3], ra = rowL[(y + 1) % 3], rb = rowL[y % 3];
                for (int x = 1; x < W - 1; x++) {
                    long l = Math.abs(4 * c[x] - c[x - 1] - c[x + 1] - ra[x] - rb[x]);
                    hn[(int) Math.min(1099, l)]++;
                }
            }
        }
        long N = (long) W * H;
        double mean = sm / (double) N / 3;
        double gx = gxs / (double) ((W - 1) * (long) H) / 3;
        double gy = gys / (double) (W * (long) (H - 1)) / 3;
        double grad = (gx + gy) / 2;
        double aniso = Math.max(gx, gy) / (Math.min(gx, gy) + 1e-6);
        long c = 0; int p98 = 255;
        for (int i = 0; i < 256; i++) { c += hh[i]; if (c >= .98 * N) { p98 = i; break; } }
        long tot = 0;
        for (int i = 0; i < 1100; i++) tot += hn[i];
        c = 0; double nz = 0;
        for (int i = 0; i < 1100; i++) { c += hn[i]; if (c >= tot / 2.0) { nz = i / 3.0; break; } }
        java.util.List<String> front = new java.util.ArrayList<>();
        if (mean < 30 && p98 < 45) {
            if (nz < 15.2) { front.add("llb"); front.add("liftdn"); }
            else { front.add("liftdn"); front.add("llb"); }
        } else if (nz > 15) {
            front.add("liftdn");
        } else if (sts / (double) N >= 44 && 228 <= p98 && p98 <= 240 && 3 <= nz && nz <= 3.6) {
            front.add("calmedon"); front.add("gs3a2"); front.add("lr2");
        } else if (grad < 1.6 && nz < 3.5) {
            if (aniso >= 1.4) { front.add("mlg19"); front.add("mlg31"); front.add("gs3a2"); }
            else { front.add("calmedon"); front.add("gs3a2"); front.add("mlg31"); }
        }
        return front;
    }

    static final String[] CHAIN0 = {"cenon", "llb", "zoom", "mlg19", "mlg31", "gl5", "gl3",
            "liftdn", "crplain", "zoomauto", "zooman", "gl6", "gl7", "gln", "calmedon",
            "gs3a2", "deblkS", "zoomw", "mlw19", "mlw31", "lr2", "veil", "ml112", "ml45",
            "ml0", "ml90", "ml135"};

    static CImg applySimple(String nm, CImg img) {
        switch (nm) {
            case "llb": return llb(img);
            case "zoom": return zoom(img);
            case "gl5": return gl5(img);
            case "gl3": return gl3(img);
            case "liftdn": return liftdn(img);
            case "crplain": return crplain(img);
            case "zoomauto": return zoomauto(img);
            case "zooman": return zooman(img);
            case "gl6": return gl6(img);
            case "gl7": return gl7(img);
            case "gln": return gln(img);
            case "gs3a2": return gs3a2(img);
            case "deblkS": return deblkS(img);
            case "zoomw": return zoomw(img);
            case "mlw19": return mlw19(img);
            case "mlw31": return mlw31(img);
            case "lr2": return lr2(img);
            case "ml112": return ml112(img);
            case "ml45": return ml45(img);
            case "ml0": return ml0(img);
            case "ml90": return ml90(img);
            case "ml135": return ml135(img);
            default: return null;
        }
    }

    // ===== orchestrator bridge =====
    static ChainFlags curFlags;

    static ReadResult workerCall(CImg im, ChainFlags flags) {
        // Only the calmed and mix variants change the worker; dd, pq and veil are
        // recorded but not used (see README).
        PRISM_CALMED = flags.calmed10;
        PRISM_DD = flags.dd;
        PRISM_PQ = flags.pq;
        PRISM_VEIL = flags.veil;
        PRISM_MIX = flags.mix;
        try {
            return fastReaderRead(new RawImage(im.w, im.h, im.a));
        } finally {
            PRISM_CALMED = false;
            PRISM_DD = false;
            PRISM_PQ = false;
            PRISM_VEIL = false;
            PRISM_MIX = false;
        }
    }

    static ReadResult roiRead(CImg img) {
        int[] b = null;
        try { b = roiBbox(img); } catch (Exception e) { }
        if (b != null) {
            try {
                boolean mix = curFlags != null && curFlags.mix;
                if (mix) { // snap bbox origin to even coordinates
                    int dx = b[0] % 2, dy = b[1] % 2;
                    b[0] -= dx; b[1] -= dy; b[2] += dx; b[3] += dy;
                }
                CImg c = cropB(img, b);
                int m = Math.max(c.w, c.h);
                if (m < 400 && !mix) c = upNN(c, Math.min(6, 400.0 / m));
                return workerCall(c, curFlags);
            } catch (RuntimeException e) {
                if (String.valueOf(e.getMessage()).contains("stopped")) throw e;
            }
        }
        return workerCall(img, curFlags);
    }

    static ReadResult asyncPrismRead(CImg img) {
        ChainFlags flags = new ChainFlags();
        RuntimeException err;
        // mix-mode first attempt (budgets not enforced).
        try {
            ChainFlags mf = new ChainFlags();
            mf.mix = true;
            curFlags = mf;
            return roiRead(img);
        } catch (RuntimeException mx) {
            if (String.valueOf(mx.getMessage()).contains("stopped")) throw mx;
        }
        try {
            curFlags = flags;
            return roiRead(img);
        } catch (RuntimeException e) {
            err = e;
        }
        mlgKey = -1;
        java.util.List<String> front;
        try { front = frontList(img); } catch (Exception e) { front = new java.util.ArrayList<>(); }
        java.util.List<String> chain = new java.util.ArrayList<>(front);
        for (String n2 : CHAIN0) if (!front.contains(n2)) chain.add(n2);
        java.util.List<String> okList = new java.util.ArrayList<>();
        for (String nm : chain) {
            CImg im2 = null;
            try {
                switch (nm) {
                    case "calmedon": flags.calmed10 = true; im2 = img; break;
                    case "cenon": flags.dd = true; flags.pq = true; im2 = img; break;
                    case "veil": flags.veil = true; flags.pq = true; im2 = img; break;
                    case "mlg19": im2 = mlg(img, 19, flags); break;
                    case "mlg31": im2 = mlg(img, 31, flags); break;
                    default: im2 = applySimple(nm, img);
                }
            } catch (Exception e) { im2 = null; }
            if (im2 == null) continue;
            if (!nm.equals("cenon") && !nm.equals("veil")) okList.add(nm);
            try {
                curFlags = flags;
                return roiRead(im2);
            } catch (RuntimeException e) {
                if (nm.equals("cenon")) { flags.dd = false; flags.pq = false; }
                if (nm.equals("veil")) { flags.veil = false; flags.pq = false; }
            }
        }
        for (String nm : okList) {
            CImg im3 = null;
            try {
                if (nm.equals("mlg19")) im3 = mlg(img, 19, flags);
                else if (nm.equals("mlg31")) im3 = mlg(img, 31, flags);
                else im3 = applySimple(nm, img);
            } catch (Exception e) { im3 = null; }
            if (im3 == null) continue;
            try {
                curFlags = flags;
                return roiRead(im3);
            } catch (RuntimeException e) { }
        }
        throw err;
    }

    // Full live-reader equivalent: chain orchestrator + ROI + worker.
    static ReadResult chainRead(int w, int h, byte[] rgba) {
        return asyncPrismRead(new CImg(w, h, rgba));
    }

    // ===== detectPQ: PQ-mode quad detector (PrismPQ retry path) =====
    static final class PQEntry { double[][] quad; int sz; boolean r0; }

    static float[] pqBox(float[] a, int w, int h, int r) {
        // JS divides each pass by the truncated window count
        float[] out = new float[w * h];
        double[][] t2 = new double[h][w];
        for (int y = 0; y < h; y++)
            for (int x = 0; x < w; x++) {
                double s = 0; int c = 0;
                for (int d = -r; d <= r; d++) {
                    int xs = x + d;
                    if (xs >= 0 && xs < w) { s += a[y * w + xs]; c++; }
                }
                t2[y][x] = (double) (float) (s / c);
            }
        for (int y = 0; y < h; y++)
            for (int x = 0; x < w; x++) {
                double s2 = 0; int c = 0;
                for (int d = -r; d <= r; d++) {
                    int ys = y + d;
                    if (ys >= 0 && ys < h) { s2 += t2[ys][x]; c++; }
                }
                out[y * w + x] = (float) (s2 / c);
            }
        return out;
    }

    static List<PQEntry> detectPQ(Frame f) {
        int sc = Math.max(1, (int) Math.round(Math.max(f.w, f.h) / 360.0));
        int w = f.w / sc, h = f.h / sc;
        int n = w * h;
        float[] S = new float[n];
        for (int y = 0; y < h; y++)
            for (int x = 0; x < w; x++) {
                int i = ((y * sc + (sc >> 1)) * f.w + x * sc + (sc >> 1)) * 3;
                S[y * w + x] = (float) Math.pow(Math.min(f.p[i], Math.min(f.p[i + 1], f.p[i + 2])), .4545);
            }
        S = pqBox(S, w, h, 2);
        long[] hist = new long[256];
        for (int i = 0; i < n; i++) {
            int v = (int) Math.rint(S[i] * 255.0);
            if (v < 0) v = 0; else if (v > 255) v = 255;
            hist[v]++;
        }
        double sum = 0;
        for (int i = 0; i < 256; i++) sum += i * hist[i];
        double wb = 0, sb = 0, bt = 0; int th0 = 128;
        for (int i = 0; i < 256; i++) {
            wb += hist[i];
            if (wb == 0) continue;
            double wf = n - wb;
            if (wf == 0) break;
            sb += i * hist[i];
            double mb = sb / wb, mf = (sum - sb) / wf;
            double v = wb * wf * (mb - mf) * (mb - mf);
            if (v > bt) { bt = v; th0 = i; }
        }
        double mg = 5.196;
        List<PQEntry> out = new ArrayList<>();
        for (int dth : new int[]{0, 14, 28, -14}) {
            int th = th0 + dth;
            float[] m = new float[n];
            for (int i = 0; i < n; i++) m[i] = S[i] * 255 > th ? 1f : 0f;
            m = pqBox(m, w, h, 2);
            for (int i = 0; i < n; i++) m[i] = m[i] > .01f ? 1f : 0f;
            m = pqBox(m, w, h, 2);
            byte[] mk = new byte[n];
            for (int i = 0; i < n; i++) mk[i] = m[i] > .99f ? (byte) 1 : 0;
            byte[] seen = new byte[n];
            int[] qu = new int[n];
            int[][] bestBd = null;
            double bestA = 0;
            for (int k = 0; k < n; k++) {
                if (mk[k] == 0 || seen[k] != 0) continue;
                int hd = 0, tl = 1;
                List<int[]> bd = new ArrayList<>();
                qu[0] = k; seen[k] = 1;
                while (hd < tl) {
                    int p = qu[hd++];
                    int x = p % w, y = p / w;
                    boolean ed = false;
                    int[] nb = {x > 0 ? p - 1 : -1, x < w - 1 ? p + 1 : -1, y > 0 ? p - w : -1, y < h - 1 ? p + w : -1};
                    for (int q2 : nb) {
                        if (q2 < 0 || mk[q2] == 0) { ed = true; continue; }
                        if (seen[q2] == 0) { seen[q2] = 1; qu[tl++] = q2; }
                    }
                    if (ed) bd.add(new int[]{x, y});
                }
                if (tl < .03 * n || tl > .9 * n) continue;
                bd.sort((p, q2) -> p[0] != q2[0] ? Integer.compare(p[0], q2[0]) : Integer.compare(p[1], q2[1]));
                List<int[]> lo = new ArrayList<>(), up = new ArrayList<>();
                for (int[] p : bd) {
                    while (lo.size() >= 2 && pqCr(lo.get(lo.size() - 2), lo.get(lo.size() - 1), p) <= 0) lo.remove(lo.size() - 1);
                    lo.add(p);
                }
                for (int i = bd.size() - 1; i >= 0; i--) {
                    int[] p = bd.get(i);
                    while (up.size() >= 2 && pqCr(up.get(up.size() - 2), up.get(up.size() - 1), p) <= 0) up.remove(up.size() - 1);
                    up.add(p);
                }
                lo.remove(lo.size() - 1); up.remove(up.size() - 1);
                List<int[]> hl = new ArrayList<>(lo);
                hl.addAll(up);
                if (hl.size() < 4) continue;
                double ar = 0;
                for (int i = 0; i < hl.size(); i++) {
                    int[] a = hl.get(i), b2 = hl.get((i + 1) % hl.size());
                    ar += a[0] * (double) b2[1] - b2[0] * (double) a[1];
                }
                ar = Math.abs(ar) / 2;
                if (ar > bestA) { bestA = ar; bestBd = hl.toArray(new int[0][]); }
            }
            if (bestBd == null) continue;
            List<int[]> po = new ArrayList<>();
            for (int[] p : bestBd) po.add(new int[]{p[0], p[1]});
            while (po.size() > 4) {
                double mn = 1e18; int at = 0;
                for (int i = 0; i < po.size(); i++) {
                    int[] a = po.get((i + po.size() - 1) % po.size());
                    int[] b2 = po.get((i + 1) % po.size());
                    int[] c = po.get(i);
                    double v = Math.abs((b2[0] - a[0]) * (double) (c[1] - a[1]) - (b2[1] - a[1]) * (double) (c[0] - a[0]));
                    if (v < mn) { mn = v; at = i; }
                }
                po.remove(at);
            }
            double sa = 0;
            for (int i = 0; i < 4; i++) {
                int[] a = po.get(i), b2 = po.get((i + 1) % 4);
                sa += a[0] * (double) b2[1] - b2[0] * (double) a[1];
            }
            if (sa < 0) java.util.Collections.reverse(po);
            double[][] pd = new double[4][];
            for (int i = 0; i < 4; i++)
                pd[i] = new double[]{(po.get(i)[0] + .5) * sc, (po.get(i)[1] + .5) * sc};
            pd = pqRefineEdges(f, pd, sc);
            for (int sz = 0; sz < 6; sz++) {
                Layout l = layout(sz);
                double PW = l.W + 2 * mg, PH = l.H + 2 * mg;
                for (int r = 0; r < 4; r++) {
                    double[][] q = new double[4][];
                    for (int i = 0; i < 4; i++) q[i] = pd[(i + r) % 4];
                    Hm hh;
                    try {
                        hh = homography(new double[][]{{0, 0}, {PW, 0}, {PW, PH}, {0, PH}}, q);
                    } catch (Exception ex) { continue; }
                    PQEntry e = new PQEntry();
                    e.quad = new double[][]{mapH(hh, mg, mg), mapH(hh, l.W + mg, mg),
                            mapH(hh, l.W + mg, l.H + mg), mapH(hh, mg, l.H + mg)};
                    e.sz = sz; e.r0 = true;
                    out.add(e);
                }
            }
        }
        return out;
    }

    static double pqCr(int[] o, int[] a, int[] b) {
        return (a[0] - o[0]) * (double) (b[1] - o[1]) - (a[1] - o[1]) * (double) (b[0] - o[0]);
    }

    static double[][] pqRefineEdges(Frame f, double[][] po, int sc) {
        double[][] ln = new double[4][]; // {mx, my, cos, sin} or null
        for (int i = 0; i < 4; i++) {
            double[] a = po[i], b = po[(i + 1) % 4];
            double dx = b[0] - a[0], dy = b[1] - a[1];
            double L = Math.hypot(dx, dy);
            double nx = dy / L, ny = -dx / L;
            List<double[]> pts = new ArrayList<>();
            for (double t = .15; t <= .851; t += .035) {
                double px = a[0] + t * dx, py = a[1] + t * dy;
                double vi = 0, vo = 0; int ci = 0, co = 0; boolean bad = false;
                for (double d = -3 * sc - 2; d <= -2 * sc; d += 1) {
                    double v = pqGx(f, px + nx * d, py + ny * d);
                    if (v < 0) { bad = true; break; }
                    vi += v; ci++;
                }
                if (!bad)
                    for (double d = 2 * sc; d <= 3 * sc + 2; d += 1) {
                        double v = pqGx(f, px + nx * d, py + ny * d);
                        if (v < 0) { bad = true; break; }
                        vo += v; co++;
                    }
                if (bad) continue;
                vi /= ci; vo /= co;
                if (vi - vo < .06) continue;
                double mid = (vi + vo) / 2;
                double prev = pqGx(f, px - nx * 5 * sc, py - ny * 5 * sc);
                double pd2 = -5 * sc;
                Double hit = null;
                if (prev >= 0) {
                    for (double d = -5 * sc + .5; d <= 5 * sc; d += .5) {
                        double v = pqGx(f, px + nx * d, py + ny * d);
                        if (v < 0) break;
                        if (prev >= mid && v < mid) {
                            hit = pd2 + (prev - mid) / (prev - v) * (d - pd2);
                            break;
                        }
                        prev = v; pd2 = d;
                    }
                }
                if (hit != null) pts.add(new double[]{px + nx * hit, py + ny * hit});
            }
            if (pts.size() < 6) { ln[i] = null; continue; }
            double[] fl = null;
            for (int it = 0; it < 3; it++) {
                double mx = 0, my = 0;
                for (double[] p : pts) { mx += p[0]; my += p[1]; }
                mx /= pts.size(); my /= pts.size();
                double sxx = 0, sxy = 0, syy = 0;
                for (double[] p : pts) {
                    double u = p[0] - mx, v = p[1] - my;
                    sxx += u * u; sxy += u * v; syy += v * v;
                }
                double tt = .5 * Math.atan2(2 * sxy, sxx - syy);
                fl = new double[]{mx, my, Math.cos(tt), Math.sin(tt)};
                final double fmx = mx, fmy = my, fcx = fl[2], fcy = fl[3];
                List<double[]> kept = new ArrayList<>();
                for (double[] p : pts)
                    if (Math.abs((p[0] - fmx) * fcy - (p[1] - fmy) * fcx) < 2) kept.add(p);
                if (kept.size() < 6 || kept.size() == pts.size()) break;
                pts = kept;
            }
            ln[i] = fl;
        }
        double[][] np = new double[4][];
        for (int i = 0; i < 4; i++) {
            double[] l1 = ln[(i + 3) % 4], l2 = ln[i];
            if (l1 == null || l2 == null) { np[i] = po[i]; continue; }
            double det = l1[2] * l2[3] - l1[3] * l2[2];
            if (Math.abs(det) < .1) { np[i] = po[i]; continue; }
            double t = ((l2[0] - l1[0]) * l2[3] - (l2[1] - l1[1]) * l2[2]) / det;
            double x = l1[0] + t * l1[2], y = l1[1] + t * l1[3];
            np[i] = Math.hypot(x - po[i][0], y - po[i][1]) < 14 * sc ? new double[]{x, y} : po[i];
        }
        return np;
    }

    static double pqGx(Frame f, double x, double y) {
        if (x < 0 || y < 0 || x > f.w - 1.001 || y > f.h - 1.001) return -1;
        int x0 = (int) x, y0 = (int) y;
        double tx = x - x0, ty = y - y0;
        int i = (y0 * f.w + x0) * 3, j = i + f.w * 3;
        double m0 = Math.min(f.p[i], Math.min(f.p[i + 1], f.p[i + 2]));
        double m1 = Math.min(f.p[i + 3], Math.min(f.p[i + 4], f.p[i + 5]));
        double m2 = Math.min(f.p[j], Math.min(f.p[j + 1], f.p[j + 2]));
        double m3 = Math.min(f.p[j + 3], Math.min(f.p[j + 4], f.p[j + 5]));
        return Math.pow(Math.max(0.0, (m0 * (1 - tx) + m1 * tx) * (1 - ty) + (m2 * (1 - tx) + m3 * tx) * ty), .4545);
    }

    // ===== PrismVeil: per-channel spatial scale+offset field re-classify =====
    static double vG(double x) { return Math.pow(Math.min(1, Math.max(0, x)), .4545); }

    static double[] vB(double x, double y, Layout l) {
        double u = 2 * x / l.W - 1, w = 2 * y / l.H - 1;
        double[] q = new double[28];
        int at = 0;
        for (int d = 0; d <= 6; d++)
            for (int k = 0; k <= d; k++) q[at++] = Math.pow(u, d - k) * Math.pow(w, k);
        return q;
    }

    static double[] vSolve(double[][] Mx, double[] y) {
        int n2 = y.length;
        for (int c = 0; c < n2; c++) {
            int p = c;
            for (int k = c + 1; k < n2; k++)
                if (Math.abs(Mx[k][c]) > Math.abs(Mx[p][c])) p = k;
            double[] tm = Mx[c]; Mx[c] = Mx[p]; Mx[p] = tm;
            double ty = y[c]; y[c] = y[p]; y[p] = ty;
            double dv = Mx[c][c] != 0 ? Mx[c][c] : 1e-12;
            for (int k = c + 1; k < n2; k++) {
                double f = Mx[k][c] / dv;
                if (f != 0) {
                    for (int j = c; j < n2; j++) Mx[k][j] -= f * Mx[c][j];
                    y[k] -= f * y[c];
                }
            }
        }
        double[] z = new double[n2];
        for (int c = n2 - 1; c >= 0; c--) {
            double sm = y[c];
            for (int j = c + 1; j < n2; j++) sm -= Mx[c][j] * z[j];
            z[c] = sm / (Mx[c][c] != 0 ? Mx[c][c] : 1e-12);
        }
        return z;
    }

    static double[][] vFit(List<double[][]> pts, double[][] vP, int ch) {
        // pts entries: {b[28], o[3], s, w}
        int vN = 28, vM = 56;
        double[][] Mx = new double[vM][vM];
        double[] y = new double[vM];
        for (double[][] p : pts) {
            double[] b = p[0], o = p[1];
            double w = p[3][0];
            if (!(w > 0)) continue;
            double pc = vP[(int) p[2][0]][ch];
            double[] f = new double[vM];
            for (int k = 0; k < vN; k++) { f[k] = b[k] * pc; f[vN + k] = b[k]; }
            for (int k = 0; k < vM; k++) {
                double fk = w * f[k];
                if (fk == 0) continue;
                for (int j = 0; j <= k; j++) Mx[k][j] += fk * f[j];
                y[k] += fk * o[ch];
            }
        }
        for (int k = 0; k < vM; k++) {
            for (int j = k + 1; j < vM; j++) Mx[k][j] = Mx[j][k];
            Mx[k][k] += 1e-6;
        }
        return new double[][]{vSolve(Mx, y)};
    }

    static double[] vDist(double[][] cf, double[] b, double[] o, double[][] vP) {
        int vN = 28;
        double[] out = new double[8];
        for (int s = 0; s < 8; s++) {
            double d = 0;
            for (int c = 0; c < 3; c++) {
                double av = 0, bv = 0;
                for (int k = 0; k < vN; k++) {
                    av += cf[c][k] * b[k];
                    bv += cf[c][vN + k] * b[k];
                }
                double df = vP[s][c] * av + bv - o[c];
                d += df * df;
            }
            out[s] = Math.sqrt(d);
        }
        return out;
    }

    static void veil(Frame f, Hm h, Layout l, double[] white, List<MeshPt> mesh,
                     float[] stream, List<double[]> points) {
        double[][] vP = new double[8][3];
        for (int s = 0; s < 8; s++)
            for (int c = 0; c < 3; c++) vP[s][c] = vG(PAL[s][c]);
        List<double[][]> vA = new ArrayList<>();
        for (Cell t : l.known) {
            int sym = knownSymbol(t, 0);
            if (!(sym >= 0 && sym < 8)) continue;
            double[] smp = sample(f, h, t, white, mesh, false);
            vA.add(new double[][]{vB(t.x, t.y, l), {vG(smp[0]), vG(smp[1]), vG(smp[2])}, {sym}, {1}});
        }
        List<double[]> vXb = new ArrayList<>();
        List<double[]> vXo = new ArrayList<>();
        for (Cell t : l.data) {
            double[] smp = sample(f, h, t, white, mesh, false);
            vXb.add(vB(t.x, t.y, l));
            vXo.add(new double[]{vG(smp[0]), vG(smp[1]), vG(smp[2])});
        }
        if (vA.size() < 40) return;
        int vNn = vXb.size();
        double[][] cf = new double[3][];
        for (int c = 0; c < 3; c++) cf[c] = vFit(vA, vP, c)[0];
        double[][] vDs = new double[vNn][];
        int[] vPr = new int[vNn];
        double[] vMg = new double[vNn];
        for (int it = 0; it < 4; it++) { // initial classify + 3 refits
            for (int k = 0; k < vNn; k++) {
                double[] d = vDist(cf, vXb.get(k), vXo.get(k), vP);
                vDs[k] = d;
                int b0 = 0, b1 = -1;
                for (int s = 1; s < 8; s++) {
                    if (d[s] < d[b0]) { b1 = b0; b0 = s; }
                    else if (b1 < 0 || d[s] < d[b1]) b1 = s;
                }
                vPr[k] = b0;
                vMg[k] = d[b1] - d[b0];
            }
            if (it == 3) break;
            List<double[][]> pts = new ArrayList<>(vA);
            for (int k = 0; k < vNn; k++)
                pts.add(new double[][]{vXb.get(k), vXo.get(k), {vPr[k]}, {Math.min(1, vMg[k] / .078)}});
            for (int c = 0; c < 3; c++) cf[c] = vFit(pts, vP, c)[0];
        }
        double[] vBest = new double[vNn];
        for (int k = 0; k < vNn; k++) vBest[k] = vDs[k][vPr[k]];
        java.util.Arrays.sort(vBest);
        double vSg = Math.max(.015, 1.3 * vBest[vBest.length >> 1] / 1.54);
        for (int k = 0; k < vNn; k++) {
            double[] d = vDs[k];
            double mn = Double.POSITIVE_INFINITY;
            for (double z : d) mn = Math.min(mn, z);
            double[] pp = new double[8];
            for (int s = 0; s < 8; s++) pp[s] = Math.exp(-(d[s] * d[s] - mn * mn) / (2 * vSg * vSg));
            double conf = Double.POSITIVE_INFINITY;
            for (int b = 0; b < 3; b++) {
                double n0 = 1e-9, n1 = 1e-9;
                for (int s = 0; s < 8; s++) {
                    if (((s ^ (s >> 1)) >> (2 - b)) != 0 && (((s ^ (s >> 1)) >> (2 - b)) & 1) == 1) n1 += pp[s];
                    else n0 += pp[s];
                }
                double v = Math.max(-12, Math.min(12, Math.log(n0 / n1)));
                stream[k * 3 + b] = (float) v;
                conf = Math.min(conf, Math.abs((float) v));
            }
            points.get(k)[2] = conf / 12;
        }
    }

    // ===== PrismDD: per-symbol 3D Gaussian mixture re-score of zero-LLR cells =====
    static double[][] ddI3(double[] m) {
        double A1 = m[4] * m[8] - m[5] * m[7], B1 = -(m[3] * m[8] - m[5] * m[6]), C1 = m[3] * m[7] - m[4] * m[6];
        double dt = m[0] * A1 + m[1] * B1 + m[2] * C1;
        return new double[][]{{dt}, {A1 / dt, -(m[1] * m[8] - m[2] * m[7]) / dt, (m[1] * m[5] - m[2] * m[4]) / dt,
                B1 / dt, (m[0] * m[8] - m[2] * m[6]) / dt, -(m[0] * m[5] - m[2] * m[3]) / dt,
                C1 / dt, -(m[0] * m[7] - m[1] * m[6]) / dt, (m[0] * m[4] - m[1] * m[3]) / dt}};
    }

    static double[][] ddEst(List<double[]> P, double[] W) {
        double sw = 0;
        double[] m = new double[3];
        for (int j = 0; j < P.size(); j++) {
            sw += W[j];
            for (int k = 0; k < 3; k++) m[k] += W[j] * P.get(j)[k];
        }
        for (int k = 0; k < 3; k++) m[k] /= sw;
        double[] cm = new double[9];
        for (int j = 0; j < P.size(); j++) {
            double[] u = P.get(j);
            for (int x = 0; x < 3; x++)
                for (int y = 0; y < 3; y++) cm[x * 3 + y] += W[j] * (u[x] - m[x]) * (u[y] - m[y]);
        }
        for (int k = 0; k < 9; k++) cm[k] = cm[k] / sw + (k % 4 == 0 ? 3e-4 : 0);
        double[][] r = ddI3(cm);
        return new double[][]{m, r[1], r[0]}; // {mean, inv, {det}}
    }

    static double[] ddPO(double[] u, double[][][] M) {
        double[] ll = new double[8];
        for (int s = 0; s < 8; s++) {
            double[] m = M[s][0], v = M[s][1];
            double d0 = u[0] - m[0], d1 = u[1] - m[1], d2 = u[2] - m[2];
            ll[s] = -.5 * (d0 * (v[0] * d0 + v[1] * d1 + v[2] * d2)
                    + d1 * (v[3] * d0 + v[4] * d1 + v[5] * d2)
                    + d2 * (v[6] * d0 + v[7] * d1 + v[8] * d2))
                    - .5 * Math.log(Math.max(1e-12, M[s][2][0]));
        }
        double mx = Double.NEGATIVE_INFINITY;
        for (double x : ll) mx = Math.max(mx, x);
        double sm = 0;
        double[] pp = new double[8];
        for (int s = 0; s < 8; s++) { pp[s] = Math.exp(ll[s] - mx); sm += pp[s]; }
        for (int s = 0; s < 8; s++) pp[s] /= sm;
        return pp;
    }

    static void ddRescore(Frame f, Hm h, Layout l, double[] white, List<MeshPt> mesh,
                          CalResult cal, float[] stream, List<double[]> points) {
        List<double[]>[] K = new List[8];
        for (int s = 0; s < 8; s++) K[s] = new ArrayList<>();
        for (Ref q : cal.refs) {
            int s = knownSymbol(q.c, 0);
            if (!(s >= 0 && s <= 7)) continue;
            K[s].add(new double[]{vG(q.o[0]), vG(q.o[1]), vG(q.o[2])});
        }
        boolean ok = true;
        for (int s = 0; s < 8; s++) if (K[s].size() < 6) ok = false;
        if (!ok || !Double.isFinite(K[0].get(0)[0])) return;
        double[][][] M = new double[8][][];
        for (int s = 0; s < 8; s++) {
            double[] w1 = new double[K[s].size()];
            java.util.Arrays.fill(w1, 1);
            M[s] = ddEst(K[s], w1);
        }
        List<double[]> DU = new ArrayList<>();
        List<Integer> DK = new ArrayList<>();
        int ddf = 0;
        for (int ddk = 0; ddk < l.data.length; ddk++) {
            if (!(stream[ddf] == 0 && stream[ddf + 1] == 0 && stream[ddf + 2] == 0)) {
                double[] smp = sample(f, h, l.data[ddk], white, mesh, false);
                DU.add(new double[]{vG(smp[0]), vG(smp[1]), vG(smp[2])});
                DK.add(ddk);
            }
            ddf += 3;
        }
        for (int it = 0; it < 3; it++) {
            double[][] PS = new double[DU.size()][];
            for (int j = 0; j < DU.size(); j++) PS[j] = ddPO(DU.get(j), M);
            for (int s = 0; s < 8; s++) {
                List<double[]> P = new ArrayList<>(DU);
                P.addAll(K[s]);
                double[] w2 = new double[P.size()];
                for (int j = 0; j < DU.size(); j++) w2[j] = PS[j][s] + 1e-9;
                for (int j = DU.size(); j < P.size(); j++) w2[j] = 1;
                M[s] = ddEst(P, w2);
            }
        }
        for (int j = 0; j < DU.size(); j++) {
            double[] pp = ddPO(DU.get(j), M);
            int f2 = DK.get(j) * 3;
            double conf = Double.POSITIVE_INFINITY;
            for (int b = 0; b < 3; b++) {
                double n0 = 1e-6, n1 = 1e-6;
                for (int s = 0; s < 8; s++) {
                    if ((((s ^ (s >> 1)) >> (2 - b)) & 1) == 1) n1 += pp[s];
                    else n0 += pp[s];
                }
                double v = Math.max(-12, Math.min(12, Math.log(n0 / n1)));
                stream[f2 + b] = (float) v;
                conf = Math.min(conf, Math.abs((float) v));
            }
            points.get(DK.get(j))[2] = conf / 12;
        }
    }

    // ===== palette-constrained cell mixing (PrismMixMode) =====

    static final int[][] PAL_RGB = {
        {0x1B, 0x1B, 0x1B}, {0x2E, 0x5B, 0xFF}, {0x00, 0xB8, 0xD9}, {0x2D, 0xB3, 0x5A},
        {0xF5, 0xC5, 0x18}, {0xF7, 0x7F, 0x00}, {0xD7, 0x26, 0x3D}, {0xB5, 0x17, 0x9E},
        {0xFF, 0xFF, 0xFF}};
    static final double[][] MIX_PAL = new double[9][3];
    static final double[] MIX_PAL_LUM = new double[9];
    static {
        for (int s = 0; s < 9; s++) {
            int r = PAL_RGB[s][0], g = PAL_RGB[s][1], b = PAL_RGB[s][2];
            MIX_PAL[s][0] = .299 * r + .587 * g + .114 * b;
            MIX_PAL[s][1] = 128 - .168736 * r - .331264 * g + .5 * b;
            MIX_PAL[s][2] = 128 + .5 * r - .418688 * g - .081312 * b;
            MIX_PAL_LUM[s] = MIX_PAL[s][0];
        }
    }

    static double[] mixCand6(double[] base, double[] p) {
        double[] h = base.clone();
        h[2] += p[0]; h[5] += p[1]; h[0] *= 1 + p[2]; h[4] *= 1 + p[3]; h[1] += p[4]; h[3] += p[5];
        return h;
    }

    static double[] mapHArr(double[] h, double x, double y) {
        double z = h[6] * x + h[7] * y + 1;
        return new double[]{(h[0] * x + h[1] * y + h[2]) / z, (h[3] * x + h[4] * y + h[5]) / z};
    }

    static double mixLum(byte[] d, int W, int Ht, double x, double y) {
        int xx = (int) Math.floor(x), yy = (int) Math.floor(y);
        double fx = x - xx, fy = y - yy;
        if (xx < 0 || yy < 0 || xx >= W - 1 || yy >= Ht - 1) return 255;
        double val = 0;
        for (int dy = 0; dy < 2; dy++)
            for (int dx = 0; dx < 2; dx++) {
                int q = ((yy + dy) * W + xx + dx) * 4;
                val += (.299 * (d[q] & 0xFF) + .587 * (d[q + 1] & 0xFF) + .114 * (d[q + 2] & 0xFF))
                        * (dx != 0 ? fx : 1 - fx) * (dy != 0 ? fy : 1 - fy);
            }
        return val;
    }

    static double mixFitLoss(double[] base, double[] p, List<Cell> known, byte[] d, int W, int Ht) {
        double[] h = mixCand6(base, p);
        double total = 0;
        for (Cell c : known)
            for (double[] off : OFF) {
                double[] q = mapHArr(h, c.x + off[0], c.y + off[1]);
                double err = mixLum(d, W, Ht, q[0], q[1]) - MIX_PAL_LUM[c.symbol];
                total += Math.min(2500, err * err);
            }
        return total;
    }

    static Hm mixFit(Frame A, Hm H, Layout l) {
        byte[] d = A.rgba;
        int W = A.w, Ht = A.h;
        double[] base = H.v.clone();
        List<Cell> known = new ArrayList<>();
        for (Cell c : l.known) if (c.role == ROLE_RING || c.role == ROLE_PILOT) known.add(c);
        double[] p = new double[6];
        double[] sc = {1, 1, 1 / l.W, 1 / l.H, 1 / l.H, 1 / l.W};
        double best = mixFitLoss(base, p, known, d, W, Ht);
        for (double step : new double[]{.8, .4, .2, .1, .05})
            for (int it = 0; it < 4; it++) {
                boolean changed = false;
                for (int k = 0; k < 6; k++) {
                    double bk = p[k];
                    for (int sign : new int[]{-1, 1}) {
                        double[] q = p.clone();
                        q[k] += sign * step * sc[k];
                        double ls = mixFitLoss(base, q, known, d, W, Ht);
                        if (ls < best) { best = ls; bk = q[k]; changed = true; }
                    }
                    p[k] = bk;
                }
                if (!changed) break;
            }
        double[] hv = mixCand6(base, p);
        Hm out = new Hm();
        System.arraycopy(hv, 0, out.v, 0, 8);
        return out;
    }

    static DecodeResult mixRecover(Frame A, Hm hm, Layout l) {
        RawImage image = new RawImage(A.w, A.h, A.rgba);
        double[] h = hm.v;
        double pitch = Math.hypot(h[0], h[3]) * Math.sqrt(3);
        if (pitch < 1 || pitch > 4.5) return null;
        int W = image.width, H = image.height, N = l.cells.length;
        byte[] d = image.data;
        double SQ3 = Math.sqrt(3);
        double[][] pts = new double[N][];
        for (int i = 0; i < N; i++) pts[i] = mapH(hm, l.cells[i].x, l.cells[i].y);
        double mnx = Double.MAX_VALUE, mny = Double.MAX_VALUE, mxx = -Double.MAX_VALUE, mxy = -Double.MAX_VALUE;
        for (double[] p : pts) {
            mnx = Math.min(mnx, p[0]); mny = Math.min(mny, p[1]);
            mxx = Math.max(mxx, p[0]); mxy = Math.max(mxy, p[1]);
        }
        int x0 = Math.max(0, (int) Math.floor(mnx - 6)), y0 = Math.max(0, (int) Math.floor(mny - 6));
        int x1 = Math.min(W, (int) Math.ceil(mxx + 8)), y1 = Math.min(H, (int) Math.ceil(mxy + 8));
        x0 -= x0 % 2; y0 -= y0 % 2; x1 -= x1 % 2; y1 -= y1 % 2;
        int w = x1 - x0, ht = y1 - y0, M = w * ht;
        if (M <= 0 || M > 50000) return null;
        double a = h[0], b = h[1], c = h[2], dd = h[3], ee = h[4], f = h[5], g = h[6], hh = h[7];
        double[] inv = {ee - f * hh, c * hh - b, b * f - c * ee,
                f * g - dd, a - c * g, c * dd - a * f,
                dd * hh - ee * g, b * dd - a * hh, a * ee - b * dd};
        List<java.util.LinkedHashMap<Integer, Double>> rows = new ArrayList<>(M);
        double[][] obs = new double[3][M];
        for (int y = 0; y < ht; y++) {
            for (int x = 0; x < w; x++) {
                int ix = x + x0, iy = y + y0, k = y * w + x, q = (iy * W + ix) * 4;
                int r = d[q] & 0xFF, gg = d[q + 1] & 0xFF, bb = d[q + 2] & 0xFF;
                obs[0][k] = .299 * r + .587 * gg + .114 * bb;
                obs[1][k] = 128 - .168736 * r - .331264 * gg + .5 * bb;
                obs[2][k] = 128 + .5 * r - .418688 * gg - .081312 * bb;
                double z = inv[6] * ix + inv[7] * iy + inv[8];
                double u = (inv[0] * ix + inv[1] * iy + inv[2]) / z;
                double v = (inv[3] * ix + inv[4] * iy + inv[5]) / z;
                double tx = (u + 3 * SQ3) * 10, ty = (v + 3 * SQ3) * 10;
                int ux = (int) Math.floor(tx), vy = (int) Math.floor(ty);
                double fx = tx - ux, fy = ty - vy;
                java.util.LinkedHashMap<Integer, Double> row = new java.util.LinkedHashMap<>();
                double[][] wts = {{0, 0, (1 - fx) * (1 - fy)}, {1, 0, fx * (1 - fy)}, {0, 1, (1 - fx) * fy}, {1, 1, fx * fy}};
                for (double[] D : wts) {
                    int dx = (int) D[0], dy = (int) D[1];
                    double wt = D[2];
                    for (int sy = 0; sy < 4; sy++)
                        for (int sx = 0; sx < 4; sx++) {
                            double uu = (ux + dx + (sx + .5) / 4) / 10 - 3 * SQ3;
                            double vv = (vy + dy + (sy + .5) / 4) / 10 - 3 * SQ3;
                            int jr = jsround((vv - 1) / 1.5);
                            int n = N;
                            for (int j = jr - 1; j <= jr + 1; j++) {
                                int ii = jsround(uu / SQ3 - .5 - .5 * (j & 1));
                                if (ii < 0 || ii >= l.C || j < 0 || j >= l.R) continue;
                                double hx = Math.abs(uu - SQ3 * (ii + .5 + .5 * (j & 1)));
                                double hy = Math.abs(vv - 1 - 1.5 * j);
                                if (hx <= 1.03 * SQ3 / 2 && hy <= 1.03 - hx / SQ3)
                                    n = Math.max(n == N ? -1 : n, j * l.C + ii);
                            }
                            row.merge(n, wt / 16, Double::sum);
                        }
                }
                rows.add(row);
            }
        }
        List<java.util.LinkedHashMap<Integer, Double>> chrom = new ArrayList<>(M);
        int hw = w >> 1, ht2 = ht >> 1;
        for (int y = 0; y < ht; y++)
            for (int x = 0; x < w; x++) {
                java.util.LinkedHashMap<Integer, Double> row = new java.util.LinkedHashMap<>();
                int ky0 = y >> 1, ky1 = Math.max(0, Math.min(ht2 - 1, ky0 + (y % 2 != 0 ? 1 : -1)));
                int kx0 = x >> 1, kx1 = Math.max(0, Math.min(hw - 1, kx0 + (x % 2 != 0 ? 1 : -1)));
                int[][] ks = {{ky0, kx0}, {ky0, kx1}, {ky1, kx0}, {ky1, kx1}};
                double[][] kw = {{.75}, {.25}};
                for (int yi = 0; yi < 2; yi++) {
                    int ky = yi == 0 ? ky0 : ky1;
                    double wy = yi == 0 ? .75 : .25;
                    for (int xi = 0; xi < 2; xi++) {
                        int kx = xi == 0 ? kx0 : kx1;
                        double wx = xi == 0 ? .75 : .25;
                        for (int oy = 0; oy < 2; oy++)
                            for (int ox = 0; ox < 2; ox++)
                                for (var e : rows.get((ky * 2 + oy) * w + kx * 2 + ox).entrySet())
                                    row.merge(e.getKey(), e.getValue() * wy * wx * .25, Double::sum);
                    }
                }
                chrom.add(row);
            }
        boolean[] known = new boolean[N + 1];
        for (int i = 0; i < N; i++)
            known[i] = l.cells[i].role == ROLE_RING || l.cells[i].role == ROLE_PILOT || l.cells[i].role == ROLE_GAP;
        known[N] = true;
        int[] symbols = new int[N + 1];
        for (int i = 0; i < N; i++) symbols[i] = known[l.cells[i].index] ? l.cells[i].symbol : 0;
        symbols[N] = 8;
        List<Integer> unknown = new ArrayList<>();
        for (int k = 0; k < N; k++) if (!known[k]) unknown.add(k);
        double[][] X = new double[N + 1][];
        for (int k = 0; k <= N; k++) X[k] = MIX_PAL[symbols[k]].clone();
        @SuppressWarnings("unchecked")
        List<java.util.LinkedHashMap<Integer, Double>>[] mats = new List[]{rows, chrom, chrom};
        double[][] res = new double[3][];
        List<List<List<int[]>>> linksAll = new ArrayList<>();
        List<List<List<Double>>> linksW = new ArrayList<>();
        for (int ch = 0; ch < 3; ch++) {
            List<java.util.LinkedHashMap<Integer, Double>> mat = mats[ch];
            List<List<int[]>> colR = new ArrayList<>(N + 1);
            List<List<Double>> colW = new ArrayList<>(N + 1);
            for (int i = 0; i <= N; i++) { colR.add(new ArrayList<>()); colW.add(new ArrayList<>()); }
            double[] rhs = obs[ch].clone();
            for (int r = 0; r < M; r++)
                for (var e : mat.get(r).entrySet()) {
                    int n = e.getKey(); double wt = e.getValue();
                    colR.get(n).add(new int[]{r});
                    colW.get(n).add(wt);
                    if (known[n]) rhs[r] -= wt * X[n][ch];
                }
            double[] rr = new double[N + 1];
            for (int n : unknown) {
                List<int[]> cr = colR.get(n); List<Double> cw = colW.get(n);
                for (int i = 0; i < cr.size(); i++) rr[n] += cw.get(i) * rhs[cr.get(i)[0]];
            }
            double[] p = rr.clone(), sol = new double[N + 1];
            double rs = 0;
            for (int n : unknown) rs += rr[n] * rr[n];
            for (int it = 0; it < 150 && rs > 1e-8; it++) {
                // ap = mul(p)
                double[] ap = new double[N + 1];
                for (int r = 0; r < M; r++) {
                    double v = 0;
                    for (var e : mat.get(r).entrySet())
                        if (!known[e.getKey()]) v += e.getValue() * p[e.getKey()];
                    for (var e : mat.get(r).entrySet())
                        if (!known[e.getKey()]) ap[e.getKey()] += e.getValue() * v;
                }
                for (int n : unknown) ap[n] += .0625 * p[n];
                double den = 0;
                for (int n : unknown) den += p[n] * ap[n];
                if (den <= 0) break;
                double alpha = rs / den;
                for (int n : unknown) { sol[n] += alpha * p[n]; rr[n] -= alpha * ap[n]; }
                double ns = 0;
                for (int n : unknown) ns += rr[n] * rr[n];
                double beta = ns / rs;
                for (int n : unknown) p[n] = rr[n] + beta * p[n];
                rs = ns;
            }
            for (int n : unknown) X[n][ch] = sol[n];
            linksAll.add(colR);
            linksW.add(colW);
        }
        for (int n : unknown) {
            int bs = 0; double bc = Double.POSITIVE_INFINITY;
            for (int sy = 0; sy < 9; sy++) {
                if (l.cells[n].role == ROLE_DATA && sy == 8) continue;
                if (l.cells[n].role == ROLE_HEADER && sy > 0 && sy < 8) continue;
                double cost = 0;
                for (int ch = 0; ch < 3; ch++)
                    cost += (ch == 0 ? 8 : 1) * (X[n][ch] - MIX_PAL[sy][ch]) * (X[n][ch] - MIX_PAL[sy][ch]);
                if (cost < bc) { bc = cost; bs = sy; }
            }
            symbols[n] = bs; X[n] = MIX_PAL[bs].clone();
        }
        for (int ch = 0; ch < 3; ch++) {
            List<java.util.LinkedHashMap<Integer, Double>> mat = mats[ch];
            double[] r_ = new double[M];
            for (int r = 0; r < M; r++) {
                double acc = 0;
                for (var e : mat.get(r).entrySet()) acc += e.getValue() * X[e.getKey()][ch];
                r_[r] = obs[ch][r] - acc;
            }
            res[ch] = r_;
        }
        // costs(n): per-cell symbol costs from residuals
        class Costs {
            double[] of(int n) {
                double[] out = new double[9];
                for (int ch = 0; ch < 3; ch++) {
                    List<int[]> cr = linksAll.get(ch).get(n); List<Double> cw = linksW.get(ch).get(n);
                    double sq = 0, rv = 0;
                    for (int i = 0; i < cr.size(); i++) {
                        double wt = cw.get(i);
                        sq += wt * wt; rv += wt * res[ch][cr.get(i)[0]];
                    }
                    for (int sy = 0; sy < 9; sy++) {
                        double delta = MIX_PAL[sy][ch] - X[n][ch];
                        out[sy] += (ch == 0 ? 8 : 1) * (sq * delta * delta - 2 * rv * delta);
                    }
                }
                if (l.cells[n].role == ROLE_DATA) out[8] = 1e20;
                else if (l.cells[n].role == ROLE_HEADER)
                    for (int sy = 1; sy < 8; sy++) out[sy] = 1e20;
                return out;
            }
        }
        Costs costs = new Costs();
        for (int it = 0; it < 12; it++) {
            int changed = 0;
            for (int n : unknown) {
                double[] cs = costs.of(n);
                int bs = 0;
                for (int i = 1; i < 9; i++) if (cs[i] < cs[bs]) bs = i;
                if (bs == symbols[n]) continue;
                changed++;
                for (int ch = 0; ch < 3; ch++) {
                    double delta = MIX_PAL[bs][ch] - X[n][ch];
                    List<int[]> cr = linksAll.get(ch).get(n); List<Double> cw = linksW.get(ch).get(n);
                    for (int i = 0; i < cr.size(); i++) res[ch][cr.get(i)[0]] -= cw.get(i) * delta;
                }
                symbols[n] = bs; X[n] = MIX_PAL[bs].clone();
            }
            if (changed == 0) break;
        }
        MIX_SYMBOLS = symbols;
        double[][] csAll = new double[N][];
        for (int n = 0; n < N; n++) if (!known[n]) csAll[n] = costs.of(n);
        float[] hb = new float[24];
        for (Cell cl : l.headers) {
            int idx = cl.header % 24;
            hb[idx] = (float) (hb[idx] + (csAll[cl.index][0] - csAll[cl.index][8]));
        }
        Header header;
        try {
            header = parseHeader(hb);
        } catch (Exception ex) {
            return null;
        }
        if (header.size != l.size || header.mode != 0) return null;
        for (int temp : new int[]{80, 300, 1200}) {
            float[] stream = new float[l.data.length * 3];
            int at = 0;
            for (Cell cl : l.data) {
                double[] dd2 = csAll[cl.index];
                double mn = Double.MAX_VALUE;
                for (double x : dd2) mn = Math.min(mn, x);
                double[] pp = new double[9];
                for (int i = 0; i < 9; i++) pp[i] = Math.exp(-(dd2[i] - mn) / temp);
                for (int b3 = 0; b3 < 3; b3++) {
                    double n0 = 1e-12, n1 = 1e-12;
                    for (int sy = 0; sy < 8; sy++) {
                        if ((((sy ^ (sy >> 1)) >> (2 - b3)) & 1) != 0) n1 += pp[sy];
                        else n0 += pp[sy];
                    }
                    stream[at++] = (float) Math.max(-12, Math.min(12, Math.log(n0 / n1)));
                }
            }
            try {
                DecodeResult dec = decodeStream(header, stream);
                dec.variant = "palette mixing";
                return dec;
            } catch (Exception ex) { }
        }
        return null;
    }

    static ReadResult mixDirect(RawImage image) {
        int W = image.width, H = image.height;
        byte[] d = image.data;
        if (W * H > 800000) return null;
        byte[] seen = new byte[W * H];
        List<int[]> best = new ArrayList<>(); // x0,y0,w,h,n
        for (int k = 0; k < W * H; k++) {
            if (seen[k] != 0 || Math.min(d[k * 4] & 0xFF, Math.min(d[k * 4 + 1] & 0xFF, d[k * 4 + 2] & 0xFF)) < 232)
                continue;
            int[] q = new int[W * H];
            int qs = 0, qe = 0;
            q[qe++] = k; seen[k] = 1;
            int x0 = W, y0 = H, x1 = 0, y1 = 0;
            while (qs < qe) {
                int p = q[qs++];
                int x = p % W, y = p / W;
                x0 = Math.min(x0, x); x1 = Math.max(x1, x);
                y0 = Math.min(y0, y); y1 = Math.max(y1, y);
                for (int n : new int[]{p - 1, p + 1, p - W, p + W}) {
                    if (n < 0 || n >= W * H || seen[n] != 0 || Math.abs(n % W - x) > 1) continue;
                    seen[n] = 1;
                    if (Math.min(d[n * 4] & 0xFF, Math.min(d[n * 4 + 1] & 0xFF, d[n * 4 + 2] & 0xFF)) >= 232)
                        q[qe++] = n;
                }
            }
            int w = x1 - x0 + 1, h = y1 - y0 + 1;
            if (w >= 30 && h >= 30 && w < 200 && h < 200 && (double) w / h > .85 && (double) w / h < 1.15 && qe > w * h * .12)
                best.add(new int[]{x0, y0, w, h, qe});
        }
        best.sort((x, y) -> y[4] - x[4]);
        Frame A = new Frame(W, H, d);
        List<double[]> candidates = new ArrayList<>(); // score, then fit refs via parallel lists
        List<Hm> fits = new ArrayList<>();
        List<Layout> lays = new ArrayList<>();
        for (int bi = 0; bi < Math.min(2, best.size()); bi++) {
            int[] b = best.get(bi);
            for (int size = 0; size < 4; size++) {
                Layout L = layout(size);
                double qq = 3 * Math.sqrt(3);
                double sx = b[2] / (L.W + 2 * qq), sy = b[3] / (L.H + 2 * qq);
                Hm h0 = new Hm();
                h0.v[0] = sx; h0.v[2] = b[0] + sx * qq; h0.v[4] = sy; h0.v[5] = b[1] + sy * qq;
                Hm fit = mixFit(A, h0, L);
                double score = 0;
                int count = 0;
                for (Cell cl : L.known) {
                    if (cl.role != ROLE_RING && cl.role != ROLE_PILOT) continue;
                    double[] v = sample(A, fit, cl, new double[]{1, 1, 1}, null, true);
                    double[] gamma = new double[3];
                    for (int i = 0; i < 3; i++) gamma[i] = 255 * srgb(v[i]);
                    double yy = .299 * gamma[0] + .587 * gamma[1] + .114 * gamma[2];
                    double ey = .299 * PAL_RGB[cl.symbol][0] + .587 * PAL_RGB[cl.symbol][1] + .114 * PAL_RGB[cl.symbol][2];
                    score += Math.min(2500, (yy - ey) * (yy - ey));
                    count++;
                }
                candidates.add(new double[]{score / count});
                fits.add(fit); lays.add(L);
            }
        }
        List<Integer> order = new ArrayList<>();
        for (int i = 0; i < candidates.size(); i++) order.add(i);
        order.sort((x, y) -> Double.compare(candidates.get(x)[0], candidates.get(y)[0]));
        for (int ci = 0; ci < Math.min(3, order.size()); ci++) {
            int i = order.get(ci);
            double score = candidates.get(i)[0];
            if (score > 700) continue;
            Hm fit = fits.get(i);
            Layout L = lays.get(i);
            DecodeResult r = mixRecover(A, fit, L);
            Hm hh = fit;
            int it = 0;
            while (r == null && MIX_SYMBOLS != null && it < 3) {
                hh = mixAlternate(A, hh, L, MIX_SYMBOLS);
                r = mixRecover(A, hh, L);
                it++;
            }
            if (r != null) {
                ReadResult out = toReadResult(r);
                out.quality = 1;
                out.h = fit;
                out.radius = Math.hypot(fit.v[0], fit.v[3]);
                out.sigma = 6;
                return out;
            }
        }
        return null;
    }

    static Hm mixAlternate(Frame A, Hm H, Layout L, int[] symbols) {
        // OffscreenCanvas hex re-render + refit. The canvas fill/downscale is a
        // documented approximation: own supersampled rasterizer + box average.
        double Q = 3 * Math.sqrt(3);
        int W = (int) Math.ceil((L.W + 2 * Q) * 10), Ht = (int) Math.ceil((L.H + 2 * Q) * 10);
        int scale = 4, BW = W * scale, BH = Ht * scale;
        double[] big = new double[BW * BH];
        java.util.Arrays.fill(big, 255.0);
        for (Cell cl : L.cells) {
            int sy = symbols[cl.index];
            if (sy == 8) continue;
            double cx = (cl.x + Q) * 10 * scale, cy = (cl.y + Q) * 10 * scale;
            double R = 1.03 * 10 * scale;
            double[] vx = new double[6], vy = new double[6];
            for (int k = 0; k < 6; k++) {
                double ang = (30 + 60 * k) * Math.PI / 180;
                vx[k] = cx + R * Math.cos(ang); vy[k] = cy + R * Math.sin(ang);
            }
            int xa = Math.max(0, (int) Math.floor(DoubleStreamOf(vx, true)));
            int xb = Math.min(BW - 1, (int) Math.ceil(DoubleStreamOf(vx, false)));
            int ya = Math.max(0, (int) Math.floor(DoubleStreamOf(vy, true)));
            int yb = Math.min(BH - 1, (int) Math.ceil(DoubleStreamOf(vy, false)));
            for (int py = ya; py <= yb; py++)
                for (int px = xa; px <= xb; px++) {
                    double X = px + .5, Y = py + .5;
                    int sgn = 0;
                    boolean inside = true;
                    for (int k = 0; k < 6; k++) {
                        int k2 = (k + 1) % 6;
                        double cr = (vx[k2] - vx[k]) * (Y - vy[k]) - (vy[k2] - vy[k]) * (X - vx[k]);
                        if (cr != 0) {
                            if (sgn == 0) sgn = cr > 0 ? 1 : -1;
                            else if ((cr > 0) != (sgn > 0)) { inside = false; break; }
                        }
                    }
                    if (inside) big[py * BW + px] = MIX_PAL_LUM[sy];
                }
        }
        float[] yy = new float[W * Ht];
        for (int y = 0; y < Ht; y++)
            for (int x = 0; x < W; x++) {
                double acc = 0;
                for (int sy = 0; sy < scale; sy++)
                    for (int sx = 0; sx < scale; sx++)
                        acc += big[(y * scale + sy) * BW + x * scale + sx];
                yy[y * W + x] = (float) (acc / (scale * scale));
            }
        byte[] d = A.rgba;
        int AW = A.w, AH = A.h;
        double[] base = H.v.clone();
        double mnx = Double.MAX_VALUE, mny = Double.MAX_VALUE, mxx = -Double.MAX_VALUE, mxy = -Double.MAX_VALUE;
        for (Cell cl : L.cells) {
            double[] p = mapHArr(base, cl.x, cl.y);
            mnx = Math.min(mnx, p[0]); mxx = Math.max(mxx, p[0]);
            mny = Math.min(mny, p[1]); mxy = Math.max(mxy, p[1]);
        }
        final int x0 = Math.max(0, (int) Math.floor(mnx)), x1 = Math.min(AW - 1, (int) Math.ceil(mxx));
        final int y0 = Math.max(0, (int) Math.floor(mny)), y1 = Math.min(AH - 1, (int) Math.ceil(mxy));
        // loss(p)
        java.util.function.Function<double[], Double> loss = p -> {
            double[] h = {base[0] * (1 + p[2]), base[1], base[2] + p[0], base[3], base[4] * (1 + p[3]), base[5] + p[1], base[6], base[7]};
            double a = h[0], b = h[1], c = h[2], d0 = h[3], e = h[4], f = h[5], g = h[6], hh = h[7];
            double[] iv = {e - f * hh, c * hh - b, b * f - c * e,
                    f * g - d0, a - c * g, c * d0 - a * f,
                    d0 * hh - e * g, b * d0 - a * hh, a * e - b * d0};
            double total = 0;
            int n = 0;
            for (int y = y0; y <= y1; y++)
                for (int x = x0; x <= x1; x++) {
                    double z = iv[6] * x + iv[7] * y + iv[8];
                    double u = ((iv[0] * x + iv[1] * y + iv[2]) / z + Q) * 10;
                    double v = ((iv[3] * x + iv[4] * y + iv[5]) / z + Q) * 10;
                    int ux = (int) Math.floor(u), vy = (int) Math.floor(v);
                    double fx = u - ux, fy = v - vy;
                    if (ux < 0 || vy < 0 || ux >= W - 1 || vy >= Ht - 1) continue;
                    int j = vy * W + ux;
                    double pred = (yy[j] * (1 - fx) + yy[j + 1] * fx) * (1 - fy) + (yy[j + W] * (1 - fx) + yy[j + W + 1] * fx) * fy;
                    int k = (y * AW + x) * 4;
                    double ob = .299 * (d[k] & 0xFF) + .587 * (d[k + 1] & 0xFF) + .114 * (d[k + 2] & 0xFF);
                    total += Math.min(2000, (ob - pred) * (ob - pred));
                    n++;
                }
            return total / Math.max(1, n);
        };
        double[] p = new double[4];
        double[] sc = {1, 1, 1 / L.W, 1 / L.H};
        double best = loss.apply(p);
        for (double step : new double[]{.15, .075, .035, .015})
            for (int it = 0; it < 3; it++)
                for (int k = 0; k < 4; k++) {
                    double bk = p[k];
                    for (int sign : new int[]{-1, 1}) {
                        double[] q = p.clone();
                        q[k] += sign * step * sc[k];
                        double ls = loss.apply(q);
                        if (ls < best) { best = ls; bk = q[k]; }
                    }
                    p[k] = bk;
                }
        Hm out = new Hm();
        out.v[0] = base[0] * (1 + p[2]); out.v[1] = base[1]; out.v[2] = base[2] + p[0];
        out.v[3] = base[3]; out.v[4] = base[4] * (1 + p[3]); out.v[5] = base[5] + p[1];
        out.v[6] = base[6]; out.v[7] = base[7];
        return out;
    }

    private static double DoubleStreamOf(double[] a, boolean min) {
        double r = min ? Double.MAX_VALUE : -Double.MAX_VALUE;
        for (double v : a) r = min ? Math.min(r, v) : Math.max(r, v);
        return r;
    }

}
