#include <stdint.h>
#include <string.h>
#include <math.h>
#include "prism_jsmath.h"

static double get_hi(double x, uint32_t *lo) { uint64_t u; memcpy(&u,&x,8); if(lo)*lo=(uint32_t)u; double h; uint64_t q=u&0xffffffff00000000ULL; memcpy(&h,&q,8); return h; }
#define EXTRACT(h,l,x) do{uint64_t u;memcpy(&u,&(x),8);h=(int32_t)(u>>32);l=(uint32_t)u;}while(0)
#define GETHW(h,x) do{uint64_t u;memcpy(&u,&(x),8);h=(int32_t)(u>>32);}while(0)
#define SETHW(x,h) do{uint64_t u;memcpy(&u,&(x),8);u=(u&0xffffffffULL)|((uint64_t)(uint32_t)(h)<<32);memcpy(&(x),&u,8);}while(0)
#define SETLW(x,l) do{uint64_t u;memcpy(&u,&(x),8);u=(u&0xffffffff00000000ULL)|(uint32_t)(l);memcpy(&(x),&u,8);}while(0)
#define INSERT(x,h,l) do{uint64_t u=((uint64_t)(uint32_t)(h)<<32)|(uint32_t)(l);memcpy(&(x),&u,8);}while(0)

/* ---- V8 12.4 base::ieee754::pow (fdlibm e_pow) ---- */
double js_pow(double x, double y) {
    static const double bp[2] = {1.0, 1.5},
        dp_h[2] = {0.0, 5.84962487220764160156e-01},
        dp_l[2] = {0.0, 1.35003920212974897128e-08},
        zero = 0.0, one = 1.0, two = 2.0,
        two53 = 9007199254740992.0,
        huge = 1.0e300, tiny = 1.0e-300,
        L1 = 5.99999999999994648725e-01, L2 = 4.28571428578550184252e-01,
        L3 = 3.33333329818377432918e-01, L4 = 2.72728123808534006489e-01,
        L5 = 2.30660745775561754067e-01, L6 = 2.06975017800338417784e-01,
        P1 = 1.66666666666666019037e-01, P2 = -2.77777777770155933842e-03,
        P3 = 6.61375632143793436117e-05, P4 = -1.65339022054652515390e-06,
        P5 = 4.13813679705723846039e-08,
        lg2 = 6.93147180559945286227e-01,
        lg2_h = 6.93147182464599609375e-01,
        lg2_l = -1.90465429995776804525e-09,
        ovt = 8.0085662595372944372e-0017,
        cp = 9.61796693925975554329e-01,
        cp_h = 9.61796700954437255859e-01,
        cp_l = -7.02846165095275826516e-09,
        ivln2 = 1.44269504088896338700e+00,
        ivln2_h = 1.44269502162933349609e+00,
        ivln2_l = 1.92596299112661746887e-08;
    double z, ax, z_h, z_l, p_h, p_l;
    double y1, t1, t2, r, s, t, u, v, w;
    int i, j, k, yisint, n;
    int hx, hy, ix, iy;
    unsigned lx, ly;
    EXTRACT(hx, lx, x);
    EXTRACT(hy, ly, y);
    ix = hx & 0x7fffffff;
    iy = hy & 0x7fffffff;
    if ((iy | ly) == 0) return one;
    if (ix > 0x7ff00000 || ((ix == 0x7ff00000) && (lx != 0)) || iy > 0x7ff00000 ||
        ((iy == 0x7ff00000) && (ly != 0))) return x + y;
    yisint = 0;
    if (hx < 0) {
        if (iy >= 0x43400000) yisint = 2;
        else if (iy >= 0x3ff00000) {
            k = (iy >> 20) - 0x3ff;
            if (k > 20) {
                j = (int)(ly >> (52 - k));
                if ((j << (52 - k)) == (int)ly) yisint = 2 - (j & 1);
            } else if (ly == 0) {
                j = iy >> (20 - k);
                if ((j << (20 - k)) == iy) yisint = 2 - (j & 1);
            }
        }
    }
    if (ly == 0) {
        if (iy == 0x7ff00000) {
            if (((ix - 0x3ff00000) | lx) == 0) return y - y;
            else if (ix >= 0x3ff00000) return (hy >= 0) ? y : zero;
            else return (hy < 0) ? -y : zero;
        }
        if (iy == 0x3ff00000) { if (hy < 0) return one / x; else return x; }
        if (hy == 0x40000000) return x * x;
        if (hy == 0x3fe00000) { if (hx >= 0) return sqrt(x); }
    }
    ax = fabs(x);
    if (lx == 0) {
        if (ix == 0x7ff00000 || ix == 0 || ix == 0x3ff00000) {
            z = ax;
            if (hy < 0) z = one / z;
            if (hx < 0) {
                if (((ix - 0x3ff00000) | yisint) == 0) z = 0.0 / 0.0;
                else if (yisint == 1) z = -z;
            }
            return z;
        }
    }
    n = (hx >> 31) + 1;
    if ((n | yisint) == 0) return 0.0 / 0.0;
    s = one;
    if ((n | (yisint - 1)) == 0) s = -one;
    if (iy > 0x41e00000) {
        if (iy > 0x43f00000) {
            if (ix <= 0x3fefffff) return (hy < 0) ? huge * huge : tiny * tiny;
            if (ix >= 0x3ff00000) return (hy > 0) ? huge * huge : tiny * tiny;
        }
        if (ix < 0x3fefffff) return (hy < 0) ? s * huge * huge : s * tiny * tiny;
        if (ix > 0x3ff00000) return (hy > 0) ? s * huge * huge : s * tiny * tiny;
        t = ax - one;
        w = (t * t) * (0.5 - t * (0.3333333333333333333333 - t * 0.25));
        u = ivln2_h * t;
        v = t * ivln2_l - w * ivln2;
        t1 = u + v;
        SETLW(t1, 0);
        t2 = v - (t1 - u);
    } else {
        double ss, s2, s_h, s_l, t_h, t_l;
        n = 0;
        if (ix < 0x00100000) {
            ax *= two53;
            n -= 53;
            GETHW(ix, ax);
        }
        n += ((ix) >> 20) - 0x3ff;
        j = ix & 0x000fffff;
        ix = j | 0x3ff00000;
        if (j <= 0x3988E) k = 0;
        else if (j < 0xBB67A) k = 1;
        else { k = 0; n += 1; ix -= 0x00100000; }
        SETHW(ax, ix);
        u = ax - bp[k];
        v = one / (ax + bp[k]);
        ss = u * v;
        s_h = ss;
        SETLW(s_h, 0);
        t_h = zero;
        SETHW(t_h, ((ix >> 1) | 0x20000000) + 0x00080000 + (k << 18));
        t_l = ax - (t_h - bp[k]);
        s_l = v * ((u - s_h * t_h) - s_h * t_l);
        s2 = ss * ss;
        r = s2 * s2 * (L1 + s2 * (L2 + s2 * (L3 + s2 * (L4 + s2 * (L5 + s2 * L6)))));
        r += s_l * (s_h + ss);
        s2 = s_h * s_h;
        t_h = 3.0 + s2 + r;
        SETLW(t_h, 0);
        t_l = r - ((t_h - 3.0) - s2);
        u = s_h * t_h;
        v = s_l * t_h + t_l * ss;
        p_h = u + v;
        SETLW(p_h, 0);
        p_l = v - (p_h - u);
        z_h = cp_h * p_h;
        z_l = cp_l * p_h + p_l * cp + dp_l[k];
        t = (double)n;
        t1 = (((z_h + z_l) + dp_h[k]) + t);
        SETLW(t1, 0);
        t2 = z_l - (((t1 - t) - dp_h[k]) - z_h);
    }
    y1 = y;
    SETLW(y1, 0);
    p_l = (y - y1) * t1 + y * t2;
    p_h = y1 * t1;
    z = p_l + p_h;
    { uint32_t ui; EXTRACT(j, ui, z); i = (int)ui; }
    if (j >= 0x40900000) {
        if (((j - 0x40900000) | i) != 0) return s * huge * huge;
        else { if (p_l + ovt > z - p_h) return s * huge * huge; }
    } else if ((j & 0x7fffffff) >= 0x4090cc00) {
        if (((j - (int)0xc090cc00) | i) != 0) return s * tiny * tiny;
        else { if (p_l <= z - p_h) return s * tiny * tiny; }
    }
    i = j & 0x7fffffff;
    k = (i >> 20) - 0x3ff;
    n = 0;
    if (i > 0x3fe00000) {
        n = j + (int)(0x00100000 >> (k + 1));
        k = ((n & 0x7fffffff) >> 20) - 0x3ff;
        t = zero;
        SETHW(t, n & ~(0x000fffff >> k));
        n = ((n & 0x000fffff) | 0x00100000) >> (20 - k);
        if (j < 0) n = -n;
        p_h -= t;
    }
    t = p_l + p_h;
    SETLW(t, 0);
    u = t * lg2_h;
    v = (p_l - (t - p_h)) * lg2 + t * lg2_l;
    z = u + v;
    w = v - (z - u);
    t = z * z;
    t1 = z - t * (P1 + t * (P2 + t * (P3 + t * (P4 + t * P5))));
    r = (z * t1) / ((t1 - two) - (w + z * w));
    z = one - (r - z);
    GETHW(j, z);
    j += (int)((uint32_t)n << 20);
    if ((j >> 20) <= 0) z = scalbn(z, n);
    else SETHW(z, j);
    return s * z;
}

/* ---- V8 12.4 cbrt (msun-style); proven 0/300030 diffs ---- */
double js_cbrt(double x) {
    static const double P0 = 1.87595182427177009643,
                        P1 = -1.88497979543377169875,
                        P2 = 1.621429720105354466140,
                        P3 = -0.758397934778766047437,
                        P4 = 0.145996192886612446982;
    uint64_t ux;
    memcpy(&ux, &x, 8);
    int32_t hx = (int32_t)(ux >> 32);
    uint32_t low = (uint32_t)ux;
    uint32_t sign = (uint32_t)hx & 0x80000000u;
    hx ^= (int32_t)sign;
    if (hx >= 0x7ff00000) return x + x;
    double t;
    if (hx < 0x00100000) {
        if ((hx | (int32_t)low) == 0) return x;
        uint64_t ut = (uint64_t)0x43500000 << 32;
        memcpy(&t, &ut, 8);
        t *= x;
        uint64_t u2;
        memcpy(&u2, &t, 8);
        uint32_t high = (uint32_t)(u2 >> 32);
        u2 = ((uint64_t)(sign | ((high & 0x7fffffffu) / 3 + 696219795u)) << 32);
        memcpy(&t, &u2, 8);
    } else {
        uint64_t u2 = ((uint64_t)(sign | ((uint32_t)hx / 3 + 715094163u)) << 32);
        memcpy(&t, &u2, 8);
    }
    double r, s, w;
    r = (t * t) * (t / x);
    t = t * ((P0 + r * (P1 + r * P2)) + ((r * r) * r) * (P3 + r * P4));
    uint64_t bits;
    memcpy(&bits, &t, 8);
    bits = (bits + 0x80000000ULL) & 0xFFFFFFFFC0000000ULL;
    memcpy(&t, &bits, 8);
    s = t * t;
    r = x / s;
    w = t + t;
    r = (r - t) / (w + r);
    t = t + t * r;
    return t;
}

/* ---- fdlibm s_atan ---- */
double js_atan(double x) {
    static const double atanhi[] = {
        4.63647609000806093515e-01, 7.85398163397448278999e-01,
        9.82793723247329054082e-01, 1.57079632679489655800e+00 };
    static const double atanlo[] = {
        2.26987774529616870924e-17, 3.06161699786838301793e-17,
        1.39033110312309984516e-17, 6.12323399573676603587e-17 };
    static const double aT[] = {
        3.33333333333329318027e-01, -1.99999999998764832476e-01,
        1.42857142725034663711e-01, -1.11111104054623557880e-01,
        9.09088713343650656196e-02, -7.69187620504482999495e-02,
        6.66107313738753120669e-02, -5.83357013379057348645e-02,
        4.97687799461593236017e-02, -3.65315727442169155270e-02,
        1.62858201153657823623e-02 };
    static const double one = 1.0, huge = 1.0e300;
    double w, s1, s2, z;
    int32_t ix, hx, id;
    GETHW(hx, x);
    ix = hx & 0x7FFFFFFF;
    if (ix >= 0x44100000) {
        uint32_t low; uint64_t u; memcpy(&u,&x,8); low=(uint32_t)u;
        if (ix > 0x7FF00000 || (ix == 0x7FF00000 && (low != 0))) return x + x;
        if (hx > 0) return atanhi[3] + atanlo[3];
        else return -atanhi[3] - atanlo[3];
    }
    if (ix < 0x3FDC0000) {
        if (ix < 0x3E400000) { if (huge + x > one) return x; }
        id = -1;
    } else {
        x = fabs(x);
        if (ix < 0x3FF30000) {
            if (ix < 0x3FE60000) { id = 0; x = (2.0 * x - one) / (2.0 + x); }
            else { id = 1; x = (x - one) / (x + one); }
        } else {
            if (ix < 0x40038000) { id = 2; x = (x - 1.5) / (one + 1.5 * x); }
            else { id = 3; x = -1.0 / x; }
        }
    }
    z = x * x;
    w = z * z;
    s1 = z * (aT[0] + w * (aT[2] + w * (aT[4] + w * (aT[6] + w * (aT[8] + w * aT[10])))));
    s2 = w * (aT[1] + w * (aT[3] + w * (aT[5] + w * (aT[7] + w * aT[9]))));
    if (id < 0) return x - x * (s1 + s2);
    z = atanhi[id] - ((x * (s1 + s2) - atanlo[id]) - x);
    return (hx < 0) ? -z : z;
}

/* ---- fdlibm e_atan2 ---- */
double js_atan2(double y, double x) {
    static const double zero = 0.0,
        pi_o_4 = 7.8539816339744827900E-01,
        pi_o_2 = 1.5707963267948965580E+00,
        pi = 3.1415926535897931160E+00;
    static const double tiny = 1.0e-300;
    static const double pi_lo = 1.2246467991473531772E-16;
    double z;
    int32_t k, m, hx, hy, ix, iy;
    uint32_t lx, ly;
    EXTRACT(hx, lx, x);
    ix = hx & 0x7FFFFFFF;
    EXTRACT(hy, ly, y);
    iy = hy & 0x7FFFFFFF;
    if (((ix | (int32_t)((lx | (uint32_t)(-(int32_t)lx)) >> 31)) > 0x7FF00000) ||
        ((iy | (int32_t)((ly | (uint32_t)(-(int32_t)ly)) >> 31)) > 0x7FF00000))
        return x + y;
    if ((uint32_t)(hx - 0x3FF00000) == 0 && lx == 0) return js_atan(y);
    m = ((hy >> 31) & 1) | ((hx >> 30) & 2);
    if ((iy | ly) == 0) {
        switch (m) {
            case 0: case 1: return y;
            case 2: return pi + tiny;
            default: return -pi - tiny;
        }
    }
    if ((ix | lx) == 0) return (hy < 0) ? -pi_o_2 - tiny : pi_o_2 + tiny;
    if (ix == 0x7FF00000) {
        if (iy == 0x7FF00000) {
            switch (m) {
                case 0: return pi_o_4 + tiny;
                case 1: return -pi_o_4 - tiny;
                case 2: return 3.0 * pi_o_4 + tiny;
                default: return -3.0 * pi_o_4 - tiny;
            }
        } else {
            switch (m) {
                case 0: return zero;
                case 1: return -zero;
                case 2: return pi + tiny;
                default: return -pi - tiny;
            }
        }
    }
    if (iy == 0x7FF00000) return (hy < 0) ? -pi_o_2 - tiny : pi_o_2 + tiny;
    k = (iy - ix) >> 20;
    if (k > 60) { z = pi_o_2 + 0.5 * pi_lo; m &= 1; }
    else if (hx < 0 && k < -60) z = 0.0;
    else z = js_atan(fabs(y / x));
    switch (m) {
        case 0: return z;
        case 1: return -z;
        case 2: return pi - (z - pi_lo);
        default: return (z - pi_lo) - pi;
    }
}

/* ---- __ieee754_rem_pio2 (small/medium paths; huge args unsupported -> trap) ---- */
static int32_t rem_pio2(double x, double *y) {
    static const int32_t npio2_hw[] = {
        0x3FF921FB, 0x400921FB, 0x4012D97C, 0x401921FB, 0x401F6A7A, 0x4022D97C,
        0x4025FDBB, 0x402921FB, 0x402C463A, 0x402F6A7A, 0x4031475C, 0x4032D97C,
        0x40346B9C, 0x4035FDBB, 0x40378FDB, 0x403921FB, 0x403AB41B, 0x403C463A,
        0x403DD85A, 0x403F6A7A, 0x40407E4C, 0x4041475C, 0x4042106C, 0x4042D97C,
        0x4043A28C, 0x40446B9C, 0x404534AC, 0x4045FDBB, 0x4046C6CB, 0x40478FDB,
        0x404858EB, 0x404921FB };
    static const double
        half = 5.00000000000000000000e-01,
        invpio2 = 6.36619772367581382433e-01,
        pio2_1 = 1.57079632673412561417e+00,
        pio2_1t = 6.07710050650619224932e-11,
        pio2_2 = 6.07710050630396597660e-11,
        pio2_2t = 2.02226624879595063154e-21,
        pio2_3 = 2.02226624871116645580e-21,
        pio2_3t = 8.47842766036889956997e-32;
    double z = 0, w, t, r, fn;
    int32_t i, j, n, ix, hx;
    GETHW(hx, x);
    ix = hx & 0x7FFFFFFF;
    if (ix <= 0x3FE921FB) { y[0] = x; y[1] = 0; return 0; }
    if (ix < 0x4002D97C) {
        if (hx > 0) {
            z = x - pio2_1;
            if (ix != 0x3FF921FB) { y[0] = z - pio2_1t; y[1] = (z - y[0]) - pio2_1t; }
            else { z -= pio2_2; y[0] = z - pio2_2t; y[1] = (z - y[0]) - pio2_2t; }
            return 1;
        } else {
            z = x + pio2_1;
            if (ix != 0x3FF921FB) { y[0] = z + pio2_1t; y[1] = (z - y[0]) + pio2_1t; }
            else { z += pio2_2; y[0] = z + pio2_2t; y[1] = (z - y[0]) + pio2_2t; }
            return -1;
        }
    }
    if (ix <= 0x413921FB) {
        t = fabs(x);
        n = (int32_t)(t * invpio2 + half);
        fn = (double)n;
        r = t - fn * pio2_1;
        w = fn * pio2_1t;
        if (n < 32 && ix != npio2_hw[n - 1]) { y[0] = r - w; }
        else {
            uint32_t high;
            j = ix >> 20;
            y[0] = r - w;
            GETHW(high, y[0]);
            i = j - ((int32_t)(high >> 20) & 0x7FF);
            if (i > 16) {
                t = r; w = fn * pio2_2; r = t - w;
                w = fn * pio2_2t - ((t - r) - w);
                y[0] = r - w;
                GETHW(high, y[0]);
                i = j - ((int32_t)(high >> 20) & 0x7FF);
                if (i > 49) {
                    t = r; w = fn * pio2_3; r = t - w;
                    w = fn * pio2_3t - ((t - r) - w);
                    y[0] = r - w;
                }
            }
        }
        y[1] = (r - y[0]) - w;
        if (hx < 0) { y[0] = -y[0]; y[1] = -y[1]; return -n; }
        return n;
    }
    if (ix >= 0x7FF00000) { y[0] = y[1] = x - x; return 0; }
    __builtin_trap(); /* huge-arg path (kernel_rem_pio2) not needed by reader */
}

static double ksin(double x, double y, int iy) {
    static const double
        half = 5.00000000000000000000e-01,
        S1 = -1.66666666666666324348e-01,
        S2 = 8.33333333332248946124e-03,
        S3 = -1.98412698298579493134e-04,
        S4 = 2.75573137070700676789e-06,
        S5 = -2.50507602534068634195e-08,
        S6 = 1.58969099521155010221e-10;
    double z, r, v;
    int32_t ix;
    GETHW(ix, x);
    ix &= 0x7FFFFFFF;
    if (ix < 0x3E400000) { if ((int)x == 0) return x; }
    z = x * x;
    v = z * x;
    r = S2 + z * (S3 + z * (S4 + z * (S5 + z * S6)));
    if (iy == 0) return x + v * (S1 + z * r);
    return x - ((z * (half * y - v * r) - y) - v * S1);
}

static double kcos(double x, double y) {
    static const double
        one = 1.00000000000000000000e+00,
        C1 = 4.16666666666666019037e-02,
        C2 = -1.38888888888741095749e-03,
        C3 = 2.48015872894767294178e-05,
        C4 = -2.75573143513906633035e-07,
        C5 = 2.08757232129817482790e-09,
        C6 = -1.13596475577881948265e-11;
    double a, iz, z, r, qx;
    int32_t ix;
    GETHW(ix, x);
    ix &= 0x7FFFFFFF;
    if (ix < 0x3E400000) { if ((int)x == 0) return one; }
    z = x * x;
    r = z * (C1 + z * (C2 + z * (C3 + z * (C4 + z * (C5 + z * C6)))));
    if (ix < 0x3FD33333) return one - (0.5 * z - (z * r - x * y));
    if (ix > 0x3FE90000) qx = 0.28125;
    else INSERT(qx, ix - 0x00200000, 0);
    iz = 0.5 * z - qx;
    a = one - qx;
    return a - (iz - (z * r - x * y));
}

double js_cos(double x) {
    double y[2], z = 0.0;
    int32_t n, ix;
    GETHW(ix, x);
    ix &= 0x7FFFFFFF;
    if (ix <= 0x3FE921FB) return kcos(x, z);
    else if (ix >= 0x7FF00000) return x - x;
    if (ix > 0x413921FB) return cos(x); /* huge-arg: never in reader; libm fallback */
    n = rem_pio2(x, y);
    switch (n & 3) {
        case 0: return kcos(y[0], y[1]);
        case 1: return -ksin(y[0], y[1], 1);
        case 2: return -kcos(y[0], y[1]);
        default: return ksin(y[0], y[1], 1);
    }
}

double js_sin(double x) {
    double y[2], z = 0.0;
    int32_t n, ix;
    GETHW(ix, x);
    ix &= 0x7FFFFFFF;
    if (ix <= 0x3FE921FB) return ksin(x, z, 0);
    else if (ix >= 0x7FF00000) return x - x;
    if (ix > 0x413921FB) return sin(x); /* huge-arg: never in reader; libm fallback */
    n = rem_pio2(x, y);
    switch (n & 3) {
        case 0: return ksin(y[0], y[1], 1);
        case 1: return kcos(y[0], y[1]);
        case 2: return -ksin(y[0], y[1], 1);
        default: return -kcos(y[0], y[1]);
    }
}

/* ---- fdlibm e_exp ---- */
double js_exp(double x) {
    static const double
        one = 1.0,
        halF[2] = {0.5, -0.5},
        o_threshold = 7.09782712893383973096e+02,
        u_threshold = -7.45133219101941108420e+02,
        ln2HI[2] = {6.93147180369123816490e-01, -6.93147180369123816490e-01},
        ln2LO[2] = {1.90821492927058770002e-10, -1.90821492927058770002e-10},
        invln2 = 1.44269504088896338700e+00,
        P1 = 1.66666666666666019037e-01,
        P2 = -2.77777777770155933842e-03,
        P3 = 6.61375632143793436117e-05,
        P4 = -1.65339022054652515390e-06,
        P5 = 4.13813679705723846039e-08,
        E = 2.718281828459045;
    static const double huge = 1.0e+300,
        twom1000 = 9.33263618503218878990e-302,
        two1023 = 8.988465674311579539e307;
    double y, hi = 0.0, lo = 0.0, c, t, twopk;
    int32_t k = 0, xsb;
    uint32_t hx;
    GETHW(hx, x);
    xsb = (hx >> 31) & 1;
    hx &= 0x7FFFFFFF;
    if (hx >= 0x40862E42) {
        if (hx >= 0x7FF00000) {
            uint32_t lx; uint64_t u; memcpy(&u,&x,8); lx=(uint32_t)u;
            if (((hx & 0xFFFFF) | lx) != 0) return x + x;
            else return (xsb == 0) ? x : 0.0;
        }
        if (x > o_threshold) return huge * huge;
        if (x < u_threshold) return twom1000 * twom1000;
    }
    if (hx > 0x3FD62E42) {
        if (hx < 0x3FF0A2B2) {
            if (x == 1.0) return E;
            hi = x - ln2HI[xsb];
            lo = ln2LO[xsb];
            k = 1 - xsb - xsb;
        } else {
            k = (int32_t)(invln2 * x + halF[xsb]);
            t = k;
            hi = x - t * ln2HI[0];
            lo = t * ln2LO[0];
        }
        x = hi - lo;
    } else if (hx < 0x3E300000) {
        if (huge + x > one) return one + x;
    } else {
        k = 0;
    }
    t = x * x;
    if (k >= -1021) INSERT(twopk, 0x3FF00000 + (int32_t)((uint32_t)k << 20), 0);
    else INSERT(twopk, 0x3FF00000 + (int32_t)((uint32_t)(k + 1000) << 20), 0);
    c = x - t * (P1 + t * (P2 + t * (P3 + t * (P4 + t * P5))));
    if (k == 0) return one - ((x * c) / (c - 2.0) - x);
    y = one - ((lo - (x * c) / (2.0 - c)) - hi);
    if (k >= -1021) {
        if (k == 1024) return y * 2.0 * two1023;
        return y * twopk;
    }
    return y * twopk * twom1000;
}

/* ---- fdlibm e_log ---- */
double js_log(double x) {
    static const double
        ln2_hi = 6.93147180369123816490e-01,
        ln2_lo = 1.90821492927058770002e-10,
        two54 = 1.80143985094819840000e+16,
        Lg1 = 6.666666666666735130e-01,
        Lg2 = 3.999999999940941908e-01,
        Lg3 = 2.857142874366239149e-01,
        Lg4 = 2.222219843214978396e-01,
        Lg5 = 1.818357216161805012e-01,
        Lg6 = 1.531383769920937332e-01,
        Lg7 = 1.479819860511658591e-01;
    static const double zero = 0.0;
    double hfsq, f, s, z, R, w, t1, t2, dk;
    int32_t k, hx, i, j;
    uint32_t lx;
    EXTRACT(hx, lx, x);
    k = 0;
    if (hx < 0x00100000) {
        if (((hx & 0x7FFFFFFF) | lx) == 0) return -1.0 / 0.0;
        if (hx < 0) return 0.0 / 0.0;
        k -= 54;
        x *= two54;
        GETHW(hx, x);
    }
    if (hx >= 0x7FF00000) return x + x;
    k += (hx >> 20) - 1023;
    hx &= 0x000FFFFF;
    i = (hx + 0x95F64) & 0x100000;
    SETHW(x, hx | (i ^ 0x3FF00000));
    k += (i >> 20);
    f = x - 1.0;
    if ((0x000FFFFF & (2 + hx)) < 3) {
        if (f == zero) {
            if (k == 0) return zero;
            dk = (double)k;
            return dk * ln2_hi + dk * ln2_lo;
        }
        R = f * f * (0.5 - 0.33333333333333333 * f);
        if (k == 0) return f - R;
        dk = (double)k;
        return dk * ln2_hi - ((R - dk * ln2_lo) - f);
    }
    s = f / (2.0 + f);
    dk = (double)k;
    z = s * s;
    i = hx - 0x6147A;
    w = z * z;
    j = 0x6B851 - hx;
    t1 = w * (Lg2 + w * (Lg4 + w * Lg6));
    t2 = z * (Lg1 + w * (Lg3 + w * (Lg5 + w * Lg7)));
    i |= j;
    R = t2 + t1;
    if (i > 0) {
        hfsq = 0.5 * f * f;
        if (k == 0) return f - (hfsq - s * (hfsq + R));
        return dk * ln2_hi - ((hfsq - (s * (hfsq + R) + dk * ln2_lo)) - f);
    } else {
        if (k == 0) return f - s * (f - R);
        return dk * ln2_hi - ((s * (f - R) - dk * ln2_lo) - f);
    }
}

/* ---- Math.hypot(x,y): V8 torque algorithm (max-scaled) ---- */
double js_hypot2(double x, double y) {
    x = fabs(x); y = fabs(y);
    double max = x > y ? x : y;
    if (max == 0) return 0;
    if (isinf(max)) return max;
    double sum = 0;
    if (x != 0) { double v = x / max; sum += v * v; }
    if (y != 0) { double v = y / max; sum += v * v; }
    return max * sqrt(sum);
}
