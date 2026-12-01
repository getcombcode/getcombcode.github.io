/* prism_jsmath.h - exact ports of V8 12.4 math functions (fdlibm-based ieee754.cc).
   Node's Math.* != glibc libm; these match Node bit-for-bit. Compile with -ffp-contract=off. */
#ifndef PRISM_JSMATH_H
#define PRISM_JSMATH_H
double js_pow(double x, double y);
double js_cbrt(double x);
double js_atan(double x);
double js_atan2(double y, double x);
double js_sin(double x);
double js_cos(double x);
double js_exp(double x);
double js_log(double x);
double js_hypot2(double x, double y); /* Math.hypot(x,y) */
#endif
