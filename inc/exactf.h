#ifndef CODEC2_MOD_EXACTF_H
#define CODEC2_MOD_EXACTF_H

#include <math.h>

/* Single-precision replacements for the few places where the reference encoder/decoder computes in double and
   then rounds. Each returns the same float (or int) as the double expression in its comment, so the bitstream
   stays identical without soft-float doubles. Constants are split into hi + lo floats at compile time and
   products use fma, which is one instruction on a Cortex-M4F. Verified against the
   double versions for every float in the range that the codec uses.

   The bitstream is the same on every CPU only if the compiler rounds each operation as written. GCC by default
   fuses a * b + c on targets with an FMA (Cortex-M4F, M7), hence the pragma: no build flag is needed. This
   header must be included before any function that computes, and -ffast-math must be off. */

#ifdef __FAST_MATH__
#error "Codec2-mod: -ffast-math changes the bitstream"
#endif

#if defined(__clang__)
#pragma STDC FP_CONTRACT OFF
#elif defined(__GNUC__)
#pragma GCC optimize("fp-contract=off")
#endif

/* a double constant that stays one with -fsingle-precision-constant, which OpenRTX uses */
#define DBL(c) ((double)c##L)

#define EXACTF_HI(c) ((float)(c))
#define EXACTF_LO(c) ((float)((c) - (double)(float)(c)))

/* (float)(x * c) */
static inline float exactf_mul(float x, float hi, float lo)
{
	float p = x * hi;
	return p + (__builtin_fmaf(x, hi, -p) + x * lo);
}
#define MULF(x, c) exactf_mul((x), EXACTF_HI(c), EXACTF_LO(c))

/* (float)(a + b * c) */
static inline float exactf_muladd(float a, float b, float hi, float lo)
{
	float p = b * hi, e = __builtin_fmaf(b, hi, -p) + b * lo;
	float s = a + p, z = s - a;
	float t = (a - (s - z)) + (p - z);
	return s + (t + e);
}
#define MULADDF(a, b, c) exactf_muladd((a), (b), EXACTF_HI(c), EXACTF_LO(c))

/* (float)(c / x + add) */
static inline float exactf_divadd(float hi, float lo, float x, float add)
{
	float q = hi / x, e = (__builtin_fmaf(-q, x, hi) + lo) / x;
	float s = q + add, z = s - q;
	float t = (q - (s - z)) + (add - z);
	return s + (t + e);
}
#define DIVF(c, x) exactf_divadd(EXACTF_HI(c), EXACTF_LO(c), (x), 0.0f)
#define DIVADDF(c, x, add) exactf_divadd(EXACTF_HI(c), EXACTF_LO(c), (x), (add))

/* (int)(c / x), positive arguments */
static inline int exactf_divint(float hi, float lo, float x)
{
	int n = (int)(hi / x + 0.5f); /* the result is n or n - 1 */
	return __builtin_fmaf(-(float)n, x, hi) + lo < 0.0f ? n - 1 : n;
}
#define DIVINTF(c, x) exactf_divint(EXACTF_HI(c), EXACTF_LO(c), (x))

/* (int)(x * c + 0.5), positive arguments */
static inline int exactf_mulround(float x, float hi, float lo)
{
	float p = x * hi, e = __builtin_fmaf(x, hi, -p) + x * lo;
	int n = (int)(p + 0.5f);
	float d = (p - (float)n) + 0.5f; /* exact, the fraction before the correction e */
	return d + e < 0.0f ? n - 1 : d + e >= 1.0f ? n + 1 : n;
}
#define MULROUNDF(x, c) exactf_mulround((x), EXACTF_HI(c), EXACTF_LO(c))

/* limits for comparing a float with a double constant: x >= c is x >= CEILF_C(c), x < c is x < CEILF_C(c),
   x > c is x > FLOORF_C(c) */
#define CEILF_C(c) ((double)(float)(c) >= (c) ? (float)(c) : __builtin_nextafterf((float)(c), 1e30f))
#define FLOORF_C(c) ((double)(float)(c) <= (c) ? (float)(c) : __builtin_nextafterf((float)(c), -1e30f))

/* (float)((x + a) / b), a and b exact floats */
static inline float exactf_adddiv(float x, float a, float b)
{
	float s = x + a, z = s - x, t = (x - (s - z)) + (a - z);
	float q = s / b;
	return q + (__builtin_fmaf(-q, b, s) + t) / b;
}

/* (float)(x * a + y * b) for double constants a, b */
static inline float exactf_dot2(float x, float ah, float al, float y, float bh, float bl)
{
	float p = x * ah, q = y * bh;
	float e = (__builtin_fmaf(x, ah, -p) + x * al) + (__builtin_fmaf(y, bh, -q) + y * bl);
	float s = p + q, z = s - p, t = (p - (s - z)) + (q - z);
	return s + (t + e);
}
#define DOT2F(x, a, y, b) exactf_dot2((x), EXACTF_HI(a), EXACTF_LO(a), (y), EXACTF_HI(b), EXACTF_LO(b))

/* (float)(c - x) */
#define SUBFROMF(c, x) ((EXACTF_HI(c) - (x)) + EXACTF_LO(c))

#endif /* CODEC2_MOD_EXACTF_H */
