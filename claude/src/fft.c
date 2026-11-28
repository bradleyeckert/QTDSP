/* fft.c -- iterative radix-2 complex FFT, double precision. */
#include "ldt.h"
#include <math.h>
#include <stdlib.h>

#define MAXLOG 40
static ldt_cpx *tw_cache[MAXLOG];   /* tw_cache[L][j] = exp(-2 pi i j / 2^L), j < 2^(L-1) */

size_t ldt_next_pow2(size_t n)
{
    size_t p = 1;
    while (p < n) p <<= 1;
    return p;
}

static const ldt_cpx *twiddles(int lg)
{
    if (tw_cache[lg]) return tw_cache[lg];
    size_t n = (size_t)1 << lg, h = n / 2;
    ldt_cpx *t = malloc((h ? h : 1) * sizeof *t);
    if (!t) return NULL;
    for (size_t j = 0; j < h; j++) {
        double a = -2.0 * LDT_PI * (double)j / (double)n;
        t[j].re = cos(a);
        t[j].im = sin(a);
    }
    tw_cache[lg] = t;
    return t;
}

void ldt_fft_cleanup(void)
{
    for (int i = 0; i < MAXLOG; i++) { free(tw_cache[i]); tw_cache[i] = NULL; }
}

void ldt_fft(ldt_cpx *a, size_t n, int inverse)
{
    if (n < 2) return;
    int lg = 0;
    while (((size_t)1 << lg) < n) lg++;
    const ldt_cpx *tw = twiddles(lg);
    if (!tw) return;

    /* bit-reversal permutation */
    for (size_t i = 1, j = 0; i < n; i++) {
        size_t bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) { ldt_cpx t = a[i]; a[i] = a[j]; a[j] = t; }
    }
    double sgn = inverse ? -1.0 : 1.0;   /* conjugate twiddles for inverse */
    for (size_t len = 2; len <= n; len <<= 1) {
        size_t half = len >> 1, stride = n / len;
        for (size_t i = 0; i < n; i += len) {
            ldt_cpx *p = a + i, *q = a + i + half;
            for (size_t j = 0; j < half; j++) {
                double wr = tw[j * stride].re, wi = sgn * tw[j * stride].im;
                double xr = q[j].re * wr - q[j].im * wi;
                double xi = q[j].re * wi + q[j].im * wr;
                q[j].re = p[j].re - xr;  q[j].im = p[j].im - xi;
                p[j].re += xr;           p[j].im += xi;
            }
        }
    }
}
