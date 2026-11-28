/* tb.h -- minimal testbench scaffolding shared by tb_*.c */
#ifndef TB_H
#define TB_H

#include "../src/ldt.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int tb_checks = 0, tb_failed = 0;

#define CHECK(cond, ...)                                        \
    do {                                                        \
        int ok_ = (cond);                                       \
        tb_checks++;                                            \
        if (!ok_) tb_failed++;                                  \
        printf("  [%s] ", ok_ ? " ok " : "FAIL");               \
        printf(__VA_ARGS__);                                    \
        printf("\n");                                           \
    } while (0)

#define NOTE(...) do { printf("         "); printf(__VA_ARGS__); printf("\n"); } while (0)
#define SECTION(s) printf("-- %s\n", s)

static inline int tb_done(const char *name)
{
    printf("%s: %d checks, %d failed\n\n", name, tb_checks, tb_failed);
    ldt_fft_cleanup();
    return tb_failed ? 1 : 0;
}

static inline void *tb_alloc(size_t n, size_t sz)
{
    void *p = calloc(n ? n : 1, sz);
    if (!p) { fprintf(stderr, "out of memory\n"); exit(2); }
    return p;
}

/* Largest sample of p[a..b]; returns its index, and through *pos / *val the
 * peak position and height refined by a parabola through the log of the
 * three samples around it (exact for a Gaussian pulse). */
static inline size_t tb_peak(const double *p, size_t a, size_t b, double *pos, double *val)
{
    size_t m = a;
    for (size_t i = a; i <= b; i++) if (p[i] > p[m]) m = i;
    double x = (double)m, v = p[m];
    if (m > a && m < b && p[m - 1] > 0.0 && p[m + 1] > 0.0 && p[m] > 0.0) {
        double l0 = log(p[m - 1]), l1 = log(p[m]), l2 = log(p[m + 1]);
        double den = l0 - 2.0 * l1 + l2;
        if (den < 0.0) {
            double d = 0.5 * (l0 - l2) / den;
            x = (double)m + d;
            v = exp(l1 - 0.25 * (l0 - l2) * d);
        }
    }
    if (pos) *pos = x;
    if (val) *val = v;
    return m;
}

#endif /* TB_H */
