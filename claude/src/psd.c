/* psd.c -- Welch power spectral density, mean or median across segments. */
#include "ldt.h"
#include <math.h>
#include <stdlib.h>

static int cmp_double(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

/* Expected value of the sample median of m i.i.d. unit exponentials.
 * E[X_(r)] = sum_{j=0}^{r-1} 1/(m-j).  Tends to ln 2 for large m. */
static double median_bias(int m)
{
    double e_lo = 0.0, e_hi = 0.0;
    int r_lo = (m + 1) / 2, r_hi = m / 2 + 1;     /* equal when m is odd */
    for (int j = 0; j < r_hi; j++) {
        double t = 1.0 / (double)(m - j);
        if (j < r_lo) e_lo += t;
        e_hi += t;
    }
    return 0.5 * (e_lo + e_hi);
}

int ldt_psd_welch(const double *x, size_t n, size_t seg, int use_median, double *psd)
{
    if (seg < 8 || (seg & (seg - 1)) || n < seg) return 0;
    size_t hop = seg / 2, nb = seg / 2 + 1;
    size_t nseg = (n - seg) / hop + 1;
    if (nseg > 1u << 20) nseg = 1u << 20;
    if (nseg < 4) use_median = 0;

    double *win = malloc(seg * sizeof *win);
    ldt_cpx *buf = malloc(seg * sizeof *buf);
    double *store = use_median ? malloc(nseg * nb * sizeof *store) : NULL;
    double *col = use_median ? malloc(nseg * sizeof *col) : NULL;
    if (!win || !buf || (use_median && (!store || !col))) {
        free(win); free(buf); free(store); free(col);
        return 0;
    }
    double wss = 0.0;
    for (size_t i = 0; i < seg; i++) {
        win[i] = 0.5 - 0.5 * cos(2.0 * LDT_PI * (double)i / (double)seg);
        wss += win[i] * win[i];
    }
    for (size_t k = 0; k < nb; k++) psd[k] = 0.0;

    for (size_t s = 0; s < nseg; s++) {
        const double *p = x + s * hop;
        for (size_t i = 0; i < seg; i++) { buf[i].re = p[i] * win[i]; buf[i].im = 0.0; }
        ldt_fft(buf, seg, 0);
        for (size_t k = 0; k < nb; k++) {
            double v = (buf[k].re * buf[k].re + buf[k].im * buf[k].im) / wss;
            if (use_median) store[s * nb + k] = v; else psd[k] += v;
        }
    }
    if (use_median) {
        double bias = median_bias((int)nseg);
        for (size_t k = 0; k < nb; k++) {
            for (size_t s = 0; s < nseg; s++) col[s] = store[s * nb + k];
            qsort(col, nseg, sizeof *col, cmp_double);
            double med = (nseg & 1) ? col[nseg / 2]
                                    : 0.5 * (col[nseg / 2 - 1] + col[nseg / 2]);
            psd[k] = med / bias;
        }
    } else {
        for (size_t k = 0; k < nb; k++) psd[k] /= (double)nseg;
    }
    free(win); free(buf); free(store); free(col);
    return (int)nseg;
}
