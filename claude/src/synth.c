/* synth.c -- test signals: exponential chirps and Gaussian noise. */
#include "ldt.h"
#include <math.h>
#include <stdlib.h>

static double fade(double f, double flo, double fhi, double edge)
{
    if (f < flo || f > fhi) return 0.0;
    double g = 1.0;
    if (edge > 0.0) {
        double a = log(f / flo), b = log(fhi / f);
        if (a < edge) { double s = sin(0.5 * LDT_PI * a / edge); g *= s * s; }
        if (b < edge) { double s = sin(0.5 * LDT_PI * b / edge); g *= s * s; }
    }
    return g;
}

/* ln f(t) relative to fref */
static double lnf(const ldt_chirp *c, double t)
{
    double u = t - c->tc;
    return c->omega * u + 0.5 * c->accel * u * u;
}

void ldt_add_chirp(double *x, size_t n, const ldt_chirp *c, ldt_rng *rng)
{
    if (c->omega == 0.0 || n == 0) return;
    int pure = (c->accel == 0.0);
    /* time span of the in-band chirp for the pure exponential, widened by
     * half when the rate drifts */
    double D = 1.0 / c->omega;
    double ta = c->tc + D * log(c->flo / c->fref);
    double tb = c->tc + D * log(c->fhi / c->fref);
    if (ta > tb) { double t = ta; ta = tb; tb = t; }
    if (!pure) { double w = 0.5 * (tb - ta); ta -= w; tb += w; }
    double lo = floor(ta), hi = ceil(tb);
    if (hi < 0.0 || lo > (double)(n - 1)) return;
    size_t n0 = lo < 0.0 ? 0 : (size_t)lo;
    size_t n1 = hi > (double)(n - 1) ? n - 1 : (size_t)hi;

    double k = 2.0 * LDT_PI * c->fref;
    double walk = 0.0;       /* random-walk phase */
    double acc = 0.0;        /* numerically integrated phase (drifting rate) */
    double tilt = 0.5 * (1.0 - c->beta);
    for (size_t i = n0; i <= n1; i++) {
        double t = (double)i;
        double l = lnf(c, t);
        double f = c->fref * exp(l);
        double ph;
        if (pure) {
            /* closed form: 2 pi fref (e^{omega u} - 1) / omega */
            ph = k * D * expm1(c->omega * (t - c->tc));
        } else {
            ph = acc;
            /* Simpson's rule over [t, t+1] for the next sample */
            double fm = c->fref * exp(lnf(c, t + 0.5));
            double f1 = c->fref * exp(lnf(c, t + 1.0));
            acc += 2.0 * LDT_PI * (f + 4.0 * fm + f1) / 6.0;
        }
        if (c->jitter > 0.0 && rng) walk += c->jitter * ldt_rng_gauss(rng);
        double g = fade(f, c->flo, c->fhi, c->edge);
        if (g == 0.0) continue;
        double a = c->amp * (tilt == 0.0 ? 1.0 : exp(tilt * l));
        x[i] += a * g * cos(ph + c->phase0 + walk);
    }
}

void ldt_add_white(double *x, size_t n, double sigma, ldt_rng *rng)
{
    for (size_t i = 0; i < n; i++) x[i] += sigma * ldt_rng_gauss(rng);
}

int ldt_add_colored(double *x, size_t n, double sigma, double alpha, ldt_rng *rng)
{
    size_t N = ldt_next_pow2(n);
    ldt_cpx *a = malloc(N * sizeof *a);
    if (!a) return -1;
    for (size_t i = 0; i < N; i++) { a[i].re = ldt_rng_gauss(rng); a[i].im = 0.0; }
    ldt_fft(a, N, 0);
    a[0].re = a[0].im = 0.0;
    for (size_t k = 1; k < N; k++) {
        size_t kk = k <= N / 2 ? k : N - k;           /* |frequency| bin */
        double g = pow((double)kk / (double)N, -0.5 * alpha);
        a[k].re *= g;  a[k].im *= g;
    }
    ldt_fft(a, N, 1);
    double ss = 0.0;
    for (size_t i = 0; i < n; i++) ss += a[i].re * a[i].re;
    double sc = ss > 0.0 ? sigma / sqrt(ss / (double)n) : 0.0;
    for (size_t i = 0; i < n; i++) x[i] += sc * a[i].re;
    free(a);
    return 0;
}
