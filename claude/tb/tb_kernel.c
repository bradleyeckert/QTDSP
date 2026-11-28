/* tb_kernel -- stage 3: the dispersion kernel.
 *
 * The whole method rests on one formula: the spectrum of an exponential
 * chirp, for nu > 0, is
 *
 *   X(nu) = A(nu) / (2 sqrt(|omega| nu))
 *           * exp(-i 2 pi D g(nu)) * exp(-i 2 pi nu tc) * exp(i (phase0 + sgn(omega) pi/4))
 *
 * with g(nu) = nu ln(nu/fref) - nu + fref and D = 1/omega.  This testbench
 * compares that expression, bin by bin, against the FFT of a chirp generated
 * sample by sample in the time domain.  It uses nothing from plan.c.
 */
#include "tb.h"

int main(void)
{
    size_t N = 1 << 17;
    double *x = tb_alloc(N, sizeof *x);
    ldt_cpx *X = tb_alloc(N, sizeof *X);
    double omegas[] = {-2e-3, -5e-4, -1.5e-4, 1.5e-4, 5e-4, 2e-3};

    SECTION("analytic kernel vs. FFT of a time-domain chirp");
    for (size_t t = 0; t < sizeof omegas / sizeof *omegas; t++) {
        ldt_chirp c = {.omega = omegas[t], .tc = 61234.4, .fref = 0.11, .flo = 0.02,
                       .fhi = 0.45, .amp = 1.3, .beta = 1, .phase0 = 0.7, .edge = 0.15};
        memset(x, 0, N * sizeof *x);
        ldt_add_chirp(x, N, &c, NULL);
        for (size_t i = 0; i < N; i++) { X[i].re = x[i]; X[i].im = 0; }
        ldt_fft(X, N, 0);

        double D = 1.0 / c.omega, sgn = c.omega > 0 ? 1.0 : -1.0;
        double cre = 0, cim = 0, ex = 0, ek = 0, gd_err = 0;
        size_t k0 = (size_t)ceil(c.flo * N), k1 = (size_t)floor(c.fhi * N);
        for (size_t k = k0; k <= k1; k++) {
            double nu = (double)k / (double)N;
            double a = log(nu / c.flo), b = log(c.fhi / nu), fd = 1.0;
            if (a < c.edge) fd *= pow(sin(0.5 * LDT_PI * a / c.edge), 2);
            if (b < c.edge) fd *= pow(sin(0.5 * LDT_PI * b / c.edge), 2);
            double mag = c.amp * fd / (2.0 * sqrt(fabs(c.omega) * nu));
            double g = nu * log(nu / c.fref) - nu + c.fref;
            double ph = -2 * LDT_PI * (D * g + nu * c.tc) + c.phase0 + sgn * LDT_PI / 4;
            double kr = mag * cos(ph), ki = mag * sin(ph);
            cre += X[k].re * kr + X[k].im * ki;       /* X * conj(K) */
            cim += X[k].im * kr - X[k].re * ki;
            ex += X[k].re * X[k].re + X[k].im * X[k].im;
            ek += mag * mag;
            /* group delay of the kernel phase by central difference */
            double h = 0.5 / (double)N;
            double gp = (nu + h) * log((nu + h) / c.fref) - (nu + h) + c.fref;
            double gm = (nu - h) * log((nu - h) / c.fref) - (nu - h) + c.fref;
            double gd = D * (gp - gm) / (2 * h);
            double e = fabs(gd - D * log(nu / c.fref));
            if (e > gd_err) gd_err = e;
        }
        double corr = sqrt(cre * cre + cim * cim) / sqrt(ex * ek);
        double dphi = atan2(cim, cre);
        /* the residual at the fastest rates comes from the band-edge fades,
         * which are only ~1.5 cycles long there; it shrinks if they are widened */
        CHECK(corr > 0.995 && fabs(dphi) < 0.015 && fabs(sqrt(ex / ek) - 1) < 0.005,
              "omega=%+.1e (%5.0f cycles/e-fold at flo): match %.5f, phase error %+.4f rad, level %.4f",
              c.omega, c.flo / fabs(c.omega), corr, dphi, sqrt(ex / ek));
        CHECK(gd_err < 1e-3, "omega=%+.1e: kernel group delay = D ln(nu/fref), max error %.1e samples",
              c.omega, gd_err);
    }

    SECTION("where the approximation gives out: few cycles per e-fold");
    {
        /* stationary phase needs many cycles per e-fold of frequency */
        ldt_chirp c = {.omega = -2e-2, .tc = 61234.4, .fref = 0.11, .flo = 0.02,
                       .fhi = 0.45, .amp = 1, .beta = 1, .edge = 0.15};
        memset(x, 0, N * sizeof *x);
        ldt_add_chirp(x, N, &c, NULL);
        for (size_t i = 0; i < N; i++) { X[i].re = x[i]; X[i].im = 0; }
        ldt_fft(X, N, 0);
        double D = 1.0 / c.omega, cre = 0, cim = 0, ex = 0, ek = 0;
        for (size_t k = (size_t)ceil(c.flo * N); k <= (size_t)floor(c.fhi * N); k++) {
            double nu = (double)k / (double)N;
            double a = log(nu / c.flo), b = log(c.fhi / nu), fd = 1.0;
            if (a < c.edge) fd *= pow(sin(0.5 * LDT_PI * a / c.edge), 2);
            if (b < c.edge) fd *= pow(sin(0.5 * LDT_PI * b / c.edge), 2);
            double mag = fd / (2.0 * sqrt(fabs(c.omega) * nu));
            double g = nu * log(nu / c.fref) - nu + c.fref;
            double ph = -2 * LDT_PI * (D * g + nu * c.tc) - LDT_PI / 4;
            cre += X[k].re * mag * cos(ph) + X[k].im * mag * sin(ph);
            cim += X[k].im * mag * cos(ph) - X[k].re * mag * sin(ph);
            ex += X[k].re * X[k].re + X[k].im * X[k].im;
            ek += mag * mag;
        }
        double corr = sqrt(cre * cre + cim * cim) / sqrt(ex * ek);
        NOTE("omega=-2e-2 (1 cycle/e-fold at flo): match %.4f", corr);
        CHECK(corr > 0.90, "kernel still matches to %.1f%% at one cycle per e-fold", 100 * corr);
    }
    free(x); free(X);
    return tb_done("tb_kernel");
}
