/* tb_synth -- stage 1: test-signal generators.
 * Checks the chirp against its own definition, and checks the paper's claims
 * about chirp spectra ("pink" and "white" chirps) quantitatively. */
#include "tb.h"

/* least-squares slope of log(power) against log(frequency) over [flo,fhi] */
static double loglog_slope(const double *pw, size_t n, double flo, double fhi)
{
    double sx = 0, sy = 0, sxx = 0, sxy = 0, cnt = 0;
    for (size_t k = 1; k < n / 2; k++) {
        double nu = (double)k / (double)n;
        if (nu < flo || nu > fhi || pw[k] <= 0) continue;
        double x = log(nu), y = log(pw[k]);
        sx += x; sy += y; sxx += x * x; sxy += x * y; cnt += 1;
    }
    return (cnt * sxy - sx * sy) / (cnt * sxx - sx * sx);
}

int main(void)
{
    ldt_rng r;
    ldt_rng_seed(&r, 7);

    SECTION("Gaussian generator moments (10^6 draws)");
    {
        double m1 = 0, m2 = 0, m4 = 0;
        int n = 1000000;
        for (int i = 0; i < n; i++) {
            double g = ldt_rng_gauss(&r);
            m1 += g; m2 += g * g; m4 += g * g * g * g;
        }
        m1 /= n; m2 /= n; m4 /= n;
        CHECK(fabs(m1) < 0.004, "mean %.5f (want 0)", m1);
        CHECK(fabs(m2 - 1) < 0.005, "variance %.5f (want 1)", m2);
        CHECK(fabs(m4 / (m2 * m2) - 3) < 0.03, "kurtosis %.4f (want 3)", m4 / (m2 * m2));
    }

    size_t N = 1 << 17;
    double *x = tb_alloc(N, sizeof *x), *pw = tb_alloc(N, sizeof *pw);
    ldt_cpx *X = tb_alloc(N, sizeof *X);

    SECTION("chirp timing: band entry/exit at tc + ln(f/fref)/omega");
    for (int sign = -1; sign <= 1; sign += 2) {
        ldt_chirp c = {.omega = sign * 4e-4, .tc = 60000, .fref = 0.1, .flo = 0.02,
                       .fhi = 0.45, .amp = 1, .beta = 1, .phase0 = 0.3};
        memset(x, 0, N * sizeof *x);
        ldt_add_chirp(x, N, &c, NULL);
        size_t first = N, last = 0;
        for (size_t i = 0; i < N; i++) if (x[i] != 0.0) { if (first == N) first = i; last = i; }
        double ta = c.tc + log(c.flo / c.fref) / c.omega, tb = c.tc + log(c.fhi / c.fref) / c.omega;
        double t0 = ta < tb ? ta : tb, t1 = ta < tb ? tb : ta;
        CHECK(fabs((double)first - t0) <= 1.0 && fabs((double)last - t1) <= 1.0,
              "omega=%+.0e: samples %zu..%zu, predicted %.1f..%.1f", c.omega, first, last, t0, t1);
        CHECK(fabs(x[60000] - cos(0.3)) < 1e-12, "omega=%+.0e: x(tc) = cos(phase0), error %.1e",
              c.omega, fabs(x[60000] - cos(0.3)));
        /* instantaneous frequency from the phase advance over +-8 samples */
        double D = 1.0 / c.omega;
        double ph_a = 2 * LDT_PI * c.fref * D * expm1(c.omega * -8.0);
        double ph_b = 2 * LDT_PI * c.fref * D * expm1(c.omega * 8.0);
        CHECK(fabs((ph_b - ph_a) / (2 * LDT_PI * 16) / c.fref - 1) < 1e-4,
              "omega=%+.0e: mean frequency around tc = %.6f (fref %.3f)", c.omega,
              (ph_b - ph_a) / (2 * LDT_PI * 16), c.fref);
        double e = 0;
        for (size_t i = 0; i < N; i++) e += x[i] * x[i];
        double T = log(c.fhi / c.flo) / fabs(c.omega);
        CHECK(fabs(e / (0.5 * T) - 1) < 0.01, "omega=%+.0e: energy %.1f, a^2 T/2 = %.1f",
              c.omega, e, 0.5 * T);
    }

    SECTION("chirp spectrum: |X(nu)|^2 = a^2 / (4 |omega| nu) for constant amplitude");
    for (int beta = 1; beta >= 0; beta--) {
        ldt_chirp c = {.omega = -4e-4, .tc = 60000, .fref = 0.1, .flo = 0.01, .fhi = 0.48,
                       .amp = 1, .beta = beta, .edge = 0.2};
        memset(x, 0, N * sizeof *x);
        ldt_add_chirp(x, N, &c, NULL);
        for (size_t i = 0; i < N; i++) { X[i].re = x[i]; X[i].im = 0; }
        ldt_fft(X, N, 0);
        for (size_t k = 0; k < N; k++) pw[k] = X[k].re * X[k].re + X[k].im * X[k].im;
        double slope = loglog_slope(pw, N, 0.02, 0.40);
        CHECK(fabs(slope + beta) < 0.02, "beta=%d (%s chirp): spectral slope %.4f (want %d)", beta,
              beta ? "pink" : "white", slope, -beta);
        /* absolute level, averaged over third-octave-ish bands */
        double worst = 0;
        for (double f = 0.025; f < 0.35; f *= 1.26) {
            double s = 0, cnt = 0;
            for (size_t k = (size_t)(f * N); k < (size_t)(f * 1.26 * N); k++) {
                double nu = (double)k / (double)N;
                double pred = (beta ? 1.0 : nu / c.fref) / (4 * fabs(c.omega) * nu);
                s += pw[k] / pred; cnt += 1;
            }
            if (fabs(s / cnt - 1) > worst) worst = fabs(s / cnt - 1);
        }
        CHECK(worst < 0.01, "beta=%d: band-averaged level within %.2f%% of the stationary-phase value",
              beta, 100 * worst);
    }

    SECTION("coloured noise generator");
    {
        size_t seg = 1024;
        double *psd = tb_alloc(seg / 2 + 1, sizeof *psd), *full = tb_alloc(seg, sizeof *full);
        for (int alpha = 0; alpha <= 2; alpha++) {
            memset(x, 0, N * sizeof *x);
            ldt_add_colored(x, N, 3.0, alpha, &r);
            double v = 0;
            for (size_t i = 0; i < N; i++) v += x[i] * x[i];
            ldt_psd_welch(x, N, seg, 0, psd);
            for (size_t k = 0; k <= seg / 2; k++) full[k] = psd[k];
            double slope = loglog_slope(full, seg, 0.02, 0.45);
            CHECK(fabs(slope + alpha) < 0.05 && fabs(v / (double)N / 9.0 - 1) < 1e-9,
                  "alpha=%d: PSD slope %.3f, variance %.4f (want 9)", alpha, slope, v / (double)N);
        }
        free(psd); free(full);
    }
    free(x); free(pw); free(X);
    return tb_done("tb_synth");
}
