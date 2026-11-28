/* tb_null -- stage 5: what the detector says when there is nothing there.
 *
 * A detection claim is only as good as the null distribution behind it.
 * With whitening on, the output power in noise alone should follow a unit
 * exponential (Gamma(L,1) for L sub-bands) whatever the colour of the
 * noise, and whether or not there are strong tones in it.
 */
#include "tb.h"

static void run(const char *label, const double *x, size_t n, int L, double tol)
{
    ldt_config cfg = ldt_config_default();
    cfg.nsub = L;
    ldt_plan *p = ldt_plan_create(x, n, &cfg);
    size_t M = ldt_plan_nout(p);
    double dt = ldt_plan_dt(p);
    double *pw = tb_alloc(M, sizeof *pw);
    double omegas[] = {-2e-3, -7e-4, -2.5e-4, 2.5e-4, 7e-4, 2e-3};
    double s = 0, s2 = 0, cnt = 0, c2 = 0, c3 = 0, c4 = 0;
    for (size_t t = 0; t < sizeof omegas / sizeof *omegas; t++) {
        double ta, tb;
        ldt_valid_range(p, omegas[t], &ta, &tb);
        ldt_dedisperse(p, omegas[t], pw, NULL);
        for (size_t m = (size_t)ceil(ta / dt); m <= (size_t)floor(tb / dt); m++) {
            double v = pw[m], lp = ldt_log10p(L, v);
            s += v; s2 += v * v; cnt += 1;
            if (lp > 2) c2 += 1;
            if (lp > 3) c3 += 1;
            if (lp > 4) c4 += 1;
        }
    }
    double mean = s / cnt, var = s2 / cnt - mean * mean;
    CHECK(fabs(mean / L - 1) < tol && fabs(var / L - 1) < 3 * tol,
          "%s L=%d: mean %.4f, variance %.4f (theory %d, %d) over %.0f cells", label, L, mean, var, L, L, cnt);
    CHECK(fabs(c2 / cnt / 1e-2 - 1) < 0.15 && fabs(c3 / cnt / 1e-3 - 1) < 0.35,
          "%s L=%d: tail P(p<1e-2) = %.2e, P(p<1e-3) = %.2e, P(p<1e-4) = %.1e", label, L, c2 / cnt,
          c3 / cnt, c4 / cnt);
    free(pw);
    ldt_plan_free(p);
}

int main(void)
{
    size_t N = 1 << 19;
    double *x = tb_alloc(N, sizeof *x);
    ldt_rng r;
    ldt_rng_seed(&r, 5);

    SECTION("white noise, sigma = 3 (the detector is not told sigma)");
    ldt_add_white(x, N, 3.0, &r);
    run("white", x, N, 1, 0.03);
    run("white", x, N, 4, 0.03);

    SECTION("record length not a power of two (300001 samples, zero-padded FFT)");
    run("white", x, 300001, 1, 0.03);

    SECTION("pink noise (1/f)");
    memset(x, 0, N * sizeof *x);
    ldt_add_colored(x, N, 1.0, 1.0, &r);
    run("pink ", x, N, 1, 0.03);
    run("pink ", x, N, 8, 0.03);

    SECTION("brown noise (1/f^2) plus two tones 30 dB above it");
    memset(x, 0, N * sizeof *x);
    ldt_add_colored(x, N, 1.0, 2.0, &r);
    for (size_t i = 0; i < N; i++)
        x[i] += 30.0 * cos(2 * LDT_PI * 0.0601 * (double)i) + 30.0 * cos(2 * LDT_PI * 0.25 * (double)i + 1);
    run("brown+tones", x, N, 1, 0.05);
    run("brown+tones", x, N, 4, 0.05);

    SECTION("the same data WITHOUT whitening, for contrast");
    {
        ldt_config cfg = ldt_config_default();
        cfg.whiten_seg = 0;
        double v = 0;
        for (size_t i = 0; i < N; i++) v += x[i] * x[i];
        cfg.noise_var = v / (double)N;
        ldt_plan *p = ldt_plan_create(x, N, &cfg);
        size_t M = ldt_plan_nout(p);
        double *pw = tb_alloc(M, sizeof *pw), ta, tb, s = 0, s2 = 0, cnt = 0;
        ldt_valid_range(p, -7e-4, &ta, &tb);
        ldt_dedisperse(p, -7e-4, pw, NULL);
        for (size_t m = (size_t)ceil(ta); m <= (size_t)floor(tb); m++) { s += pw[m]; s2 += pw[m] * pw[m]; cnt += 1; }
        double mean = s / cnt, var = s2 / cnt - mean * mean;
        NOTE("mean %.3f, variance %.3f -- not a unit exponential; thresholds would be meaningless", mean, var);
        CHECK(fabs(var / (mean * mean) - 1) > 0.2 || fabs(mean - 1) > 0.2, "unwhitened statistic is miscalibrated, as expected");
        free(pw);
        ldt_plan_free(p);
    }
    free(x);
    return tb_done("tb_null");
}
