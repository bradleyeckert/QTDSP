/* tb_dedisp -- stage 4: coherent dedispersion (pulse compression).
 *
 * Checks, for both chirp directions and a 20:1 range of rates:
 *   - the peak lands at tc, the time the chirp crosses fref (registration);
 *   - its height is the matched-filter value a^2/(4 |omega| sigma^2) * ln-bandwidth;
 *   - its width is what the weights predict;
 *   - in noise, the mean peak is 1 + d^2 as theory says.
 */
#include "tb.h"

/* integral of fade(nu)^2 d(ln nu): ln(fhi/flo) minus 5/8 of each edge */
static double eff_logband(double flo, double fhi, double edge)
{
    return log(fhi / flo) - 2.0 * edge * (1.0 - 3.0 / 8.0);
}

int main(void)
{
    size_t N = 1 << 17;
    double *x = tb_alloc(N, sizeof *x);
    ldt_config cfg = ldt_config_default();
    cfg.whiten_seg = 0;            /* known unit-variance white noise */
    cfg.noise_var = 1.0;
    double omegas[] = {-2e-3, -5e-4, -1e-4, 1e-4, 5e-4, 2e-3};
    size_t nom = sizeof omegas / sizeof *omegas;

    SECTION("noise-free chirp: peak position and height (L = 1)");
    double fwhm_seen = 0;
    for (size_t t = 0; t < nom; t++) {
        ldt_chirp c = {.omega = omegas[t], .tc = 60000.37, .fref = 0.1, .flo = cfg.flo,
                       .fhi = cfg.fhi, .amp = 1, .beta = 1, .edge = cfg.edge, .phase0 = 1.0};
        cfg.fref = 0.1;            /* same reference as the generator */
        memset(x, 0, N * sizeof *x);
        ldt_add_chirp(x, N, &c, NULL);
        ldt_plan *p = ldt_plan_create(x, N, &cfg);
        size_t M = ldt_plan_nout(p);
        double dt = ldt_plan_dt(p);
        double *pw = tb_alloc(M, sizeof *pw);
        ldt_dedisperse(p, c.omega, pw, NULL);
        double pos, val;
        tb_peak(pw, 0, M - 1, &pos, &val);
        double pred = eff_logband(cfg.flo, cfg.fhi, cfg.edge) / (4.0 * fabs(c.omega));
        CHECK(fabs(pos * dt - c.tc) < 0.05 && fabs(val / pred - 1) < 0.02,
              "omega=%+.0e: peak at %.3f (tc %.2f), height %.1f vs predicted %.1f (%+.2f%%)",
              c.omega, pos * dt, c.tc, val, pred, 100 * (val / pred - 1));
        /* half-power width against the Gaussian estimate from the weights */
        size_t m = (size_t)(pos + 0.5), a = m, b = m;
        while (a > 0 && pw[a] > 0.5 * val) a--;
        while (b < M - 1 && pw[b] > 0.5 * val) b++;
        double wl = (double)a + (0.5 * val - pw[a]) / (pw[a + 1] - pw[a]);
        double wr = (double)b - (0.5 * val - pw[b]) / (pw[b - 1] - pw[b]);
        double fwhm = (wr - wl) * dt, fw_pred = 2.3548 * ldt_pulse_rms(p);
        if (t == 0 || t == nom - 1)
            CHECK(fabs(fwhm / fw_pred - 1) < 0.25, "omega=%+.0e: half-power width %.2f samples, predicted %.2f",
                  c.omega, fwhm, fw_pred);
        fwhm_seen = fwhm;
        free(pw);
        ldt_plan_free(p);
    }
    NOTE("chirps lasting %.0f to %.0f samples all compress to a pulse %.2f samples wide",
         log(cfg.fhi / cfg.flo) / 2e-3, log(cfg.fhi / cfg.flo) / 1e-4, fwhm_seen);

    SECTION("registration when the plan picks its own fref");
    {
        cfg.fref = 0.0;
        double first = 0;
        for (size_t t = 0; t < nom; t++) {
            /* generator referenced to an arbitrary frequency; the plan's
             * peak must appear where the chirp crosses the PLAN's fref */
            ldt_chirp c = {.omega = omegas[t], .tc = 60000.37, .fref = 0.2, .flo = cfg.flo,
                           .fhi = cfg.fhi, .amp = 1, .beta = 1, .edge = cfg.edge};
            memset(x, 0, N * sizeof *x);
            ldt_add_chirp(x, N, &c, NULL);
            ldt_plan *p = ldt_plan_create(x, N, &cfg);
            size_t M = ldt_plan_nout(p);
            double *pw = tb_alloc(M, sizeof *pw);
            ldt_dedisperse(p, c.omega, pw, NULL);
            double pos;
            tb_peak(pw, 0, M - 1, &pos, NULL);
            double want = c.tc + log(ldt_plan_fref(p) / c.fref) / c.omega;
            if (t == 0) first = ldt_plan_fref(p);
            CHECK(fabs(pos * ldt_plan_dt(p) - want) < 0.05 && ldt_plan_fref(p) == first,
                  "omega=%+.0e: peak %.3f, chirp crosses fref=%.4f at %.3f", c.omega,
                  pos * ldt_plan_dt(p), ldt_plan_fref(p), want);
            free(pw);
            ldt_plan_free(p);
        }
    }

    SECTION("sub-banded output (L = 4, 16): same position, same total height");
    for (int L = 4; L <= 16; L *= 4) {
        cfg.fref = 0.1; cfg.nsub = L;
        ldt_chirp c = {.omega = -5e-4, .tc = 60000.37, .fref = 0.1, .flo = cfg.flo,
                       .fhi = cfg.fhi, .amp = 1, .beta = 1, .edge = cfg.edge};
        memset(x, 0, N * sizeof *x);
        ldt_add_chirp(x, N, &c, NULL);
        ldt_plan *p = ldt_plan_create(x, N, &cfg);
        size_t M = ldt_plan_nout(p);
        double *pw = tb_alloc(M, sizeof *pw);
        ldt_dedisperse(p, c.omega, pw, NULL);
        double pos, val, dt = ldt_plan_dt(p);
        tb_peak(pw, 0, M - 1, &pos, &val);
        double pred = eff_logband(cfg.flo, cfg.fhi, cfg.edge) / (4.0 * fabs(c.omega));
        CHECK(fabs(pos * dt - c.tc) < 0.1 * dt + 0.05 && fabs(val / pred - 1) < 0.03,
              "L=%2d: %zu outputs (dt=%.0f), peak at %.2f, height %.1f vs %.1f", L, M, dt,
              pos * dt, val, pred);
        free(pw);
        ldt_plan_free(p);
    }
    cfg.nsub = 1;

    SECTION("in noise: mean peak = 1 + d^2 (400 trials, d^2 = 25)");
    {
        size_t n = 1 << 15;
        double om = -5e-4, d2 = 25.0;
        double amp = sqrt(d2 * 4.0 * fabs(om) / eff_logband(cfg.flo, cfg.fhi, cfg.edge));
        ldt_rng r;
        ldt_rng_seed(&r, 3);
        double s = 0, s2 = 0, snr_in = 10 * log10(0.5 * amp * amp);
        int trials = 400;
        for (int t = 0; t < trials; t++) {
            ldt_chirp c = {.omega = om, .tc = 16000, .fref = 0.1, .flo = cfg.flo, .fhi = cfg.fhi,
                           .amp = amp, .beta = 1, .edge = cfg.edge,
                           .phase0 = 2 * LDT_PI * ldt_rng_uniform(&r)};
            memset(x, 0, n * sizeof *x);
            ldt_add_white(x, n, 1.0, &r);
            ldt_add_chirp(x, n, &c, NULL);
            ldt_plan *p = ldt_plan_create(x, n, &cfg);
            double *pw = tb_alloc(ldt_plan_nout(p), sizeof *pw);
            ldt_dedisperse(p, om, pw, NULL);
            double v = pw[(size_t)(c.tc / ldt_plan_dt(p) + 0.5)];
            s += v; s2 += v * v;
            free(pw);
            ldt_plan_free(p);
        }
        double mean = s / trials, sd = sqrt(s2 / trials - mean * mean);
        double se = sqrt((1 + 2 * d2) / trials);
        CHECK(fabs(mean - (1 + d2)) < 3 * se, "input SNR %.1f dB: mean %.2f (theory %.2f +- %.2f), sd %.2f (theory %.2f)",
              snr_in, mean, 1 + d2, se, sd, sqrt(1 + 2 * d2));
        NOTE("processing gain = %.1f dB over %.0f samples of chirp", 10 * log10(d2) - snr_in,
             log(cfg.fhi / cfg.flo) / fabs(om));
    }
    free(x);
    return tb_done("tb_dedisp");
}
