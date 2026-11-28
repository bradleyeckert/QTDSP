/* tb_semicoherent -- stage 7: what the sub-band count L buys.
 *
 * L = 1 integrates the whole chirp coherently: best sensitivity, but only if
 * the chirp really is one phase-continuous exponential.  L > 1 integrates
 * coherently inside each sub-band and adds powers across sub-bands, like the
 * original algorithm's sum over overlapping FFT blocks.  That tolerates
 * phase wander and rate drift at a cost in sensitivity.
 *
 * Significance is compared as -log10(p) for one cell, which accounts for the
 * extra degrees of freedom of larger L.
 */
#include "tb.h"

#define NL 4
static const int Ls[NL] = {1, 4, 16, 64};

/* mean single-cell significance at the chirp, over trials */
static void trial_set(const char *label, double amp, double jitter, double accel,
                      double omega_err, int trials, double out[NL], uint64_t seed)
{
    size_t n = 1 << 15;
    double *x = tb_alloc(n, sizeof *x);
    ldt_rng r;
    ldt_rng_seed(&r, seed);
    double om = -5e-4;
    for (int l = 0; l < NL; l++) out[l] = 0;
    for (int t = 0; t < trials; t++) {
        ldt_chirp c = {.omega = om, .tc = 16000, .fref = 0.15, .flo = 0.02, .fhi = 0.45,
                       .amp = amp, .beta = 1, .edge = 0.1, .jitter = jitter, .accel = accel,
                       .phase0 = 2 * LDT_PI * ldt_rng_uniform(&r)};
        memset(x, 0, n * sizeof *x);
        ldt_add_white(x, n, 1.0, &r);
        ldt_add_chirp(x, n, &c, &r);
        for (int l = 0; l < NL; l++) {
            ldt_config cfg = ldt_config_default();
            cfg.whiten_seg = 0;
            cfg.nsub = Ls[l];
            ldt_plan *p = ldt_plan_create(x, n, &cfg);
            size_t M = ldt_plan_nout(p);
            double dt = ldt_plan_dt(p), *pw = tb_alloc(M, sizeof *pw), best = 0;
            ldt_dedisperse(p, 1.0 / (1.0 / om + omega_err), pw, NULL);
            /* the chirp is known to be near tc; search +-600 samples so that
             * model error which moves the peak is not counted as a miss */
            double tcp = c.tc + log(ldt_plan_fref(p) / c.fref) / om;
            for (size_t m = (size_t)((tcp - 600) / dt); m <= (size_t)((tcp + 600) / dt); m++)
                if (pw[m] > best) best = pw[m];
            out[l] += ldt_log10p(Ls[l], best) / trials;
            free(pw);
            ldt_plan_free(p);
        }
    }
    printf("         %-34s", label);
    for (int l = 0; l < NL; l++) printf("  L=%-2d %6.1f", Ls[l], out[l]);
    printf("\n");
    free(x);
}

int main(void)
{
    double s[NL];
    int trials = 60;
    double amp = 0.16;      /* input SNR -18.9 dB */

    SECTION("mean -log10(p) at the chirp, input SNR -18.9 dB, 60 trials each");
    trial_set("noise only (search floor)", 0.0, 0, 0, 0, trials, s, 1);
    double floor1 = s[0], floor64 = s[3];

    trial_set("ideal exponential chirp", amp, 0, 0, 0, trials, s, 2);
    CHECK(s[0] > s[1] && s[1] > s[2] && s[2] > s[3] && s[0] > floor1 + 10,
          "ideal chirp: coherent wins, significance falls monotonically with L");
    double ideal1 = s[0], ideal16 = s[2];

    /* phase random walk: 0.06 rad/sqrt(sample) is 4.7 rad rms over the
     * 6227-sample chirp but only 1.2 rad over one of 16 sub-bands */
    trial_set("phase wander 0.06 rad/sqrt(sample)", amp, 0.06, 0, 0, trials, s, 3);
    CHECK(s[0] < 0.6 * ideal1 && s[2] > 0.85 * ideal16 && (s[1] > s[0] || s[2] > s[0]),
          "phase wander: L=1 keeps %.0f%% of its significance, L=16 keeps %.0f%%; best L is no longer 1",
          100 * s[0] / ideal1, 100 * s[2] / ideal16);

    /* drifting rate: ln f is slightly parabolic in time, the "sloped lines"
     * the paper reports seeing in EEG spectrograms */
    trial_set("rate drift (accel = 4e-9 /sample^2)", amp, 0, 4e-9, 0, trials, s, 4);
    CHECK(s[2] > s[0] + 2 && s[2] > 0.85 * ideal16,
          "rate drift: L=16 is unaffected (%.1f), L=1 loses most of its significance (%.1f)", s[2], s[0]);

    /* trial rate off by 20 samples/e-fold (1%) */
    trial_set("trial D off by 1%", amp, 0, 0, 20.0, trials, s, 5);
    CHECK(s[2] > s[0] + 1.5, "1%% rate error: L=1 drops to %.1f (floor %.1f), L=16 keeps %.1f", s[0], floor1, s[2]);
    CHECK(floor64 < 3.5 && floor1 < 3.5, "noise-only floors are comparable across L (%.1f, %.1f)", floor1, floor64);

    return tb_done("tb_semicoherent");
}
