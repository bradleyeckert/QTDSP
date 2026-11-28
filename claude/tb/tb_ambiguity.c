/* tb_ambiguity -- stage 6: how finely must the chirp rate be searched?
 *
 * A trial dispersion that is off by dD leaves a residual group delay
 * dD * ln(nu/fref) across the band, which smears the compressed pulse.
 * ldt_dstep() predicts the spacing of trial D values for a given worst-case
 * loss; this testbench measures the real loss at that spacing, shows how the
 * resolution relaxes as the band is split into L sub-bands, and shows why
 * the reference frequency is chosen the way it is (the README's "slope").
 */
#include "tb.h"

static double peak_at(ldt_plan *p, double D, double *pw, double *pos)
{
    size_t M = ldt_plan_nout(p);
    double val;
    ldt_dedisperse(p, 1.0 / D, pw, NULL);
    tb_peak(pw, 0, M - 1, pos, &val);
    if (pos) *pos *= ldt_plan_dt(p);
    return val;
}

int main(void)
{
    size_t N = 1 << 17;
    double *x = tb_alloc(N, sizeof *x), *pw = tb_alloc(N, sizeof *pw);
    ldt_config cfg = ldt_config_default();
    cfg.whiten_seg = 0;
    double om = -5e-4, D0 = 1.0 / om;
    ldt_chirp c = {.omega = om, .tc = 60000, .fref = 0.1, .flo = cfg.flo, .fhi = cfg.fhi,
                   .amp = 1, .beta = 1, .edge = cfg.edge};
    ldt_add_chirp(x, N, &c, NULL);

    SECTION("loss at half the recommended spacing (design: 1 dB)");
    double width1 = 0;
    for (int L = 1; L <= 64; L *= 4) {
        cfg.nsub = L; cfg.fref = 0;
        ldt_plan *p = ldt_plan_create(x, N, &cfg);
        double step = ldt_dstep(p, 1.0);
        double t0, t1, tm;
        double v0 = peak_at(p, D0, pw, &t0);
        double vp = peak_at(p, D0 + 0.5 * step, pw, &t1);
        double vm = peak_at(p, D0 - 0.5 * step, pw, &tm);
        double loss = -10 * log10(0.5 * (vp + vm) / v0);
        /* half-power full width of the response in D */
        double lo = 0, hi = 64 * step;
        for (int it = 0; it < 30; it++) {
            double mid = 0.5 * (lo + hi);
            if (peak_at(p, D0 + mid, pw, NULL) > 0.5 * v0) lo = mid; else hi = mid;
        }
        double width = 2 * lo;
        if (L == 1) width1 = width;
        double fwhm = 2.3548 * ldt_pulse_rms(p);
        CHECK(loss < 1.15 && loss > 0.5,
              "L=%2d: step %.3f samples/e-fold, measured loss %.2f dB, -3 dB width %.2f (%.1fx L=1)", L,
              step, loss, width, width / (width1 > 0 ? width1 : width));
        CHECK(fabs(t1 - t0) < 0.15 * fwhm && fabs(tm - t0) < 0.15 * fwhm,
              "L=%2d: peak time moves %+.2f / %+.2f samples at +-half step; pulse is %.1f wide (fref = %.4f)",
              L, t1 - t0, tm - t0, fwhm, ldt_plan_fref(p));
        /* in the original code's units R = N/D, so dR = R * dD / D.  For
         * R = -0.5 with N = 4096, D = -8192 samples per e-fold. */
        NOTE("       at R = -0.5, N = 4096 this spacing is %.1e in R: %.0f trials span R = 0.4..0.6", 
             0.5 * step / 8192.0, (4096 / 0.4 - 4096 / 0.6) / step);
        ldt_plan_free(p);
    }

    SECTION("why fref matters: time shift of the peak per unit error in D");
    {
        cfg.nsub = 1;
        double frefs[3] = {0.0, cfg.fhi, cfg.flo};
        const char *names[3] = {"auto (decoupled)", "top of band", "bottom of band"};
        double slopes[3];
        for (int i = 0; i < 3; i++) {
            cfg.fref = frefs[i];
            ldt_plan *p = ldt_plan_create(x, N, &cfg);
            double step = ldt_dstep(p, 1.0), ta, tb;
            peak_at(p, D0 - 0.5 * step, pw, &ta);
            peak_at(p, D0 + 0.5 * step, pw, &tb);
            slopes[i] = (tb - ta) / step;
            NOTE("fref %-17s = %.4f: d(peak time)/dD = %+.3f", names[i], ldt_plan_fref(p), slopes[i]);
            ldt_plan_free(p);
        }
        cfg.fref = 0;
        ldt_plan *p = ldt_plan_create(x, N, &cfg);
        double fa = ldt_plan_fref(p);
        ldt_plan_free(p);
        CHECK(fabs(slopes[0]) < 0.1, "auto fref: peak time barely responds to a D error (%+.3f)", slopes[0]);
        CHECK(fabs(slopes[1]) > 10 * fabs(slopes[0]) && fabs(slopes[2]) > 10 * fabs(slopes[0]),
              "referencing to a band edge tilts the ridge (%+.2f, %+.2f): the sloped image", slopes[1], slopes[2]);
        CHECK(fabs(slopes[1] - slopes[0] - log(cfg.fhi / fa)) < 0.03 &&
              fabs(slopes[2] - slopes[0] - log(cfg.flo / fa)) < 0.03,
              "extra tilt equals ln(fref/fref_auto): predicted %+.3f, %+.3f", log(cfg.fhi / fa), log(cfg.flo / fa));
    }
    free(x); free(pw);
    return tb_done("tb_ambiguity");
}
