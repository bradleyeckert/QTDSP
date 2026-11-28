/* tb_roundtrip -- stage 8: modulator and demodulator as an exact pair.
 *
 * Dispersion is an all-pass operation, so it is unitary on the band: it can
 * be undone exactly.  This replaces the paper's separate modulator design
 * (which discards phase and cannot be inverted) with the same kernel run
 * backwards.
 */
#include "tb.h"

int main(void)
{
    size_t N = 1 << 15;
    double *x = tb_alloc(N, sizeof *x), *y = tb_alloc(N, sizeof *y), *z = tb_alloc(N, sizeof *z);
    double *ref = tb_alloc(N, sizeof *ref);
    ldt_cpx *a = tb_alloc(N, sizeof *a);
    double om = -6e-4, fref = 0.15, flo = 0.02, fhi = 0.45, edge = 0.1;
    ldt_rng r;
    ldt_rng_seed(&r, 9);

    SECTION("symbols -> chirps -> symbols");
    /* a sparse train of signed impulses ("symbols") */
    int nsym = 12;
    size_t pos[12];
    double val[12];
    for (int i = 0; i < nsym; i++) {
        pos[i] = 6000 + (size_t)i * 1700 + (size_t)(ldt_rng_uniform(&r) * 400);
        val[i] = (ldt_rng_uniform(&r) < 0.5 ? -1.0 : 1.0) * (1.0 + ldt_rng_uniform(&r));
        x[pos[i]] = val[i];
    }
    ldt_allpass(x, y, N, om, fref, flo, fhi, edge, +1);     /* modulate   */
    ldt_allpass(y, z, N, om, fref, flo, fhi, edge, -1);     /* demodulate */

    /* reference: the impulses through the same band-pass, no dispersion */
    for (size_t i = 0; i < N; i++) { a[i].re = x[i]; a[i].im = 0; }
    ldt_fft(a, N, 0);
    for (size_t k = 0; k <= N / 2; k++) {
        double nu = (double)k / (double)N, g = 0;
        if (nu >= flo && nu <= fhi) {
            g = 1;
            double u = log(nu / flo), v = log(fhi / nu);
            if (u < edge) g *= pow(sin(0.5 * LDT_PI * u / edge), 2);
            if (v < edge) g *= pow(sin(0.5 * LDT_PI * v / edge), 2);
        }
        a[k].re *= g; a[k].im *= g;
        if (k && k < N / 2) { a[N - k].re *= g; a[N - k].im *= g; }
    }
    ldt_fft(a, N, 1);
    double err = 0, en = 0, ymax = 0, yrms = 0, zmax = 0;
    for (size_t i = 0; i < N; i++) {
        ref[i] = a[i].re / (double)N;
        err += pow(z[i] - ref[i], 2); en += ref[i] * ref[i];
        yrms += y[i] * y[i];
        if (fabs(y[i]) > ymax) ymax = fabs(y[i]);
        if (fabs(z[i]) > zmax) zmax = fabs(z[i]);
    }
    yrms = sqrt(yrms / (double)N);
    CHECK(sqrt(err / en) < 1e-10, "demod(mod(x)) equals band-passed x: relative error %.1e", sqrt(err / en));
    int good = 0;
    for (int i = 0; i < nsym; i++) {
        /* each symbol's sign and size survive (band-pass gain = 2 * bandwidth) */
        double gain = 0;
        for (size_t k = 1; k < N / 2; k++) {
            double nu = (double)k / (double)N;
            if (nu < flo || nu > fhi) continue;
            double g = 1, u = log(nu / flo), v = log(fhi / nu);
            if (u < edge) g *= pow(sin(0.5 * LDT_PI * u / edge), 2);
            if (v < edge) g *= pow(sin(0.5 * LDT_PI * v / edge), 2);
            gain += 2 * g / (double)N;
        }
        /* 1% slack: the other symbols' band-pass sidelobes reach this far */
        if (fabs(z[pos[i]] / (val[i] * gain) - 1) < 0.01) good++;
    }
    CHECK(good == nsym, "%d of %d symbols recovered with correct sign and amplitude", good, nsym);
    NOTE("on the wire: peak/rms = %.1f (impulses: %.0f) -- the modulated signal looks like noise", ymax / yrms,
         zmax / sqrt(en / (double)N));

    SECTION("unitarity: energy in equals energy out (rectangular band)");
    {
        for (size_t i = 0; i < N; i++) x[i] = ldt_rng_gauss(&r);
        /* band-limit x first, then disperse: energy must not change */
        ldt_allpass(x, y, N, 1e9, fref, flo, fhi, 0.0, +1);   /* omega -> inf: D = 0, pure band-pass */
        ldt_allpass(y, z, N, om, fref, flo, fhi, 0.0, +1);
        double e1 = 0, e2 = 0;
        for (size_t i = 0; i < N; i++) { e1 += y[i] * y[i]; e2 += z[i] * z[i]; }
        CHECK(fabs(e2 / e1 - 1) < 1e-12, "energy ratio - 1 = %.1e", e2 / e1 - 1);
    }

    SECTION("a dispersed impulse IS the time-domain chirp of synth.c");
    for (int sign = -1; sign <= 1; sign += 2) {
        double w = sign * 6e-4;
        memset(x, 0, N * sizeof *x);
        memset(ref, 0, N * sizeof *ref);
        x[16000] = 1.0;
        ldt_allpass(x, y, N, w, fref, flo, fhi, 0.3, +1);
        /* unit impulse has unit spectrum, so the chirp has A(nu) = 2 sqrt(|omega| nu):
         * a "white" chirp (beta = 0) with phase -sgn(omega) pi/4.  The all-pass applies
         * sqrt(fade); the generator's fade over the same edge is sin^2, so square-root it
         * by comparing shapes only over the flat part of the band. */
        ldt_chirp c = {.omega = w, .tc = 16000, .fref = fref, .flo = flo, .fhi = fhi,
                       .amp = 2 * sqrt(fabs(w) * fref), .beta = 0, .phase0 = -sign * LDT_PI / 4};
        ldt_add_chirp(ref, N, &c, NULL);
        double D = 1.0 / w;
        double ta = 16000 + D * log(flo * exp(0.35) / fref), tb = 16000 + D * log(fhi * exp(-0.35) / fref);
        if (ta > tb) { double t = ta; ta = tb; tb = t; }
        double sxy = 0, sxx = 0, syy = 0;
        for (size_t i = (size_t)ta; i <= (size_t)tb; i++) {
            sxy += y[i] * ref[i]; sxx += y[i] * y[i]; syy += ref[i] * ref[i];
        }
        CHECK(sxy / sqrt(sxx * syy) > 0.999 && fabs(sqrt(sxx / syy) - 1) < 0.01,
              "omega=%+.0e: waveform correlation %.5f, amplitude ratio %.4f", w, sxy / sqrt(sxx * syy),
              sqrt(sxx / syy));
    }
    free(x); free(y); free(z); free(ref); free(a);
    return tb_done("tb_roundtrip");
}
