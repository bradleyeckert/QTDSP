/* tb_audio -- the pieces behind apps/ldt_disperse: the any-length all-pass
 * and the WAV reader/writer. */
#include "tb.h"

int main(void)
{
    ldt_rng r;
    ldt_rng_seed(&r, 17);
    /* audio-like settings: 44.1 kHz, 50 Hz - 19.8 kHz, 1 kHz reference */
    double fs = 44100, flo = 50 / fs, fhi = 0.45, fref = 1000 / fs, edge = 0.1;

    SECTION("block-by-block all-pass equals the single-FFT one");
    for (int k = 0; k < 2; k++) {
        double omega = (k ? 40.0 : -15.0) / fs;
        size_t N = 1 << 18;
        double *x = tb_alloc(N, sizeof *x), *y1 = tb_alloc(N, sizeof *y1), *y2 = tb_alloc(N, sizeof *y2);
        /* activity only in the middle, so the single FFT's wrap-around is idle */
        for (size_t i = 3 * N / 8; i < 5 * N / 8; i++) x[i] = ldt_rng_gauss(&r);
        ldt_allpass(x, y1, N, omega, fref, flo, fhi, edge, +1);
        ldt_allpass_long(x, y2, N, omega, fref, flo, fhi, edge, +1);
        double err = 0, en = 0;
        for (size_t i = 0; i < N; i++) { err += pow(y1[i] - y2[i], 2); en += y1[i] * y1[i]; }
        double early, late;
        ldt_allpass_span(omega, fref, flo, fhi, +1, &early, &late);
        CHECK(sqrt(err / en) < 1e-4, "%+.0f e-folds/s (sweep %.0f samples): relative difference %.1e (%.0f dB)",
              omega * fs, late - early, sqrt(err / en), 20 * log10(sqrt(err / en)));
        free(x); free(y1); free(y2);
    }

    SECTION("a click becomes the exponential chirp, at a length that is not a power of two");
    for (int sign = -1; sign <= 1; sign += 2) {
        size_t n = 100003;
        double omega = sign * 20.0 / fs, *x = tb_alloc(n, sizeof *x), *y = tb_alloc(n, sizeof *y);
        double *ref = tb_alloc(n, sizeof *ref);
        x[50000] = 1.0;
        ldt_allpass_long(x, y, n, omega, fref, flo, fhi, 0.3, +1);
        ldt_chirp c = {.omega = omega, .tc = 50000, .fref = fref, .flo = flo, .fhi = fhi,
                       .amp = 2 * sqrt(fabs(omega) * fref), .beta = 0, .phase0 = -sign * LDT_PI / 4};
        ldt_add_chirp(ref, n, &c, NULL);
        double D = 1.0 / omega, ta = 50000 + D * log(flo * exp(0.35) / fref), tb = 50000 + D * log(fhi * exp(-0.35) / fref);
        if (ta > tb) { double t = ta; ta = tb; tb = t; }
        double sxy = 0, sxx = 0, syy = 0;
        for (size_t i = (size_t)ta; i <= (size_t)tb; i++) { sxy += y[i] * ref[i]; sxx += y[i] * y[i]; syy += ref[i] * ref[i]; }
        CHECK(sxy / sqrt(sxx * syy) > 0.99 && fabs(sqrt(sxx / syy) - 1) < 0.02,
              "%+.0f e-folds/s: correlation with the sample-by-sample chirp %.4f, amplitude ratio %.3f",
              omega * fs, sxy / sqrt(sxx * syy), sqrt(sxx / syy));
        free(x); free(y); free(ref);
    }

    SECTION("forward then undo returns the (band-limited) input");
    {
        size_t n = 150001, pad = 30000, m = n + 2 * pad;
        double omega = -15.0 / fs;
        double *x = tb_alloc(m, sizeof *x), *y = tb_alloc(m, sizeof *y), *z = tb_alloc(m, sizeof *z);
        double *bp = tb_alloc(m, sizeof *bp), *t = tb_alloc(m, sizeof *t);
        for (size_t i = pad; i < pad + n; i++) x[i] = ldt_rng_gauss(&r);
        ldt_allpass_long(x, y, m, omega, fref, flo, fhi, edge, +1);
        ldt_allpass_long(y, z, m, omega, fref, flo, fhi, edge, -1);
        /* reference: the band-pass alone, i.e. the same kernel with no dispersion, twice */
        ldt_allpass_long(x, t, m, 1e9, fref, flo, fhi, edge, +1);
        ldt_allpass_long(t, bp, m, 1e9, fref, flo, fhi, edge, +1);
        double err = 0, en = 0, ex = 0, cy = 0, cx = 0;
        for (size_t i = pad; i < pad + n; i++) {
            err += pow(z[i] - bp[i], 2); en += bp[i] * bp[i]; ex += x[i] * x[i];
        }
        for (size_t i = 0; i < m; i++) { if (fabs(y[i]) > cy) cy = fabs(y[i]); if (fabs(x[i]) > cx) cx = fabs(x[i]); }
        CHECK(sqrt(err / en) < 1e-4, "relative error %.1e (%.0f dB); band holds %.1f%% of white-noise energy",
              sqrt(err / en), 20 * log10(sqrt(err / en)), 100 * en / ex);
        free(x); free(y); free(z); free(bp); free(t);
    }

    SECTION("WAV files");
    {
        ldt_wav w = {48000, 2, 5000, tb_alloc(10000, sizeof(double))}, a, b;
        for (size_t i = 0; i < 10000; i++) w.data[i] = 0.9 * (2 * ldt_rng_uniform(&r) - 1);
        const char *p16 = "tb_audio_16.wav", *p32 = "tb_audio_f32.wav";
        int ok = !ldt_wav_write(p16, &w, 0) && !ldt_wav_write(p32, &w, 1) && !ldt_wav_read(p16, &a) && !ldt_wav_read(p32, &b);
        CHECK(ok, "write and read back 16-bit PCM and 32-bit float");
        if (ok) {
            double e16 = 0, e32 = 0;
            for (size_t i = 0; i < 10000; i++) {
                if (fabs(a.data[i] - w.data[i]) > e16) e16 = fabs(a.data[i] - w.data[i]);
                if (fabs(b.data[i] - w.data[i]) > e32) e32 = fabs(b.data[i] - w.data[i]);
            }
            CHECK(a.rate == 48000 && a.channels == 2 && a.frames == 5000 && b.frames == 5000, "header: %d Hz, %d channels, %zu frames",
                  a.rate, a.channels, a.frames);
            CHECK(e16 < 0.51 / 32768 && e32 < 1e-7, "largest sample error: 16-bit %.1e (half a step is 1.5e-05), float %.1e", e16, e32);
            ldt_wav_free(&a); ldt_wav_free(&b);
        }
        remove(p16); remove(p32);
        free(w.data);
        CHECK(ldt_wav_read("no_such_file.wav", &a) != 0, "a missing file is reported, not read");
    }
    return tb_done("tb_audio");
}
