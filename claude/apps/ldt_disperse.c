/* ldt_disperse -- run a WAV file through the transform's kernel.
 *
 * Forward: every click in the input becomes an exponential chirp, so audio
 * becomes a superposition of chirps, one per input sample.  Each frequency
 * f is moved in time by ln(f / f_ref) / rate seconds; nothing else changes
 * (the magnitude spectrum is untouched inside the band).
 *
 *   ldt_disperse -i in.wav -o out.wav -r -15          highs first, lows last
 *   ldt_disperse -i out.wav -o back.wav -r -15 -u     undo it
 *
 * The forward pass adds silence at both ends so that no chirp is cut off;
 * the undo pass, given the same settings, removes it again.
 */
#include "../src/ldt.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void usage(void)
{
    fprintf(stderr,
        "usage: ldt_disperse -i in.wav -o out.wav -r rate [options]\n"
        "  -r rate   chirp rate in e-folds per second; > 0 sweeps upward, < 0 downward\n"
        "  -u        undo: reverse a previous run made with the same settings\n"
        "  -f hz     low edge of the band  (default 50)\n"
        "  -F hz     high edge of the band (default 0.45 x sample rate)\n"
        "  -q hz     reference frequency, the one that is not moved (default 1000)\n"
        "  -e nep    taper at the band edges, nepers (default 0.1)\n"
        "  -p        write 32-bit float instead of 16-bit PCM\n"
        "Content outside the band is removed.\n");
}

int main(int argc, char **argv)
{
    const char *in = NULL, *out = NULL;
    double rate = 0, flo_hz = 50, fhi_hz = 0, fq_hz = 1000, edge = 0.1;
    int undo = 0, as_float = 0;
    for (int i = 1; i < argc; i++) {
        if (argv[i][0] != '-' || !argv[i][1] || argv[i][2]) { usage(); return 2; }
        char c = argv[i][1];
        if (c == 'u') { undo = 1; continue; }
        if (c == 'p') { as_float = 1; continue; }
        if (i + 1 >= argc) { usage(); return 2; }
        const char *v = argv[++i];
        switch (c) {
        case 'i': in = v; break;
        case 'o': out = v; break;
        case 'r': rate = atof(v); break;
        case 'f': flo_hz = atof(v); break;
        case 'F': fhi_hz = atof(v); break;
        case 'q': fq_hz = atof(v); break;
        case 'e': edge = atof(v); break;
        default: usage(); return 2;
        }
    }
    if (!in || !out || rate == 0.0) { usage(); return 2; }

    ldt_wav w;
    if (ldt_wav_read(in, &w)) { fprintf(stderr, "cannot read %s as a WAV file\n", in); return 1; }
    double fs = (double)w.rate;
    if (fhi_hz <= 0 || fhi_hz > 0.49 * fs) fhi_hz = 0.45 * fs;
    if (flo_hz <= 0 || flo_hz >= fhi_hz) { fprintf(stderr, "bad band\n"); return 1; }
    if (fq_hz < flo_hz || fq_hz > fhi_hz) fq_hz = sqrt(flo_hz * fhi_hz);
    double omega = rate / fs, flo = flo_hz / fs, fhi = fhi_hz / fs, fref = fq_hz / fs;

    /* a click at t comes out between t + early and t + late (forward) */
    double early, late;
    ldt_allpass_span(omega, fref, flo, fhi, +1, &early, &late);
    size_t pre = (size_t)ceil(-early) + (size_t)(0.05 * fs);
    size_t post = (size_t)ceil(late) + (size_t)(0.05 * fs);
    printf("%s: %d Hz, %d channel%s, %.2f s\n", in, w.rate, w.channels, w.channels > 1 ? "s" : "",
           (double)w.frames / fs);
    printf("band %.0f-%.0f Hz, %+g e-folds/s: a click becomes a %s sweep lasting %.3f s\n", flo_hz, fhi_hz, rate,
           rate > 0 ? "rising" : "falling", (late - early) / fs);
    printf("(%.0f Hz stays put; %.0f Hz moves %+.3f s, %.0f Hz moves %+.3f s)\n", fq_hz, flo_hz,
           log(flo / fref) / omega / fs, fhi_hz, log(fhi / fref) / omega / fs);

    size_t n_in = w.frames, n_work = undo ? n_in : n_in + pre + post;
    size_t n_out = undo ? (n_in > pre + post ? n_in - pre - post : n_in) : n_work;
    size_t skip = (undo && n_in > pre + post) ? pre : 0;
    double *x = calloc(n_work, sizeof *x), *y = malloc(n_work * sizeof *y);
    ldt_wav o = {w.rate, w.channels, n_out, malloc(n_out * (size_t)w.channels * sizeof(double))};
    if (!x || !y || !o.data) { fprintf(stderr, "out of memory\n"); return 1; }

    double peak = 0, e_in = 0, e_out = 0;
    for (int c = 0; c < w.channels; c++) {
        size_t off = undo ? 0 : pre;
        memset(x, 0, n_work * sizeof *x);
        for (size_t i = 0; i < n_in; i++) {
            x[off + i] = w.data[i * (size_t)w.channels + (size_t)c];
            e_in += x[off + i] * x[off + i];
        }
        if (ldt_allpass_long(x, y, n_work, omega, fref, flo, fhi, edge, undo ? -1 : +1)) {
            fprintf(stderr, "transform failed\n");
            return 1;
        }
        for (size_t i = 0; i < n_out; i++) {
            double v = y[skip + i];
            o.data[i * (size_t)w.channels + (size_t)c] = v;
            e_out += v * v;
            if (fabs(v) > peak) peak = fabs(v);
        }
    }
    if (!as_float && peak > 0.999) {
        double g = 0.999 / peak;
        for (size_t i = 0; i < n_out * (size_t)w.channels; i++) o.data[i] *= g;
        printf("peak was %.3f; scaled by %.4f (%.1f dB) to fit 16 bits -- use -p to avoid this\n", peak, g,
               20 * log10(g));
    }
    if (ldt_wav_write(out, &o, as_float)) { fprintf(stderr, "cannot write %s\n", out); return 1; }
    printf("wrote %s: %.2f s, %s", out, (double)n_out / fs, as_float ? "32-bit float" : "16-bit PCM");
    if (!undo) printf("; the original begins %.3f s in", (double)pre / fs);
    printf("\nenergy kept: %.1f%% (the rest was outside the band)\n", e_in > 0 ? 100 * e_out / e_in : 0.0);
    free(x); free(y);
    ldt_wav_free(&w);
    ldt_wav_free(&o);
    ldt_fft_cleanup();
    return 0;
}
