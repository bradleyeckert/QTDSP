/* ldt_gen -- write a test recording (noise plus exponential chirps) in the
 * text format that sim/sa_app.c and ldt_scan read.
 *
 *   ldt_gen -o demo.txt -n 131072 -s 1000 -c -0.5,40,0.164 -c 0.8,70,0.207
 *
 * Each -c is  rate(e-folds/s),time(s),amplitude : the chirp crosses the
 * reference frequency (-q, default 0.1624 * sample rate, which is where
 * ldt_scan puts its time reference for white noise and the default band) at
 * the given time.
 */
#include "../src/ldt.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

int main(int argc, char **argv)
{
    const char *out = NULL;
    size_t n = 131072;
    double rate = 1000, sigma = 1, alpha = 0, flo = 0.02, fhi = 0.45, fq = 0;
    uint64_t seed = 1;
    double cr[32], ct[32], ca[32];
    int nc = 0;
    for (int i = 1; i + 1 < argc; i += 2) {
        const char *v = argv[i + 1];
        if (argv[i][0] != '-') goto bad;
        switch (argv[i][1]) {
        case 'o': out = v; break;
        case 'n': n = (size_t)atol(v); break;
        case 's': rate = atof(v); break;
        case 'g': sigma = atof(v); break;
        case 'a': alpha = atof(v); break;
        case 'f': flo = atof(v); break;
        case 'F': fhi = atof(v); break;
        case 'q': fq = atof(v); break;
        case 'z': seed = (uint64_t)atol(v); break;
        case 'c':
            if (nc < 32 && sscanf(v, "%lf,%lf,%lf", &cr[nc], &ct[nc], &ca[nc]) == 3) nc++;
            else goto bad;
            break;
        default: goto bad;
        }
    }
    if (!out) goto bad;
    double *x = calloc(n, sizeof *x);
    if (!x) return 1;
    ldt_rng r;
    ldt_rng_seed(&r, seed);
    if (alpha == 0) ldt_add_white(x, n, sigma, &r);
    else ldt_add_colored(x, n, sigma, alpha, &r);
    double fref = fq > 0 ? fq / rate : 0.1624;
    for (int i = 0; i < nc; i++) {
        ldt_chirp c = {.omega = cr[i] / rate, .tc = ct[i] * rate, .fref = fref, .flo = flo, .fhi = fhi,
                       .amp = ca[i], .beta = 1, .edge = 0.1, .phase0 = 2 * LDT_PI * ldt_rng_uniform(&r)};
        ldt_add_chirp(x, n, &c, NULL);
        printf("chirp %d: %+.4g e-folds/s, crosses %.4g Hz at %.4f s, amplitude %.4g (%.1f dB re noise), lasts %.2f s\n",
               i + 1, cr[i], fref * rate, ct[i], ca[i], 10 * log10(0.5 * ca[i] * ca[i] / (sigma * sigma)),
               log(fhi / flo) / fabs(cr[i]));
    }
    FILE *fp = fopen(out, "w");
    if (!fp) return 1;
    fprintf(fp, "%g ldt_gen/alpha=%g/chirps=%d\n", rate, alpha, nc);
    for (size_t i = 0; i < n; i++) fprintf(fp, "%.6g\n", x[i]);
    fclose(fp);
    printf("wrote %s: %zu samples at %g Hz\n", out, n, rate);
    free(x);
    ldt_fft_cleanup();
    return 0;
bad:
    fprintf(stderr, "usage: ldt_gen -o file [-n samples] [-s rate] [-g sigma] [-a noise_alpha]\n"
                    "               [-f lo] [-F hi] [-q fref_hz] [-z seed] [-c rate,time,amp]...\n");
    return 2;
}
