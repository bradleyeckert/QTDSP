/* ldt_compare -- run both versions of the algorithm over the same recording
 * and the same grid of chirp rates, and write their rate-vs-time maps on a
 * common time axis so they can be plotted side by side.
 *
 *   "original"      the sim/sa_app.c pipeline (port in src/legacy.c)
 *   "extra crispy"  the log-dispersion transform (src/plan.c), L = 1
 *
 * Rates are given in the original's units: R for FFT size N.  Rows are
 * spaced uniformly in 1/R.  Both maps are put on the time axis of the
 * transform: the moment the chirp crosses f_ref.  The original's rows are
 * moved there with the closed form of MATH.md section 3.
 *
 * Output:
 *   <prefix>_orig.bin    one record per row: double R, double dt, double t0,
 *                        uint32 count, then count float32 powers.  Sample j
 *                        of the row is at time t0 + j*dt (input samples).
 *   <prefix>_crisp.bin   same layout; powers are |z|^2 (unit exponential in
 *                        noise), restricted to the requested time window.
 */
#include "../src/ldt.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void put_row(FILE *fp, double R, double dt, double t0, const float *v, uint32_t cnt)
{
    fwrite(&R, sizeof R, 1, fp);
    fwrite(&dt, sizeof dt, 1, fp);
    fwrite(&t0, sizeof t0, 1, fp);
    fwrite(&cnt, sizeof cnt, 1, fp);
    fwrite(v, sizeof *v, cnt, fp);
}

int main(int argc, char **argv)
{
    const char *in = NULL, *prefix = "cmp";
    int N = 1024, HX = 0, rows = 300, whiten = 1024;
    double Rmin = -0.3, Rmax = -0.7, ta = -1, tb = -1;
    for (int i = 1; i + 1 < argc; i += 2) {
        const char *v = argv[i + 1];
        if (argv[i][0] != '-') goto bad;
        switch (argv[i][1]) {
        case 'i': in = v; break;
        case 'o': prefix = v; break;
        case 'N': N = atoi(v); break;
        case 'x': HX = atoi(v); break;
        case 'r': Rmin = atof(v); break;
        case 'R': Rmax = atof(v); break;
        case 'H': rows = atoi(v); break;
        case 'w': whiten = atoi(v); break;
        case 't': ta = atof(v); break;       /* window, input samples */
        case 'T': tb = atof(v); break;
        default: goto bad;
        }
    }
    if (!in || Rmin * Rmax <= 0 || rows < 2) goto bad;
    if (HX <= 0) HX = N / 64;

    size_t n = 0;
    double rate = 0;
    char header[128];
    double *x = ldt_read_text(in, &n, &rate, header, sizeof header);
    if (!x) { fprintf(stderr, "cannot read %s\n", in); return 1; }
    if (ta < 0) ta = 0;
    if (tb < 0 || tb > (double)(n - 1)) tb = (double)(n - 1);

    ldt_config cfg = ldt_config_default();
    cfg.whiten_seg = (size_t)whiten;
    if (!whiten) {                       /* noise-free input: no whitening, unit scale */
        double ss = 0;
        for (size_t i = 0; i < n; i++) ss += x[i] * x[i];
        cfg.noise_var = ss / (double)n;
    }
    ldt_plan *p = ldt_plan_create(x, n, &cfg);
    if (!p) { fprintf(stderr, "cannot build plan\n"); return 1; }
    double fref = ldt_plan_fref(p), dtc = ldt_plan_dt(p);
    size_t M = ldt_plan_nout(p);

    float *xf = malloc(n * sizeof *xf), *vout = malloc(n * sizeof *vout), *row = malloc(M * sizeof *row);
    double *pw = malloc(M * sizeof *pw);
    char path[512];
    snprintf(path, sizeof path, "%s_orig.bin", prefix);
    FILE *fo = fopen(path, "wb");
    snprintf(path, sizeof path, "%s_crisp.bin", prefix);
    FILE *fc = fopen(path, "wb");
    if (!xf || !vout || !row || !pw || !fo || !fc) return 1;
    for (size_t i = 0; i < n; i++) xf[i] = (float)x[i];

    for (int r = 0; r < rows; r++) {
        /* uniform in D = N/R */
        double Dn = N / Rmin + (N / Rmax - N / Rmin) * (double)r / (double)(rows - 1);
        double R = N / Dn, D = Dn;       /* D in samples per e-fold */

        /* original.  Output sample v of a row corresponds to a chirp passing
         * Nyquist at
         *     R < 0:  (v - (N/2 - 2)) * k/|R|        R > 0:  v * k/|R| + M(R)
         * and such a chirp crosses fref a further D ln(fref/0.5) later. */
        double hv;
        size_t nv = ldt_legacy_run(xf, n, N, HX, R, vout, n, &hv);
        double dv = (double)HX / hv;
        double Mr = -N * log(1 - N * (1 - exp(-fabs(R) / N))) / fabs(R);
        double t0 = (R < 0 ? -(N / 2 - 2) * dv : Mr) + D * log(fref / 0.5);
        put_row(fo, R, dv, t0, vout, (uint32_t)nv);

        /* extra crispy */
        ldt_dedisperse(p, 1.0 / D, pw, NULL);
        size_t m0 = (size_t)ceil(ta / dtc), m1 = (size_t)floor(tb / dtc);
        if (m1 >= M) m1 = M - 1;
        for (size_t m = m0; m <= m1; m++) row[m - m0] = (float)pw[m];
        put_row(fc, R, dtc, (double)m0 * dtc, row, (uint32_t)(m1 - m0 + 1));
        if (r % 20 == 0) { printf("."); fflush(stdout); }
    }
    printf("\n%s: %zu samples, N=%d, hop %d, %d rates R = %g .. %g, f_ref = %.4f cycles/sample\n", in, n, N, HX,
           rows, Rmin, Rmax, fref);
    fclose(fo); fclose(fc);
    free(x); free(xf); free(vout); free(row); free(pw);
    ldt_plan_free(p);
    ldt_fft_cleanup();
    return 0;
bad:
    fprintf(stderr, "usage: ldt_compare -i file [-o prefix] [-N fft] [-x hop] [-r Rmin] [-R Rmax]\n"
                    "                   [-H rows] [-w whiten_seg|0] [-t first_sample] [-T last_sample]\n");
    return 2;
}
