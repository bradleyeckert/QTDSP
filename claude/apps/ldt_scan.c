/* ldt_scan -- search a recording for exponential chirps.
 *
 * Reads the text format used by sim/sa_app.c (optional "<rate> <header>"
 * line, then one sample per line), dedisperses it over a grid of chirp
 * rates, and writes
 *
 *   <prefix>.bmp        significance map: rows = chirp rate, columns = time
 *   <prefix>_peaks.csv  the strongest candidates
 *
 * Significance is -log10(p) for a single cell, where p is the probability
 * of noise alone doing as well.  Because many cells are searched, a
 * candidate is only interesting if it also beats the look-elsewhere figure
 * printed at the end (or, better, the surrogate test: -k).
 */
#include "../src/ldt.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef struct { double t, D, lp, power; int partial; } cand;

static int cmp_cand(const void *a, const void *b)
{
    double x = ((const cand *)a)->lp, y = ((const cand *)b)->lp;
    return (x < y) - (x > y);              /* descending */
}

static void usage(void)
{
    fprintf(stderr,
        "usage: ldt_scan -i file [options]\n"
        "  -o prefix   output prefix (default: scan)\n"
        "  -s rate     sample rate in Hz, overriding the file header\n"
        "  -f lo       low band edge, cycles/sample   (default 0.02)\n"
        "  -F hi       high band edge, cycles/sample  (default 0.45)\n"
        "  -r min      smallest |chirp rate| to search, e-folds per second\n"
        "  -R max      largest  |chirp rate| to search, e-folds per second\n"
        "  -u N        give -r/-R in the original program's R units for FFT size N\n"
        "  -S sign     -1 down-chirps only, +1 up-chirps only, 0 both (default 0)\n"
        "  -L n        coherent sub-bands; 1 = fully coherent (default: auto)\n"
        "  -n max      most trial rates to allow when choosing L automatically (600)\n"
        "  -l dB       worst-case loss between trial rates (default 1.0)\n"
        "  -b beta     assumed chirp spectrum tilt: 1 constant amplitude, 0 white (1)\n"
        "  -w seg      whitening resolution, power of two; 0 = off (default 1024)\n"
        "  -W cols     image width  (default 1024)\n"
        "  -H rows     image height limit (default 512)\n"
        "  -t sec      only examine times from here ...\n"
        "  -T sec      ... to here (zoom; the image spans this window)\n"
        "  -c 1        also write the map as <prefix>_map.csv\n"
        "  -k n        also scan n noise surrogates to calibrate the maximum\n"
        "  -p n        list the n strongest candidates (default 10)\n");
}

typedef struct {
    double *D;          /* trial dispersions */
    size_t nD;
    double *img;        /* rows*cols, max-pooled -log10 p */
    size_t rows, cols;
    cand *c;            /* candidates */
    size_t nc, capc;
    double bestpow;     /* largest power seen */
    double best;        /* ... as -log10 p */
    double cells;       /* cells examined */
} scan_out;

/* One full scan of a plan.  If out->img is NULL only the maximum is found. */
static void scan(ldt_plan *p, double t0, double t1, const double *D, size_t nD, scan_out *o, double thr)
{
    size_t M = ldt_plan_nout(p);
    double dt = ldt_plan_dt(p);
    int L = ldt_plan_nsub(p);
    double *pw = malloc(M * sizeof *pw);
    if (!pw) return;
    o->best = 0; o->bestpow = 0; o->cells = 0; o->nc = 0;
    /* power below which -log10 p cannot reach thr: skip the conversion */
    double pthr = 0.0;
    if (o->c) { double a = 0, b = 50.0 * L + 2000.0;
        for (int it = 0; it < 60; it++) { double mid = 0.5 * (a + b); if (ldt_log10p(L, mid) < thr) a = mid; else b = mid; }
        pthr = a; }
    for (size_t d = 0; d < nD; d++) {
        /* Every cell whose reference crossing lies inside the record is
         * examined.  [ta,tb] is the stricter range in which the WHOLE
         * in-band chirp is inside; candidates outside it are flagged. */
        double ta, tb;
        ldt_valid_range(p, 1.0 / D[d], &ta, &tb);
        ldt_dedisperse(p, 1.0 / D[d], pw, NULL);
        size_t m0 = (size_t)ceil(t0 / dt), m1 = (size_t)floor(t1 / dt);
        if (m1 >= M) m1 = M - 1;
        size_t row = o->img ? d * o->rows / nD : 0;
        for (size_t m = m0; m <= m1; m++) {
            double v = pw[m];
            o->cells += 1;
            if (v > o->bestpow) o->bestpow = v;
            if (o->img) {                       /* the map holds power until the end */
                size_t col = (size_t)(((double)m * dt - t0) / (t1 - t0 + 1.0) * (double)o->cols);
                if (col >= o->cols) col = o->cols - 1;
                double *q = &o->img[row * o->cols + col];
                if (v > *q) *q = v;
            }
            if (!o->c || v < pthr) continue;
            double lp = ldt_log10p(L, v);
            if (lp > thr && m > m0 && m < m1 && v >= pw[m - 1] && v > pw[m + 1]) {
                if (o->nc == o->capc) {
                    size_t nc = o->capc ? 2 * o->capc : 4096;
                    cand *t = realloc(o->c, nc * sizeof *t);
                    if (!t) continue;
                    o->c = t; o->capc = nc;
                }
                /* refine the time with a parabola through three samples */
                double a = pw[m - 1], b = pw[m], c = pw[m + 1], den = a - 2 * b + c;
                double off = den < 0 ? 0.5 * (a - c) / den : 0.0;
                double tk = ((double)m + off) * dt;
                cand k = {tk, D[d], lp, v, tk < ta || tk > tb};
                o->c[o->nc++] = k;
            }
        }
    }
    o->best = ldt_log10p(L, o->bestpow);
    if (o->img)
        for (size_t i = 0; i < o->rows * o->cols; i++) o->img[i] = ldt_log10p(L, o->img[i]);
    free(pw);
}

int main(int argc, char **argv)
{
    const char *in = NULL, *prefix = "scan";
    double rate = 0, rmin = 0, rmax = 0, loss = 1.0;
    int sign = 0, Lreq = 0, legacyN = 0, nsur = 0, npk = 10, wantcsv = 0;
    double tlo = -1, thi = -1;
    size_t maxrates = 600, cols = 1024, maxrows = 512;
    ldt_config cfg = ldt_config_default();

    for (int i = 1; i < argc; i++) {
        if (argv[i][0] != '-' || !argv[i][1] || argv[i][2] || i + 1 >= argc) { usage(); return 2; }
        const char *v = argv[++i];
        switch (argv[i - 1][1]) {
        case 'i': in = v; break;
        case 'o': prefix = v; break;
        case 's': rate = atof(v); break;
        case 'f': cfg.flo = atof(v); break;
        case 'F': cfg.fhi = atof(v); break;
        case 'r': rmin = fabs(atof(v)); break;
        case 'R': rmax = fabs(atof(v)); break;
        case 'u': legacyN = atoi(v); break;
        case 'S': sign = atoi(v); break;
        case 'L': Lreq = atoi(v); break;
        case 'n': maxrates = (size_t)atol(v); break;
        case 'l': loss = atof(v); break;
        case 'b': cfg.beta = atof(v); break;
        case 'w': cfg.whiten_seg = (size_t)atol(v); break;
        case 'W': cols = (size_t)atol(v); break;
        case 'H': maxrows = (size_t)atol(v); break;
        case 'k': nsur = atoi(v); break;
        case 't': tlo = atof(v); break;
        case 'T': thi = atof(v); break;
        case 'c': wantcsv = atoi(v); break;
        case 'p': npk = atoi(v); break;
        default: usage(); return 2;
        }
    }
    if (!in) { usage(); return 2; }

    char header[128];
    size_t n = 0;
    double frate = 0;
    double *x = ldt_read_text(in, &n, &frate, header, sizeof header);
    if (!x || n < 1024) { fprintf(stderr, "cannot read %s (or fewer than 1024 samples)\n", in); return 1; }
    if (rate <= 0) rate = frate > 0 ? frate : 1.0;
    printf("%s: %zu samples, %.6g Hz (%.1f s)%s%s\n", in, n, rate, (double)n / rate, header[0] ? ", " : "", header);

    /* trial rates: uniform in D = 1/omega, the natural coordinate.
     * Limits in e-folds per sample. */
    double lnband = log(cfg.fhi / cfg.flo);
    double wmax = rmax > 0 ? (legacyN ? rmax / legacyN : rmax / rate) : cfg.flo / 10.0;
    double wmin = rmin > 0 ? (legacyN ? rmin / legacyN : rmin / rate) : 4.0 * lnband / (double)n;
    if (rmin <= 0 && wmin < wmax / 20.0) wmin = wmax / 20.0;    /* default: a 20:1 range of rates */
    if (wmin > wmax) { double t = wmin; wmin = wmax; wmax = t; }
    double Dmin = 1.0 / wmax, Dmax = 1.0 / wmin;
    if (Dmax * lnband > 0.9 * (double)n) {
        Dmax = 0.9 * (double)n / lnband;
        printf("note: slowest rate raised so the chirp fits in the record\n");
    }
    if (Dmin >= Dmax) { fprintf(stderr, "empty rate range\n"); return 1; }

    ldt_plan *p = NULL;
    double step = 0;
    size_t per_sign = 0;
    for (int L = Lreq > 0 ? Lreq : 1;; L *= 2) {
        cfg.nsub = L;
        ldt_plan_free(p);
        p = ldt_plan_create(x, n, &cfg);
        if (!p) { fprintf(stderr, "cannot build plan (band too narrow for L=%d?)\n", L); return 1; }
        step = ldt_dstep(p, loss);
        per_sign = (size_t)floor((Dmax - Dmin) / step) + 1;
        if (Lreq > 0 || per_sign * (sign ? 1 : 2) <= maxrates || L >= 256) break;
    }
    int L = ldt_plan_nsub(p);
    size_t nD = per_sign * (sign ? 1 : 2);
    double *D = malloc(nD * sizeof *D);
    if (!D) return 1;
    {
        size_t k = 0;
        if (sign <= 0) for (size_t i = 0; i < per_sign; i++) D[k++] = -(Dmax - (double)i * step);
        if (sign >= 0) for (size_t i = 0; i < per_sign; i++) D[k++] = Dmin + (double)i * step;
    }
    double fref = ldt_plan_fref(p), fwhm = 2.3548 * ldt_pulse_rms(p);
    printf("band %.4g-%.4g Hz, time reference f_ref = %.4g Hz, %zu line bins removed\n", cfg.flo * rate,
           cfg.fhi * rate, fref * rate, ldt_plan_nzap(p));
    printf("L = %d sub-band%s, pulse width %.3g s, %zu trial rates: |rate| %.4g .. %.4g e-folds/s", L,
           L > 1 ? "s" : "", fwhm / rate, nD, rate / Dmax, rate / Dmin);
    if (legacyN) printf("  (R = %.3g .. %.3g for N = %d)", legacyN / Dmax, legacyN / Dmin, legacyN);
    printf("\n");

    scan_out o = {0};
    o.rows = nD < maxrows ? nD : maxrows;
    o.cols = cols;
    o.img = calloc(o.rows * o.cols, sizeof *o.img);
    o.c = malloc(sizeof *o.c);
    o.capc = 1;
    if (!o.img || !o.c) return 1;
    clock_t c0 = clock();
    double w0 = tlo > 0 ? tlo * rate : 0.0, w1 = thi > 0 ? thi * rate : (double)(n - 1);
    if (w1 > (double)(n - 1)) w1 = (double)(n - 1);
    if (w0 >= w1) { fprintf(stderr, "empty time window\n"); return 1; }
    double cells_guess = (double)nD * (w1 - w0) / ldt_plan_dt(p);
    double thr = 0.5 * log10(cells_guess);              /* keep candidates above this */
    scan(p, w0, w1, D, nD, &o, thr);
    double el = (double)(clock() - c0) / CLOCKS_PER_SEC;
    double look = log10(o.cells);                        /* Bonferroni over every cell */
    printf("scanned %.3g cells in %.1f s; strongest cell -log10 p = %.2f\n", o.cells, el, o.best);
    printf("look-elsewhere: noise alone is expected to reach about %.1f; a candidate needs well over that\n", look);

    /* candidates: strongest first, each suppressing its own bow-tie
     * (a chirp seen with a rate error dD is smeared over |dD| ln(fhi/flo)) */
    qsort(o.c, o.nc, sizeof *o.c, cmp_cand);
    size_t kept = 0;
    for (size_t i = 0; i < o.nc && kept < (size_t)npk; i++) {
        int dup = 0;
        for (size_t j = 0; j < kept && !dup; j++) {
            double dD = fabs(o.c[i].D - o.c[j].D);
            if (o.c[i].D * o.c[j].D > 0 && fabs(o.c[i].t - o.c[j].t) <= dD * lnband + 6 * fwhm + 2 * ldt_plan_dt(p))
                dup = 1;
        }
        if (!dup) o.c[kept++] = o.c[i];
    }
    char path[512];
    snprintf(path, sizeof path, "%s_peaks.csv", prefix);
    FILE *fp = fopen(path, "w");
    if (fp) fprintf(fp, "time_s,rate_efolds_per_s,D_samples_per_efold,minus_log10_p,minus_log10_p_after_trials,power,whole_chirp_in_record%s\n",
                    legacyN ? ",R" : "");
    printf("\n  %10s %14s %12s %10s %12s\n", "time (s)", "rate (e/s)", legacyN ? "R" : "D (samples)", "-log10 p", "after trials");
    for (size_t i = 0; i < kept; i++) {
        double post = o.c[i].lp - look;
        printf("  %10.4f %+14.6g %12.6g %10.2f %12.2f%s\n", o.c[i].t / rate, rate / o.c[i].D,
               legacyN ? legacyN / o.c[i].D : o.c[i].D, o.c[i].lp, post > 0 ? post : 0.0,
               o.c[i].partial ? "  (chirp partly outside the record)" : "");
        if (fp) {
            fprintf(fp, "%.6f,%.9g,%.6f,%.3f,%.3f,%.4f,%d", o.c[i].t / rate, rate / o.c[i].D, o.c[i].D, o.c[i].lp,
                    post > 0 ? post : 0.0, o.c[i].power, !o.c[i].partial);
            if (legacyN) fprintf(fp, ",%.6g", legacyN / o.c[i].D);
            fprintf(fp, "\n");
        }
    }
    if (fp) fclose(fp);
    if (!kept) printf("  (nothing above the candidate threshold of %.1f)\n", thr);

    /* image: the colour scale runs from 0 to a little past what noise can
     * reach, so real candidates saturate instead of dimming everything else */
    if (wantcsv) {
        snprintf(path, sizeof path, "%s_map.csv", prefix);
        FILE *mf = fopen(path, "w");
        if (mf) {
            fprintf(mf, "# rows: rate (e-folds/s) in column 1; columns: time from %.6f to %.6f s; values: -log10 p\n",
                    w0 / rate, w1 / rate);
            for (size_t r = 0; r < o.rows; r++) {
                fprintf(mf, "%.9g", rate / D[r * nD / o.rows]);
                for (size_t c = 0; c < o.cols; c++) fprintf(mf, ",%.3f", o.img[r * o.cols + c]);
                fprintf(mf, "\n");
            }
            fclose(mf);
            printf("wrote %s\n", path);
        }
    }
    snprintf(path, sizeof path, "%s.bmp", prefix);
    double hi = look + 4;
    ldt_write_bmp(path, o.img, o.rows, o.cols, 0.0, hi);
    printf("\nwrote %s (%zu x %zu; time %.4g..%.4g s; top row rate %+.4g e/s, bottom row %+.4g e/s; colour scale 0..%.1f)\n",
           path, o.cols, o.rows, w0 / rate, w1 / rate, rate / D[0], rate / D[nD - 1], hi);
    snprintf(path, sizeof path, "%s_peaks.csv", prefix);
    printf("wrote %s\n", path);

    /* surrogates: Gaussian noise with this record's spectrum, same scan */
    if (nsur > 0) {
        size_t seg = cfg.whiten_seg ? cfg.whiten_seg : 1024;
        while (seg * 4 > n) seg >>= 1;
        double *psd = malloc((seg / 2 + 1) * sizeof *psd), *y = malloc(n * sizeof *y);
        size_t N = ldt_next_pow2(n);
        ldt_cpx *a = malloc(N * sizeof *a);
        ldt_rng r;
        ldt_rng_seed(&r, 12345);
        int ge = 0;
        double smax = 0, ssum = 0;
        if (psd && y && a && ldt_psd_welch(x, n, seg, 1, psd)) {
            scan_out so = {0};
            for (int s = 0; s < nsur; s++) {
                for (size_t i = 0; i < N; i++) { a[i].re = ldt_rng_gauss(&r); a[i].im = 0; }
                ldt_fft(a, N, 0);
                for (size_t k = 0; k < N; k++) {
                    size_t kk = k <= N / 2 ? k : N - k;
                    double pos = (double)kk / (double)N * (double)seg;
                    size_t j = (size_t)pos;
                    if (j >= seg / 2) j = seg / 2 - 1;
                    double g = sqrt((1 - (pos - (double)j)) * psd[j] + (pos - (double)j) * psd[j + 1]);
                    a[k].re *= g; a[k].im *= g;
                }
                ldt_fft(a, N, 1);
                for (size_t i = 0; i < n; i++) y[i] = a[i].re / (double)N;
                ldt_plan *ps = ldt_plan_create(y, n, &cfg);
                if (!ps) break;
                scan(ps, w0, w1, D, nD, &so, 1e300);
                ldt_plan_free(ps);
                if (so.best >= o.best) ge++;
                if (so.best > smax) smax = so.best;
                ssum += so.best;
            }
            printf("\nsurrogates: %d Gaussian records with the same spectrum gave maxima averaging %.2f (largest %.2f)\n",
                   nsur, ssum / nsur, smax);
            printf("            the data's maximum of %.2f is matched or beaten by %d of them: p = %.3g\n", o.best, ge,
                   (double)(ge + 1) / (double)(nsur + 1));
        }
        free(psd); free(y); free(a);
    }
    free(o.img); free(o.c); free(D); free(x);
    ldt_plan_free(p);
    ldt_fft_cleanup();
    return 0;
}
