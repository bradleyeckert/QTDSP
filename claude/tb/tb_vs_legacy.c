/* tb_vs_legacy -- head-to-head against the original demodulator.
 *
 * Same records, same chirp, same question: at what input SNR does each
 * method find the chirp half the time, when its threshold is set so that
 * noise alone exceeds it in only 5% of records?  Each method is given the
 * correct chirp rate and searches the whole record for its largest output.
 *
 *   usage: tb_vs_legacy [full]     "full" adds the paper's N = 4096 setup
 */
#include "tb.h"
#include <time.h>

enum { M_LEGACY, M_LDT_NARROW, M_LDT_WIDE, M_LDT_WIDE_L8, NMETH };
static const char *mname[NMETH] = {
    "original (warp/FFT/warp/accumulate)",
    "LDT L=1, same band as original",
    "LDT L=1, full band",
    "LDT L=8, full band"};

typedef struct {
    size_t n;         /* record length */
    int N, HX;        /* original's FFT size and hop */
    double R;         /* original's rate parameter; omega = R / N */
    double flo, fhi;  /* band the chirp sweeps */
    double lband;     /* low edge of the band the original can use */
} setup;

static double secs[NMETH];

static void stats(const setup *s, const double *x, double out[NMETH])
{
    static float *xf, *vout;
    static double *pw;
    static size_t cap;
    if (cap < s->n) {
        free(xf); free(vout); free(pw);
        cap = s->n;
        xf = tb_alloc(cap, sizeof *xf);
        vout = tb_alloc(cap, sizeof *vout);
        pw = tb_alloc(2 * cap, sizeof *pw);
    }
    double omega = s->R / s->N;
    clock_t t0 = clock();
    for (size_t i = 0; i < s->n; i++) xf[i] = (float)x[i];
    size_t nv = ldt_legacy_run(xf, s->n, s->N, s->HX, s->R, vout, cap, NULL);
    double best = 0;
    for (size_t i = 0; i < nv; i++) if (vout[i] > best) best = vout[i];
    out[M_LEGACY] = best;
    secs[M_LEGACY] += (double)(clock() - t0) / CLOCKS_PER_SEC;

    for (int m = M_LDT_NARROW; m < NMETH; m++) {
        t0 = clock();
        ldt_config cfg = ldt_config_default();
        cfg.flo = (m == M_LDT_NARROW) ? s->lband : s->flo;
        cfg.fhi = s->fhi;
        cfg.nsub = (m == M_LDT_WIDE_L8) ? 8 : 1;
        cfg.whiten_seg = 256;
        ldt_plan *p = ldt_plan_create(x, s->n, &cfg);
        double dt = ldt_plan_dt(p), ta, tb;
        ldt_valid_range(p, omega, &ta, &tb);
        ldt_dedisperse(p, omega, pw, NULL);
        best = 0;
        for (size_t i = (size_t)ceil(ta / dt); i <= (size_t)floor(tb / dt); i++)
            if (pw[i] > best) best = pw[i];
        out[m] = best;
        ldt_plan_free(p);
        secs[m] += (double)(clock() - t0) / CLOCKS_PER_SEC;
    }
}

static int cmp_d(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

static void run(const setup *s, int k0, int k1, double snr_lo, double snr_hi, double snr50[NMETH])
{
    ldt_rng r;
    ldt_rng_seed(&r, 31);
    double *x = tb_alloc(s->n, sizeof *x), *null = tb_alloc((size_t)k0 * NMETH, sizeof *null);
    double thr[NMETH], st[NMETH], omega = s->R / s->N;
    for (int m = 0; m < NMETH; m++) secs[m] = 0;

    for (int t = 0; t < k0; t++) {
        memset(x, 0, s->n * sizeof *x);
        ldt_add_white(x, s->n, 1.0, &r);
        stats(s, x, st);
        for (int m = 0; m < NMETH; m++) null[(size_t)m * (size_t)k0 + (size_t)t] = st[m];
    }
    for (int m = 0; m < NMETH; m++) {
        qsort(null + (size_t)m * (size_t)k0, (size_t)k0, sizeof *null, cmp_d);
        thr[m] = null[(size_t)m * (size_t)k0 + (size_t)(0.95 * k0)];
    }
    printf("         SNR(dB) ");
    for (int m = 0; m < NMETH; m++) printf("  Pd[%d]", m);
    printf("\n");
    double prev[NMETH] = {0}, prev_snr = 0;
    for (int m = 0; m < NMETH; m++) snr50[m] = NAN;
    int first = 1;
    for (double snr = snr_lo; snr <= snr_hi + 1e-9; snr += 2.0) {
        int hit[NMETH] = {0};
        double amp = sqrt(2.0 * pow(10.0, snr / 10.0));
        for (int t = 0; t < k1; t++) {
            /* chirp centred in the record, random phase and sub-sample timing */
            double D = 1.0 / omega, mid = 0.5 * (log(s->flo / 0.15) + log(s->fhi / 0.15)) * D;
            ldt_chirp c = {.omega = omega, .tc = 0.5 * (double)s->n - mid + 50 * ldt_rng_uniform(&r),
                           .fref = 0.15, .flo = s->flo, .fhi = s->fhi, .amp = amp, .beta = 1,
                           .phase0 = 2 * LDT_PI * ldt_rng_uniform(&r)};
            memset(x, 0, s->n * sizeof *x);
            ldt_add_white(x, s->n, 1.0, &r);
            ldt_add_chirp(x, s->n, &c, NULL);
            stats(s, x, st);
            for (int m = 0; m < NMETH; m++) if (st[m] > thr[m]) hit[m]++;
        }
        printf("         %6.1f  ", snr);
        for (int m = 0; m < NMETH; m++) {
            double pd = (double)hit[m] / k1;
            printf("  %5.2f", pd);
            if (!first && isnan(snr50[m]) && prev[m] < 0.5 && pd >= 0.5)
                snr50[m] = prev_snr + 2.0 * (0.5 - prev[m]) / (pd - prev[m]);
            prev[m] = pd;
        }
        printf("\n");
        prev_snr = snr;
        first = 0;
    }
    int trials = k0 + k1 * (int)((snr_hi - snr_lo) / 2.0 + 1.5);
    for (int m = 0; m < NMETH; m++)
        NOTE("[%d] %-36s 50%% detection at %6.1f dB, %7.2f ms/record", m, mname[m], snr50[m],
             1e3 * secs[m] / trials);
    free(x); free(null);
}

/* -3 dB full width of each method's response to a wrong rate, noise-free */
static void selectivity(const setup *s)
{
    double *x = tb_alloc(s->n, sizeof *x), *pw = tb_alloc(2 * s->n, sizeof *pw);
    float *xf = tb_alloc(s->n, sizeof *xf), *vout = tb_alloc(s->n, sizeof *vout);
    double omega = s->R / s->N, D = 1.0 / omega;
    double mid = 0.5 * (log(s->flo / 0.15) + log(s->fhi / 0.15)) * D;
    ldt_chirp c = {.omega = omega, .tc = 0.5 * (double)s->n - mid, .fref = 0.15, .flo = s->flo,
                   .fhi = s->fhi, .amp = 1000, .beta = 1};
    ldt_add_chirp(x, s->n, &c, NULL);
    for (size_t i = 0; i < s->n; i++) xf[i] = (float)x[i];

    double width[3] = {0, 0, 0};
    for (int m = 0; m < 3; m++) {
        ldt_plan *p = NULL;
        if (m > 0) {
            ldt_config cfg = ldt_config_default();
            cfg.flo = s->flo; cfg.fhi = s->fhi; cfg.whiten_seg = 0;
            cfg.nsub = m == 1 ? 1 : 8;
            p = ldt_plan_create(x, s->n, &cfg);
        }
        double peak0 = 0, edge[2] = {0, 0};
        for (int side = -1; side <= 1; side += 2) {
            /* walk outwards in relative rate error until below half power */
            double e = 0, stepe = (m == 0) ? 2e-3 : 1e-4, prev = 0, pe = 0;
            for (int it = 0; it < 4000; it++, e += stepe) {
                double R = s->R * (1.0 + side * e), best = 0;
                if (m == 0) {
                    size_t nv = ldt_legacy_run(xf, s->n, s->N, s->HX, R, vout, s->n, NULL);
                    for (size_t i = 0; i < nv; i++) if (vout[i] > best) best = vout[i];
                } else {
                    ldt_dedisperse(p, R / s->N, pw, NULL);
                    for (size_t i = 0; i < ldt_plan_nout(p); i++) if (pw[i] > best) best = pw[i];
                }
                if (it == 0) peak0 = best;
                if (best < 0.5 * peak0) {
                    edge[side < 0 ? 0 : 1] = pe + stepe * (prev - 0.5 * peak0) / (prev - best);
                    break;
                }
                prev = best; pe = e;
            }
        }
        width[m] = (edge[0] + edge[1]) * fabs(s->R);
        if (p) ldt_plan_free(p);
    }
    NOTE("half-power width in R around R=%.2f:  original %.4f   LDT L=8 %.5f   LDT L=1 %.5f", s->R,
         width[0], width[2], width[1]);
    NOTE("=> a full-plane search needs ~%.0fx (L=8) / ~%.0fx (L=1) more trial rates than the original",
         width[0] / width[2], width[0] / width[1]);
    CHECK(width[1] < width[2] && width[2] < width[0], "rate selectivity: L=1 sharper than L=8 sharper than original");
    free(x); free(pw); free(xf); free(vout);
}

int main(int argc, char **argv)
{
    int full = argc > 1 && strcmp(argv[1], "full") == 0;
    double s50[NMETH];

    /* Which frequencies does the original draw on?  Its log-frequency warp
     * keeps tones from Nyquist down one e-fold (0.184 cycles/sample), and a
     * tone at frequency f comes from a block in which the chirp runs from f
     * down to f (1 - |R|).  So its band is 0.184 (1 - |R|) .. 0.5. */
    double Rs[2] = {-0.5, -0.2};
    for (int i = 0; i < 2; i++) {
        setup s = {.n = i ? 32768 : 16384, .N = 1024, .HX = 16, .R = Rs[i], .flo = 0.02, .fhi = 0.45,
                   .lband = 0.184 * (1 - fabs(Rs[i]))};
        char title[160];
        snprintf(title, sizeof title,
                 "N=1024, 64x overlap, R=%.1f; chirp 0.45 -> 0.02 cycles/sample (%.0f samples) in white noise",
                 s.R, log(s.fhi / s.flo) * s.N / fabs(s.R));
        SECTION(title);
        NOTE("original's band: %.3f..0.5; LDT 'same band': %.3f..%.2f", s.lband, s.lband, s.fhi);
        run(&s, 300, 80, i ? -34 : -32, i ? -14 : -12, s50);
        CHECK(s50[M_LDT_NARROW] < s50[M_LEGACY], "same band: LDT reaches 50%% detection %.1f dB lower",
              s50[M_LEGACY] - s50[M_LDT_NARROW]);
        CHECK(s50[M_LDT_WIDE] < s50[M_LDT_NARROW], "using the whole chirp buys another %.1f dB (total %.1f dB)",
              s50[M_LDT_NARROW] - s50[M_LDT_WIDE], s50[M_LEGACY] - s50[M_LDT_WIDE]);
        CHECK(s50[M_LDT_WIDE_L8] < s50[M_LEGACY] && s50[M_LDT_WIDE_L8] > s50[M_LDT_WIDE],
              "L=8 sits in between: %.1f dB better than the original", s50[M_LEGACY] - s50[M_LDT_WIDE_L8]);
        CHECK(secs[M_LDT_WIDE] < secs[M_LEGACY], "and costs less: %.0fx faster per trial rate",
              secs[M_LEGACY] / secs[M_LDT_WIDE]);
        selectivity(&s);
    }
    if (full) {
        SECTION("the paper's setup: N=4096, 64x overlap, R=-0.5");
        setup s = {.n = 65536, .N = 4096, .HX = 64, .R = -0.5, .flo = 0.02, .fhi = 0.45, .lband = 0.092};
        run(&s, 200, 50, -36, -16, s50);
        CHECK(s50[M_LDT_WIDE] < s50[M_LEGACY], "LDT (full band) better by %.1f dB", s50[M_LEGACY] - s50[M_LDT_WIDE]);
    }
    return tb_done("tb_vs_legacy");
}
