/* tb_legacy_timing -- where does the ORIGINAL algorithm put a chirp?
 *
 * The repo README's open "To Do" is that test chirps with positive R come
 * out with a slope in the image, corrected there by a fitted approximation.
 * Working through the indexing of sa_app.c gives the exact answer.  With
 * t0 the time at which the chirp passes the Nyquist frequency (it may only
 * do so by extrapolation), the peak appears at output sample
 *
 *     R < 0:   v = (N/2 - 2) + (H_V / H_X) * t0
 *     R > 0:   v =             (H_V / H_X) * (t0 - M(R))
 *
 * i.e. down-chirps are registered to the moment they LEAVE the analysed
 * band (one e-fold below Nyquist, N/|R| samples after t0) and up-chirps to
 * t0 minus the R-dependent block length M.  Both offsets vary with R, which
 * is the slope.  This testbench checks the two formulas against the port.
 */
#include "tb.h"

int main(void)
{
    enum { NREC = 16384, N = 1024, HX = 16 };
    double *x = tb_alloc(NREC, sizeof *x);
    float *xf = tb_alloc(NREC, sizeof *xf), *v = tb_alloc(NREC, sizeof *v);
    double Rs[] = {-0.6, -0.4, -0.25, 0.25, 0.4, 0.6};

    SECTION("peak position in the original's output vs. the closed form");
    for (size_t i = 0; i < sizeof Rs / sizeof *Rs; i++) {
        double R = Rs[i], t0 = R < 0 ? 3000.0 : 12000.0, hv;
        /* fref = 0.5 makes tc the (extrapolated) Nyquist crossing */
        ldt_chirp c = {.omega = R / N, .tc = t0, .fref = 0.5, .flo = 0.06, .fhi = 0.45,
                       .amp = 1000, .beta = 1, .edge = 0.1};
        memset(x, 0, NREC * sizeof *x);
        ldt_add_chirp(x, NREC, &c, NULL);
        for (int k = 0; k < NREC; k++) xf[k] = (float)x[k];
        size_t nv = ldt_legacy_run(xf, NREC, N, HX, R, v, NREC, &hv);
        size_t pk = 0;
        for (size_t k = 0; k < nv; k++) if (v[k] > v[pk]) pk = k;
        double M = -N * log(1 - N * (1 - exp(-fabs(R) / N))) / fabs(R);
        double pred = R < 0 ? (N / 2 - 2) + hv / HX * t0 : hv / HX * (t0 - M);
        double offset = R < 0 ? (N / 2 - 2) * HX / hv : -M;       /* in input samples */
        CHECK(fabs((double)pk - pred) <= 3.0,
              "R=%+.2f: peak at output %zu, formula %.1f; reads as t0 %+.0f samples (%+.2f N)", R, pk,
              pred, offset, offset / N);
    }
    NOTE("exact fix for sa_app.c: subtract (N/2-2) H_X/H_V from the time of each R<0 row and add M(R)");
    NOTE("to each R>0 row; every row is then referenced to the Nyquist crossing t0.");
    free(x); free(xf); free(v);
    return tb_done("tb_legacy_timing");
}
