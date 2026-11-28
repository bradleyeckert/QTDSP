/* tb_psd -- stage 2: noise spectrum estimation, the input to whitening. */
#include "tb.h"

int main(void)
{
    ldt_rng r;
    ldt_rng_seed(&r, 11);
    size_t N = 1 << 18, seg = 1024, nb = seg / 2 + 1;
    double *x = tb_alloc(N, sizeof *x), *pm = tb_alloc(nb, sizeof *pm), *pd = tb_alloc(nb, sizeof *pd);

    SECTION("white noise, sigma = 2: PSD should read 4 everywhere");
    ldt_add_white(x, N, 2.0, &r);
    int nseg = ldt_psd_welch(x, N, seg, 0, pm);
    ldt_psd_welch(x, N, seg, 1, pd);
    double am = 0, ad = 0, rms = 0;
    for (size_t k = 2; k < nb - 2; k++) { am += pm[k]; ad += pd[k]; }
    am /= (double)(nb - 4); ad /= (double)(nb - 4);
    for (size_t k = 2; k < nb - 2; k++) rms += pow(pd[k] / 4.0 - 1, 2);
    rms = sqrt(rms / (double)(nb - 4));
    CHECK(nseg == (int)((N - seg) / (seg / 2) + 1), "%d segments", nseg);
    CHECK(fabs(am / 4 - 1) < 0.01, "mean estimator:   %.4f", am);
    CHECK(fabs(ad / 4 - 1) < 0.01, "median estimator: %.4f (bias-corrected)", ad);
    CHECK(rms < 0.10, "median estimator scatter per bin: %.1f%%", 100 * rms);

    SECTION("robustness: a loud 1%-duty burst should not move the median");
    for (size_t i = 100000; i < 100000 + N / 100; i++) x[i] += 40.0 * ldt_rng_gauss(&r);
    ldt_psd_welch(x, N, seg, 0, pm);
    ldt_psd_welch(x, N, seg, 1, pd);
    am = ad = 0;
    for (size_t k = 2; k < nb - 2; k++) { am += pm[k]; ad += pd[k]; }
    am /= (double)(nb - 4); ad /= (double)(nb - 4);
    CHECK(am / 4 > 3.0, "mean estimator is dragged to %.2f (x%.1f)", am, am / 4);
    CHECK(fabs(ad / 4 - 1) < 0.05, "median estimator stays at %.3f", ad);

    SECTION("a spectral line shows up as a line");
    memset(x, 0, N * sizeof *x);
    ldt_add_white(x, N, 1.0, &r);
    for (size_t i = 0; i < N; i++) x[i] += 10.0 * cos(2 * LDT_PI * 0.123 * (double)i);
    ldt_psd_welch(x, N, seg, 1, pd);
    size_t kl = (size_t)(0.123 * seg + 0.5);
    double far = 0;
    for (size_t k = kl + 8; k < kl + 40; k++) far += pd[k];
    far /= 32;
    CHECK(pd[kl] > 1000 && fabs(far - 1) < 0.1, "line bin %.0f, neighbourhood %.3f (noise = 1)", pd[kl], far);

    free(x); free(pm); free(pd);
    return tb_done("tb_psd");
}
