/* tb_fft -- stage 0: the FFT everything else stands on. */
#include "tb.h"

static void dft(const ldt_cpx *in, ldt_cpx *out, size_t n, int inverse)
{
    double s = inverse ? 1.0 : -1.0;
    for (size_t k = 0; k < n; k++) {
        double re = 0, im = 0;
        for (size_t j = 0; j < n; j++) {
            double a = s * 2.0 * LDT_PI * (double)((k * j) % n) / (double)n;
            re += in[j].re * cos(a) - in[j].im * sin(a);
            im += in[j].re * sin(a) + in[j].im * cos(a);
        }
        out[k].re = re; out[k].im = im;
    }
}

int main(void)
{
    ldt_rng r;
    ldt_rng_seed(&r, 1);
    SECTION("FFT against a direct O(n^2) DFT");
    size_t sizes[] = {2, 8, 64, 1024, 4096};
    for (size_t s = 0; s < sizeof sizes / sizeof *sizes; s++) {
        size_t n = sizes[s];
        ldt_cpx *a = tb_alloc(n, sizeof *a), *b = tb_alloc(n, sizeof *b), *c = tb_alloc(n, sizeof *c);
        double en = 0;
        for (size_t i = 0; i < n; i++) {
            a[i].re = ldt_rng_gauss(&r); a[i].im = ldt_rng_gauss(&r);
            en += a[i].re * a[i].re + a[i].im * a[i].im;
            b[i] = a[i];
        }
        for (int inv = 0; inv < 2; inv++) {
            memcpy(b, a, n * sizeof *a);
            dft(a, c, n, inv);
            ldt_fft(b, n, inv);
            double err = 0, ref = 0;
            for (size_t i = 0; i < n; i++) {
                err += pow(b[i].re - c[i].re, 2) + pow(b[i].im - c[i].im, 2);
                ref += c[i].re * c[i].re + c[i].im * c[i].im;
            }
            CHECK(sqrt(err / ref) < 1e-12, "n=%zu %s: relative error %.2e", n,
                  inv ? "inverse" : "forward", sqrt(err / ref));
        }
        /* Parseval and round trip */
        memcpy(b, a, n * sizeof *a);
        ldt_fft(b, n, 0);
        double ef = 0;
        for (size_t i = 0; i < n; i++) ef += b[i].re * b[i].re + b[i].im * b[i].im;
        ldt_fft(b, n, 1);
        double rt = 0;
        for (size_t i = 0; i < n; i++)
            rt += pow(b[i].re / (double)n - a[i].re, 2) + pow(b[i].im / (double)n - a[i].im, 2);
        CHECK(fabs(ef / ((double)n * en) - 1.0) < 1e-12, "n=%zu Parseval: ratio-1 = %.2e", n,
              ef / ((double)n * en) - 1.0);
        CHECK(sqrt(rt / en) < 1e-12, "n=%zu round trip: relative error %.2e", n, sqrt(rt / en));
        free(a); free(b); free(c);
    }
    SECTION("a single complex tone lands in one bin");
    {
        size_t n = 1 << 16, k0 = 12345;
        ldt_cpx *a = tb_alloc(n, sizeof *a);
        for (size_t i = 0; i < n; i++) {
            double ph = 2.0 * LDT_PI * (double)((k0 * i) % n) / (double)n;
            a[i].re = cos(ph); a[i].im = sin(ph);
        }
        ldt_fft(a, n, 0);
        double leak = 0;
        for (size_t i = 0; i < n; i++)
            if (i != k0) leak += a[i].re * a[i].re + a[i].im * a[i].im;
        CHECK(fabs(a[k0].re - (double)n) < 1e-6 && sqrt(leak) / (double)n < 1e-10,
              "n=65536: bin value %.6f (want %zu), leakage %.2e", a[k0].re, n, sqrt(leak) / (double)n);
        free(a);
    }
    return tb_done("tb_fft");
}
