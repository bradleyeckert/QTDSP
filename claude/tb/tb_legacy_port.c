/* tb_legacy_port -- is the baseline really the original?
 *
 * Links the ORIGINAL sim/tools.c and compares its compress() against the
 * port in src/legacy.c, bit for bit, on the parameter sets the demodulator
 * actually uses.  (The surrounding per-R loop of sa_app.c lives inside its
 * main() and cannot be linked; it was transcribed by hand.)
 */
#include "tb.h"

/* from the original sim/tools.c */
void compress(float *in, float *out, int length, float pitch, float Prate,
              float Arate, float Ascale, int post);

int main(void)
{
    ldt_rng r;
    ldt_rng_seed(&r, 21);
    enum { NIN = 8192 };
    float *in = tb_alloc(NIN, sizeof *in), *a = tb_alloc(4096, sizeof *a), *b = tb_alloc(4096, sizeof *b);
    for (int i = 0; i < NIN; i++) in[i] = (float)(1000.0 * ldt_rng_gauss(&r));

    SECTION("input warp, as called for each R");
    double Rs[] = {-0.78, -0.5, -0.2, 0.2, 0.5, 0.78};
    int Ns[] = {1024, 4096};
    for (int ni = 0; ni < 2; ni++) {
        for (size_t ri = 0; ri < sizeof Rs / sizeof *Rs; ri++) {
            int N = Ns[ni];
            double R = Rs[ri];
            double M = -N * log(1 - N * (1 - exp(-fabs(R) / N))) / fabs(R);
            double lambda = exp(-R / N) - 1;
            float pitch = R > 0 ? (float)exp(M * R / N) : 1.0f;
            if (M + 8 > NIN) continue;
            compress(in, a, N, pitch, (float)lambda, (float)lambda, pitch, 0);
            ldt_legacy_compress(in, b, N, pitch, (float)lambda, (float)lambda, pitch, 0);
            CHECK(memcmp(a, b, (size_t)N * sizeof *a) == 0, "N=%d R=%+.2f (reads %.0f samples): %d outputs identical",
                  N, R, M, N);
        }
    }
    SECTION("output warp (log-frequency resampling)");
    for (int ni = 0; ni < 2; ni++) {
        int N = Ns[ni];
        double k = N * log(((double)N - 2) / ((double)N - 4));
        double zeta = exp(k / N) - 1;
        for (int i = 0; i < NIN; i++) in[i] = (float)fabs(in[i]);
        compress(in, a, N / 2 - 1, 1, (float)-zeta, 0, 1, 1);
        ldt_legacy_compress(in, b, N / 2 - 1, 1, (float)-zeta, 0, 1, 1);
        CHECK(memcmp(a, b, (size_t)(N / 2 - 1) * sizeof *a) == 0, "N=%d: %d outputs identical", N, N / 2 - 1);
    }
    free(in); free(a); free(b);
    return tb_done("tb_legacy_port");
}
