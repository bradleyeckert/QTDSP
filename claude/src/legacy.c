/* legacy.c -- the original QTDSP demodulator, ported for use as a baseline.
 *
 * This follows sim/tools.c compress() and the per-R loop of sim/sa_app.c
 * line for line (unfiltered path, gamma = 1), including the UQ8.24 index
 * arithmetic and single-precision data.  Only the plumbing differs: it works
 * on a caller-supplied buffer, uses this library's FFT, and returns linear
 * power instead of dB.
 */
#include "ldt.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* sim/tools.c compress(): resample by box integration with an exponentially
 * swept pitch.  post == 0 steps the pitch per input sample, post == 1 per
 * output sample. */
void ldt_legacy_compress(const float *in, float *out, int length, float pitch,
                         float Prate, float Arate, float Ascale, int post)
{
    pitch *= (float)0x1000000L;            /* indices are UQ8.24 */
    const float fs = 1.0f / (float)0x1000000L;
    uint32_t idx0 = 0, idx1 = 0;
    int pending = 1;
    float X0 = 0, X1 = *in++, Y;
    while (length) {
        if (pending) {
            pending = 0;
            X0 = X1;
            X1 = *in++;
            if (post == 0) pitch += pitch * Prate;
        }
        idx0 = idx1;
        idx1 += (uint32_t)lround((double)pitch);
        float frac0 = fs * (float)(0xFFFFFF & idx0);
        float frac1 = fs * (float)(0xFFFFFF & idx1);
        uint32_t k = 0xFF & ((idx1 >> 24) - (idx0 >> 24));
        switch (k) {
        case 0:
            Y = X0 * (frac1 - frac0);
            break;
        case 1:
            Y = X0 * (1 - frac0) + X1 * frac1;
            pending = 1;
            break;
        default:
            Y = X0 * (1 - frac0) + X1;
            while (k > 1) {
                X0 = X1;
                X1 = *in++;
                if (post == 0) pitch += pitch * Prate;
                k--;
                if (k > 1) Y += X1;
            }
            Y += X1 * frac1;
            pending = 1;
            break;
        }
        *out++ = Y * Ascale;
        if (post) pitch += pitch * Prate;
        Ascale += Ascale * Arate;
        length--;
    }
}

size_t ldt_legacy_run(const float *x, size_t n, int N, int HX, double R,
                      float *vout, size_t vmax, double *hv)
{
    if (N < 16 || (N & (N - 1)) || R == 0.0 || fabs(R) >= 0.99) return 0;
    const double gamma = 1.0;
    double k = N * log(((double)N - 2) / ((double)N - (2 + 2 / gamma)));
    int maxIdx = (int)((N / 2) * gamma);
    double zeta = exp(k / N) - 1;
    double M = -N * log(1 - N * (1 - exp(-fabs(R) / N))) / fabs(R);
    double lambda = exp(-R / N) - 1;
    double H_V = (double)HX * fabs(R) / k;
    float pitch = 1.0f;
    if (R > 0) pitch = (float)exp(M * R / N);
    if (hv) *hv = H_V;

    float *XW = malloc((size_t)N * sizeof *XW);
    float *mag2 = malloc((size_t)N * sizeof *mag2);
    float *W = malloc((size_t)N * sizeof *W);
    float *V = malloc((size_t)(N / 2) * sizeof *V);
    float *win = malloc((size_t)N * sizeof *win);
    ldt_cpx *U = malloc((size_t)N * sizeof *U);
    size_t nout = 0;
    if (!XW || !mag2 || !W || !V || !win || !U) goto done;

    for (int i = 0; i < N; i++) win[i] = (float)(1 - cos(2.0 * LDT_PI * i / (N - 1)));
    for (int i = 0; i < N / 2; i++) V[i] = 1;
    int vmask = N / 2 - 1;
    size_t need = (size_t)ceil(M) + 8;      /* input samples one block reads */
    size_t xoffset = 0;
    double voffset = 0;
    int ivoffset = 0;

    while (xoffset + need < n) {
        /* downsample (input warp) */
        ldt_legacy_compress(&x[xoffset], XW, N, pitch, (float)lambda, (float)lambda, pitch, 0);
        for (int i = 0; i < N; i++) { U[i].re = XW[i] * win[i]; U[i].im = 0.0; }
        ldt_fft(U, (size_t)N, 0);
        memset(mag2, 0, (size_t)N * sizeof *mag2);
        for (int i = 0; i < maxIdx; i++)
            mag2[(maxIdx - 1) - i] = (float)(U[i].re * U[i].re + U[i].im * U[i].im);
        /* upsample (output warp to log frequency) */
        memset(W, 0, (size_t)N * sizeof *W);
        double nextV = voffset + H_V;
        int vWidth = (int)nextV - (int)voffset;
        voffset = nextV;
        int Widxlast = maxIdx - 1;
        ldt_legacy_compress(mag2, W, Widxlast, 1, (float)-zeta, 0, 1, 1);
        /* correlate */
        for (int i = 0; i < Widxlast; i++) {
            if (R < 0) V[vmask & (ivoffset + i)] += W[(Widxlast - 1) - i];
            else       V[vmask & (ivoffset + i)] += W[i];
        }
        for (int i = 0; i < vWidth; i++) {
            if (nout < vmax) vout[nout++] = V[vmask & (i + ivoffset)] / (float)fabs(R);
            V[vmask & (i + ivoffset)] = 1;
        }
        xoffset += (size_t)HX;
        ivoffset += vWidth;
    }
done:
    free(XW); free(mag2); free(W); free(V); free(win); free(U);
    return nout;
}
