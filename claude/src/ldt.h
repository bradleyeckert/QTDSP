/* ldt.h -- Log-Dispersion Transform
 *
 * A reworking of the QTDSP demodulator. An exponential chirp
 *
 *     f(t) = fref * exp(omega * (t - tc))
 *
 * is what an impulse at time tc looks like after passing through an all-pass
 * filter whose group delay is logarithmic in frequency:
 *
 *     delay(f) = D * ln(f / fref),      D = 1 / omega.
 *
 * Detecting such chirps is therefore *dedispersion*: undo that group delay
 * for a trial D and look for the impulse.  No resampling of the data is
 * needed; the "time warp" lives entirely in a phase factor applied to the
 * spectrum.  See MATH.md for the derivations.
 *
 * Units: time in samples, frequency in cycles/sample (0..0.5), omega in
 * e-folds of frequency per sample, D in samples per e-fold.
 * The original code's R is omega * N (N = its FFT length).
 *
 * Plain C11, no dependencies beyond libm.  No <complex.h> (so MSVC works).
 */
#ifndef LDT_H
#define LDT_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#define LDT_PI 3.14159265358979323846264338327950288

typedef struct { double re, im; } ldt_cpx;

/* ---------------------------------------------------------------- fft.c */
size_t ldt_next_pow2(size_t n);
/* In-place complex FFT, n a power of two.  Unnormalised in both directions:
 * inverse(forward(x)) == n * x. */
void ldt_fft(ldt_cpx *a, size_t n, int inverse);
void ldt_fft_cleanup(void);          /* free cached twiddle tables */

/* ---------------------------------------------------------------- rng.c */
typedef struct { uint64_t s[4]; int have_spare; double spare; } ldt_rng;
void   ldt_rng_seed(ldt_rng *r, uint64_t seed);
double ldt_rng_uniform(ldt_rng *r);  /* [0,1) */
double ldt_rng_gauss(ldt_rng *r);    /* N(0,1) */

/* -------------------------------------------------------------- synth.c */
typedef struct {
    double omega;   /* chirp rate, e-folds per sample (sign = direction)     */
    double tc;      /* time at which the chirp crosses fref (may be frac.)   */
    double fref;    /* reference frequency, cycles/sample                    */
    double flo;     /* chirp exists only while flo <= f <= fhi               */
    double fhi;
    double amp;     /* amplitude at f == fref                                */
    double beta;    /* power-spectrum tilt f^-beta: 1 = constant amplitude
                       ("pink" chirp), 0 = amplitude ~ sqrt(f) ("white")     */
    double phase0;  /* phase at t == tc, radians                             */
    double edge;    /* raised-cosine fade at the band edges, nepers of ln f  */
    double accel;   /* d2(ln f)/dt2, per sample^2: 0 for a pure exponential  */
    double jitter;  /* random-walk phase noise, rad per sqrt(sample)         */
} ldt_chirp;

/* Add a chirp to x[0..n).  rng may be NULL when jitter == 0. */
void ldt_add_chirp(double *x, size_t n, const ldt_chirp *c, ldt_rng *rng);
/* Add white Gaussian noise of standard deviation sigma. */
void ldt_add_white(double *x, size_t n, double sigma, ldt_rng *rng);
/* Add Gaussian noise with PSD ~ f^-alpha, scaled to std deviation sigma. */
int  ldt_add_colored(double *x, size_t n, double sigma, double alpha, ldt_rng *rng);

/* ---------------------------------------------------------------- psd.c */
/* Welch PSD estimate: Hann window, 50% overlap, segment length seg (power of
 * two).  psd[0..seg/2] in units of variance per sample, i.e. white noise of
 * variance s2 gives psd == s2 at every frequency.  use_median != 0 takes the
 * bias-corrected median across segments, which shrugs off transients and
 * strong chirps.  Returns the number of segments, or 0 on failure. */
int ldt_psd_welch(const double *x, size_t n, size_t seg, int use_median, double *psd);

/* --------------------------------------------------------------- plan.c */
typedef struct {
    double flo, fhi;    /* analysis band, cycles/sample                      */
    double beta;        /* assumed chirp tilt (see ldt_chirp.beta)           */
    double edge;        /* taper at the band edges, nepers of ln f           */
    int    nsub;        /* L: coherent sub-bands. 1 = fully coherent         */
    double osf;         /* output oversampling vs. widest sub-band (>= 1)    */
    size_t whiten_seg;  /* whitening resolution: the noise PSD is estimated
                           in steps of ~2/whiten_seg cycles/sample.
                           0 = no whitening, assume white noise              */
    double noise_var;   /* noise variance used when whiten_seg == 0          */
    double fref;        /* time reference frequency; 0 = choose so that an
                           error in D does not shift the peak in time        */
} ldt_config;

ldt_config ldt_config_default(void);

typedef struct ldt_plan ldt_plan;

/* Analyse x[0..n): FFT, whiten, weight.  Everything that does not depend on
 * the trial chirp rate is done here, once. */
ldt_plan *ldt_plan_create(const double *x, size_t n, const ldt_config *cfg);
void      ldt_plan_free(ldt_plan *p);

size_t ldt_plan_nfft(const ldt_plan *p);
size_t ldt_plan_nout(const ldt_plan *p);   /* output samples per dedispersion */
size_t ldt_plan_nzap(const ldt_plan *p);   /* spectral-line bins removed      */
double ldt_plan_dt(const ldt_plan *p);     /* input samples per output sample */
double ldt_plan_fref(const ldt_plan *p);
int    ldt_plan_nsub(const ldt_plan *p);
/* Band layout, for testbenches: bins [k0,k1), global weights w2 (sum == 1),
 * sub-band edges e[0..nsub] as absolute bin numbers. */
void   ldt_plan_band(const ldt_plan *p, size_t *k0, size_t *k1,
                     const double **w2, const size_t **edges);

/* Dedisperse for chirp rate omega.
 * power[m], m < nout, is the detection statistic at time m * dt:
 *     power = sum over sub-bands of |z_j|^2
 * With noise only it follows a Gamma(nsub, 1) law (mean nsub); for nsub == 1
 * that is a unit exponential.  A chirp crossing fref at time tc produces a
 * peak at tc for either sign of omega.
 * If z != NULL and nsub == 1, the complex output is stored there too. */
void ldt_dedisperse(ldt_plan *p, double omega, double *power, ldt_cpx *z);

/* Range of tc (in input samples) for which the whole in-band chirp lies
 * inside the record.  Outside it the statistic is still computed but is
 * built from a partial chirp. */
void ldt_valid_range(const ldt_plan *p, double omega, double *t_first, double *t_last);

/* Spacing of trial dispersions D = 1/omega such that a chirp falling midway
 * between two trials loses at most loss_db of its peak (small-mismatch
 * estimate; see MATH.md section 6). */
double ldt_dstep(const ldt_plan *p, double loss_db);
/* RMS width in time of the compressed pulse, input samples. */
double ldt_pulse_rms(const ldt_plan *p);

/* -log10 of the probability that noise alone gives a value >= power in ONE
 * cell (survival function of Gamma(nsub,1)). */
double ldt_log10p(int nsub, double power);

/* All-pass (de)dispersion of a real signal, n a power of two.
 * dir = +1: disperse   (impulse at tc -> chirp crossing fref at tc)
 * dir = -1: dedisperse (chirp -> impulse)
 * The band [flo,fhi] is kept with a sqrt-raised-cosine edge taper, so
 * disperse followed by dedisperse is a zero-phase band-pass filter. */
void ldt_allpass(const double *x, double *y, size_t n, double omega,
                 double fref, double flo, double fhi, double edge, int dir);

/* The same all-pass for a record of any length (overlap-save blocks; the
 * record is treated as silent outside [0, n)).  Returns 0 on success. */
int ldt_allpass_long(const double *x, double *y, size_t n, double omega,
                     double fref, double flo, double fhi, double edge, int dir);
/* How far the all-pass moves things: a click at time t comes out between
 * t + *earliest and t + *latest (samples; earliest <= 0 <= latest when
 * fref is inside the band). */
void ldt_allpass_span(double omega, double fref, double flo, double fhi, int dir,
                      double *earliest, double *latest);

/* ---------------------------------------------------------------- wav.c */
typedef struct {
    int rate;        /* samples per second            */
    int channels;
    size_t frames;   /* samples per channel           */
    double *data;    /* interleaved, nominally -1..1  */
} ldt_wav;
int  ldt_wav_read(const char *path, ldt_wav *w);                 /* 0 on success */
int  ldt_wav_write(const char *path, const ldt_wav *w, int as_float);
void ldt_wav_free(ldt_wav *w);

/* ------------------------------------------------------------- legacy.c */
/* Faithful port of the per-R inner loop of the original sim/sa_app.c
 * (input warp -> Hann -> FFT -> |.|^2 -> log-frequency warp -> staggered
 * accumulation), kept as a baseline to measure against.
 * Writes accumulated power / |R| (linear, not dB) to vout and returns the
 * number of points written.  *hv receives output points per hop. */
/* The original resampler (sim/tools.c compress, unfiltered path). */
void ldt_legacy_compress(const float *in, float *out, int length, float pitch,
                         float Prate, float Arate, float Ascale, int post);
size_t ldt_legacy_run(const float *x, size_t n, int N, int HX, double R,
                      float *vout, size_t vmax, double *hv);

/* ----------------------------------------------------------------- io.c */
/* Read the repo's text format: optional "<rate> <header>" first line, then
 * one sample per line.  Returns malloc'd samples, or NULL. */
double *ldt_read_text(const char *path, size_t *n, double *rate, char *header, size_t hlen);
/* Write a 24-bit BMP heat map of img[rows*cols] scaled from lo to hi. */
int ldt_write_bmp(const char *path, const double *img, size_t rows, size_t cols,
                  double lo, double hi);

#ifdef __cplusplus
}
#endif
#endif /* LDT_H */
