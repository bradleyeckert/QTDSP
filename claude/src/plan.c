/* plan.c -- the log-dispersion transform proper.
 *
 * ldt_plan_create() does everything that is independent of the trial chirp
 * rate: one FFT of the record, noise whitening, matched-filter weighting,
 * the split into coherent sub-bands.  ldt_dedisperse() then costs one phase
 * rotation per bin and nsub small inverse FFTs per trial rate.
 */
#include "ldt.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

struct ldt_plan {
    size_t n;          /* record length                                   */
    size_t nfft;       /* FFT length (power of two >= n)                  */
    size_t k0, k1;     /* band bins [k0, k1)                              */
    ldt_config cfg;
    double fref;
    ldt_cpx *xw;       /* [k1-k0] whitened, weighted spectrum             */
    double *w2;        /* [k1-k0] matched-filter weights, sum == 1        */
    double *g;         /* [k1-k0] dispersion shape g(nu), see below       */
    size_t *edges;     /* [nsub+1] sub-band boundaries, absolute bins     */
    size_t nout;       /* output samples per dedispersion                 */
    ldt_cpx *scratch;  /* [nout]                                          */
    double varnu;      /* C: weighted in-band variance of nu              */
    double sig2;       /* sigma_eff^2: variance of g orthogonal to nu     */
    double guard;      /* samples to distrust at each end of the record   */
    size_t nzap;       /* spectral-line bins removed                      */
};

static int cmp_double(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

/* Expected sample median of m unit exponentials (-> ln 2 for large m). */
static double median_bias(size_t m)
{
    double lo = 0.0, hi = 0.0;
    size_t r_lo = (m + 1) / 2, r_hi = m / 2 + 1;
    for (size_t j = 0; j < r_hi; j++) {
        double t = 1.0 / (double)(m - j);
        if (j < r_lo) lo += t;
        hi += t;
    }
    return 0.5 * (lo + hi);
}

ldt_config ldt_config_default(void)
{
    ldt_config c;
    c.flo = 0.02;
    c.fhi = 0.45;
    c.beta = 1.0;
    c.edge = 0.1;
    c.nsub = 1;
    c.osf = 2.0;
    c.whiten_seg = 1024;
    c.noise_var = 1.0;
    c.fref = 0.0;
    return c;
}

static double edge_taper(double f, double flo, double fhi, double edge)
{
    double g = 1.0;
    if (edge > 0.0) {
        double a = log(f / flo), b = log(fhi / f);
        if (a < 0.0 || b < 0.0) return 0.0;
        if (a < edge) { double s = sin(0.5 * LDT_PI * a / edge); g *= s * s; }
        if (b < edge) { double s = sin(0.5 * LDT_PI * b / edge); g *= s * s; }
    }
    return g;
}

void ldt_plan_free(ldt_plan *p)
{
    if (!p) return;
    free(p->xw); free(p->w2); free(p->g); free(p->edges); free(p->scratch);
    free(p);
}

ldt_plan *ldt_plan_create(const double *x, size_t n, const ldt_config *cfg)
{
    if (!x || !cfg || n < 16 || cfg->nsub < 1) return NULL;
    if (!(cfg->flo > 0.0 && cfg->fhi > cfg->flo && cfg->fhi < 0.5)) return NULL;

    ldt_plan *p = calloc(1, sizeof *p);
    if (!p) return NULL;
    p->n = n;
    p->cfg = *cfg;
    if (p->cfg.osf < 1.0) p->cfg.osf = 1.0;
    size_t N = p->nfft = ldt_next_pow2(n);
    p->k0 = (size_t)ceil(cfg->flo * (double)N);
    p->k1 = (size_t)floor(cfg->fhi * (double)N) + 1;
    if (p->k0 < 1) p->k0 = 1;
    if (p->k1 > N / 2) p->k1 = N / 2;
    size_t nb = p->k1 - p->k0;
    int L = cfg->nsub;
    if (nb < (size_t)(4 * L)) { free(p); return NULL; }

    ldt_cpx *X = malloc(N * sizeof *X);
    double *S = malloc(nb * sizeof *S);
    p->xw = malloc(nb * sizeof *p->xw);
    p->w2 = malloc(nb * sizeof *p->w2);
    p->g = malloc(nb * sizeof *p->g);
    p->edges = malloc(((size_t)L + 1) * sizeof *p->edges);
    if (!X || !S || !p->xw || !p->w2 || !p->g || !p->edges) {
        free(X); free(S); ldt_plan_free(p); return NULL;
    }

    /* 1. spectrum of the (zero-padded) record.  When whitening, fade the
     * two ends in over seg/2 samples: an abrupt start or stop would smear
     * any strong spectral line across the whole band. */
    size_t seg = cfg->whiten_seg;
    while (seg >= 16 && seg * 4 > n) seg >>= 1;
    size_t ramp = (cfg->whiten_seg && seg >= 16) ? seg / 2 : 0;
    double neff = 0.0;                               /* sum of window^2 */
    for (size_t i = 0; i < N; i++) {
        double v = i < n ? x[i] : 0.0, wn = i < n ? 1.0 : 0.0;
        if (i < n && ramp) {
            size_t d = i < n - 1 - i ? i : n - 1 - i;        /* distance to an end */
            if (d < ramp) {
                double s = sin(0.5 * LDT_PI * ((double)d + 0.5) / (double)ramp);
                wn = s * s;
            }
        }
        X[i].re = v * wn;
        X[i].im = 0.0;
        neff += wn * wn;
    }
    ldt_fft(X, N, 0);

    /* 2. noise PSD on the FFT grid.
     * Estimated from this same spectrum, so that whatever the end fades and
     * strong lines have done to it is included: split the band into blocks
     * of ~2N/seg bins, take the median periodogram value in each (a median
     * ignores the few bins a line occupies), and interpolate between block
     * centres.  Bins that still stand far above their surroundings are
     * spectral lines and are removed ("zapped"); a chirp never puts that
     * much power in one bin. */
    size_t nzap = 0;
    if (ramp) {
        size_t wb = 2 * N / seg;
        if (wb < 16) wb = 16;
        if (wb > nb / 2) wb = nb / 2;
        size_t nblk = nb / wb;
        double *med = malloc(nblk * sizeof *med), *ctr = malloc(nblk * sizeof *ctr);
        double *tmp = malloc(2 * wb * sizeof *tmp);
        if (!med || !ctr || !tmp) {
            free(med); free(ctr); free(tmp); free(X); free(S); ldt_plan_free(p); return NULL;
        }
        for (size_t b = 0; b < nblk; b++) {
            size_t a0 = b * wb, a1 = (b == nblk - 1) ? nb : a0 + wb, m = a1 - a0;
            for (size_t i = 0; i < m; i++) {
                const ldt_cpx *q = &X[p->k0 + a0 + i];
                tmp[i] = (q->re * q->re + q->im * q->im) / neff;
            }
            qsort(tmp, m, sizeof *tmp, cmp_double);
            double md = (m & 1) ? tmp[m / 2] : 0.5 * (tmp[m / 2 - 1] + tmp[m / 2]);
            med[b] = md / median_bias(m);
            ctr[b] = (double)a0 + 0.5 * (double)(m - 1);
        }
        size_t b = 0;
        for (size_t i = 0; i < nb; i++) {
            while (b + 2 < nblk && (double)i > ctr[b + 1]) b++;
            double v;
            if (nblk == 1 || (double)i <= ctr[0]) v = med[0];
            else if ((double)i >= ctr[nblk - 1]) v = med[nblk - 1];
            else {
                double fr = ((double)i - ctr[b]) / (ctr[b + 1] - ctr[b]);
                v = (1.0 - fr) * med[b] + fr * med[b + 1];
            }
            S[i] = v > 0.0 ? v : 1e-300;
        }
        free(med); free(ctr); free(tmp);
        p->guard = 0.5 * (double)seg;
    } else {
        double v = cfg->noise_var > 0.0 ? cfg->noise_var : 1.0;
        for (size_t i = 0; i < nb; i++) S[i] = v;
        p->guard = 0.0;
    }

    /* 3. matched-filter weights.  A chirp whose power spectrum goes as
     * nu^-beta, seen in noise of PSD S, is best detected with weights
     * w^2 ~ nu^-beta / S  (signal power over noise power, per bin). */
    double zap = log((double)nb) + 7.0;       /* ~1e-3 false zaps per record */
    double sum = 0.0;
    for (size_t i = 0; i < nb; i++) {
        double nu = (double)(p->k0 + i) / (double)N;
        double t = edge_taper(nu, cfg->flo, cfg->fhi, cfg->edge);
        const ldt_cpx *q = &X[p->k0 + i];
        p->w2[i] = t * t * pow(nu, -cfg->beta) / S[i];
        if (ramp && (q->re * q->re + q->im * q->im) / neff > zap * S[i]) {
            p->w2[i] = 0.0;
            nzap++;
        }
        sum += p->w2[i];
    }
    p->nzap = nzap;
    if (!(sum > 0.0)) { free(X); free(S); ldt_plan_free(p); return NULL; }
    for (size_t i = 0; i < nb; i++) p->w2[i] /= sum;

    /* 4. sub-bands carrying equal shares of the expected signal energy, so
     * that an unweighted sum of their powers is the right way to combine. */
    p->edges[0] = p->k0;
    p->edges[L] = p->k1;
    {
        double cum = 0.0;
        int j = 1;
        for (size_t i = 0; i < nb && j < L; i++) {
            cum += p->w2[i];
            while (j < L && cum >= (double)j / (double)L) {
                p->edges[j++] = p->k0 + i + 1;
            }
        }
        for (; j < L; j++) p->edges[j] = p->k1;
        for (j = 1; j <= L; j++)                       /* at least 2 bins each */
            if (p->edges[j] < p->edges[j - 1] + 2) p->edges[j] = p->edges[j - 1] + 2;
        if (p->edges[L] > p->k1) {                     /* degenerate: equal split */
            for (j = 0; j <= L; j++) p->edges[j] = p->k0 + nb * (size_t)j / (size_t)L;
        }
    }

    /* 5. whitened, weighted spectrum; each sub-band scaled so that its
     * output has unit noise variance:  E|X_k|^2 = N * S_k for a record
     * that is stationary across the whole FFT length. */
    size_t maxw = 0;
    for (int j = 0; j < L; j++) {
        size_t a = p->edges[j] - p->k0, b = p->edges[j + 1] - p->k0;
        double wj = 0.0;
        for (size_t i = a; i < b; i++) wj += p->w2[i];
        if (!(wj > 0.0)) wj = 1.0;
        for (size_t i = a; i < b; i++) {
            double sc = sqrt(p->w2[i] / wj / ((double)N * S[i]));
            p->xw[i].re = X[p->k0 + i].re * sc;
            p->xw[i].im = X[p->k0 + i].im * sc;
        }
        if (b - a > maxw) maxw = b - a;
    }
    free(X);
    free(S);

    /* 6. reference frequency and mismatch metric.
     * With h = nu ln nu, the dispersion phase is 2 pi D g(nu),
     *     g(nu) = nu ln(nu/fref) - nu + fref = h - (1 + ln fref) nu + fref.
     * Within sub-band j (share pj of the weight) let Var_j, Cov_j be weighted
     * moments.  An error dD in D and dt in time costs, to second order,
     *     1 - (2 pi)^2 sum_j pj Var_j(dD g + dt nu).
     * fref is chosen to kill the dD*dt cross term, so a wrong D broadens
     * the peak without moving it. */
    double Ah = 0.0, Bh = 0.0, C = 0.0;
    for (int j = 0; j < L; j++) {
        size_t a = p->edges[j] - p->k0, b = p->edges[j + 1] - p->k0;
        double s0 = 0, sn = 0, sh = 0, snn = 0, shh = 0, shn = 0;
        for (size_t i = a; i < b; i++) {
            double nu = (double)(p->k0 + i) / (double)N, h = nu * log(nu), w = p->w2[i];
            s0 += w; sn += w * nu; sh += w * h;
            snn += w * nu * nu; shh += w * h * h; shn += w * h * nu;
        }
        if (s0 <= 0.0) continue;
        double mn = sn / s0, mh = sh / s0;
        C  += snn - s0 * mn * mn;
        Ah += shh - s0 * mh * mh;
        Bh += shn - s0 * mh * mn;
    }
    double c = (C > 0.0) ? Bh / C : 1.0 + log(sqrt(cfg->flo * cfg->fhi));
    if (cfg->fref > 0.0) c = 1.0 + log(cfg->fref);
    p->fref = exp(c - 1.0);
    double A = Ah - 2.0 * c * Bh + c * c * C;
    double B = Bh - c * C;
    p->varnu = C;
    p->sig2 = (C > 0.0) ? A - B * B / C : A;
    if (p->sig2 < 0.0) p->sig2 = 0.0;
    for (size_t i = 0; i < nb; i++) {
        double nu = (double)(p->k0 + i) / (double)N;
        p->g[i] = nu * log(nu / p->fref) - nu + p->fref;
    }

    /* 7. output grid */
    size_t M = ldt_next_pow2((size_t)ceil(p->cfg.osf * (double)maxw));
    if (M > N) M = N;
    p->nout = M;
    p->scratch = malloc(M * sizeof *p->scratch);
    if (!p->scratch) { ldt_plan_free(p); return NULL; }
    return p;
}

size_t ldt_plan_nfft(const ldt_plan *p) { return p->nfft; }
size_t ldt_plan_nzap(const ldt_plan *p) { return p->nzap; }
size_t ldt_plan_nout(const ldt_plan *p) { return p->nout; }
double ldt_plan_dt(const ldt_plan *p)   { return (double)p->nfft / (double)p->nout; }
double ldt_plan_fref(const ldt_plan *p) { return p->fref; }
int    ldt_plan_nsub(const ldt_plan *p) { return p->cfg.nsub; }

void ldt_plan_band(const ldt_plan *p, size_t *k0, size_t *k1,
                   const double **w2, const size_t **edges)
{
    if (k0) *k0 = p->k0;
    if (k1) *k1 = p->k1;
    if (w2) *w2 = p->w2;
    if (edges) *edges = p->edges;
}

void ldt_dedisperse(ldt_plan *p, double omega, double *power, ldt_cpx *z)
{
    size_t M = p->nout, mask = M - 1;
    double D = 1.0 / omega;
    for (size_t m = 0; m < M; m++) power[m] = 0.0;
    for (int j = 0; j < p->cfg.nsub; j++) {
        memset(p->scratch, 0, M * sizeof *p->scratch);
        for (size_t k = p->edges[j]; k < p->edges[j + 1]; k++) {
            size_t i = k - p->k0;
            /* phase +2 pi D g(nu): cancels the chirp's -2 pi D g(nu).
             * Reduce to a fraction of a cycle before the trig call. */
            double cyc = D * p->g[i];
            cyc -= floor(cyc);
            double cs = cos(2.0 * LDT_PI * cyc), sn = sin(2.0 * LDT_PI * cyc);
            /* Bin k goes to slot k mod M.  The inverse FFT of size M then
             * samples the sub-band's output exactly at t = m * nfft / M. */
            ldt_cpx *q = &p->scratch[k & mask];
            q->re = p->xw[i].re * cs - p->xw[i].im * sn;
            q->im = p->xw[i].re * sn + p->xw[i].im * cs;
        }
        ldt_fft(p->scratch, M, 1);
        for (size_t m = 0; m < M; m++)
            power[m] += p->scratch[m].re * p->scratch[m].re
                      + p->scratch[m].im * p->scratch[m].im;
        if (z && p->cfg.nsub == 1) memcpy(z, p->scratch, M * sizeof *z);
    }
}

void ldt_valid_range(const ldt_plan *p, double omega, double *t_first, double *t_last)
{
    double D = 1.0 / omega;
    double da = D * log(p->cfg.flo / p->fref), db = D * log(p->cfg.fhi / p->fref);
    double dmin = da < db ? da : db, dmax = da < db ? db : da;
    if (t_first) *t_first = -dmin + p->guard;
    if (t_last)  *t_last = (double)(p->n - 1) - dmax - p->guard;
}

double ldt_dstep(const ldt_plan *p, double loss_db)
{
    double frac = 1.0 - pow(10.0, -fabs(loss_db) / 10.0);
    if (!(p->sig2 > 0.0)) return HUGE_VAL;
    return 2.0 * sqrt(frac) / (2.0 * LDT_PI * sqrt(p->sig2));
}

double ldt_pulse_rms(const ldt_plan *p)
{
    /* power falls as exp(-(2 pi dt)^2 C) near the peak */
    return p->varnu > 0.0 ? 1.0 / (2.0 * LDT_PI * sqrt(2.0 * p->varnu)) : HUGE_VAL;
}

double ldt_log10p(int nsub, double x)
{
    if (!(x > 0.0)) return 0.0;
    /* Q(L, x) = exp(-x) * sum_{j<L} x^j / j!, summed in the log domain */
    double lx = log(x), best = -HUGE_VAL, terms[512];
    int L = nsub < 1 ? 1 : (nsub > 512 ? 512 : nsub);
    for (int j = 0; j < L; j++) {
        terms[j] = (double)j * lx - lgamma((double)j + 1.0);
        if (terms[j] > best) best = terms[j];
    }
    double s = 0.0;
    for (int j = 0; j < L; j++) s += exp(terms[j] - best);
    double lnq = -x + best + log(s);
    return lnq < 0.0 ? -lnq / log(10.0) : 0.0;
}

void ldt_allpass(const double *x, double *y, size_t n, double omega,
                 double fref, double flo, double fhi, double edge, int dir)
{
    ldt_cpx *a = malloc(n * sizeof *a);
    if (!a) return;
    for (size_t i = 0; i < n; i++) { a[i].re = x[i]; a[i].im = 0.0; }
    ldt_fft(a, n, 0);
    double D = 1.0 / omega, sgn = dir >= 0 ? -1.0 : 1.0;
    a[0].re = a[0].im = 0.0;
    a[n / 2].re = a[n / 2].im = 0.0;
    for (size_t k = 1; k < n / 2; k++) {
        double nu = (double)k / (double)n;
        double t = (nu >= flo && nu <= fhi) ? sqrt(edge_taper(nu, flo, fhi, edge)) : 0.0;
        double cyc = D * (nu * log(nu / fref) - nu + fref);
        cyc -= floor(cyc);
        double cs = t * cos(2.0 * LDT_PI * cyc), sn = sgn * t * sin(2.0 * LDT_PI * cyc);
        double re = a[k].re * cs - a[k].im * sn;
        double im = a[k].re * sn + a[k].im * cs;
        a[k].re = re;      a[k].im = im;
        a[n - k].re = re;  a[n - k].im = -im;      /* keep the output real */
    }
    ldt_fft(a, n, 1);
    for (size_t i = 0; i < n; i++) y[i] = a[i].re / (double)n;
    free(a);
}

/* Arbitrary-length all-pass by overlap-save.  A frequency nu is delayed by
 * dir * D ln(nu/fref), so an output sample depends on input from `lead`
 * samples before it to `lag` samples after it.  Each block is run through
 * the circular ldt_allpass() and only the outputs free of wrap-around are
 * kept.  The band-edge tapers ring for a few multiples of 1/(edge * flo)
 * samples, which sets the guard. */
int ldt_allpass_long(const double *x, double *y, size_t n, double omega,
                     double fref, double flo, double fhi, double edge, int dir)
{
    if (!x || !y || omega == 0.0 || !(flo > 0.0 && fhi > flo && fhi < 0.5)) return -1;
    double D = 1.0 / omega * (dir >= 0 ? 1.0 : -1.0);
    double da = D * log(flo / fref), db = D * log(fhi / fref);
    double dmin = da < db ? da : db, dmax = da < db ? db : da;
    double guard = 8.0 / ((edge > 0.01 ? edge : 0.01) * flo);
    if (guard > 1e6) guard = 1e6;
    size_t lead = (size_t)ceil((dmax > 0 ? dmax : 0) + guard);
    size_t lag = (size_t)ceil((dmin < 0 ? -dmin : 0) + guard);
    size_t nb = ldt_next_pow2(4 * (lead + lag));
    if (nb < 4096) nb = 4096;
    size_t hop = nb - lead - lag;
    double *xb = malloc(nb * sizeof *xb), *yb = malloc(nb * sizeof *yb);
    if (!xb || !yb) { free(xb); free(yb); return -1; }
    for (size_t o = 0; o < n; o += hop) {
        /* block covers input [o - lead, o - lead + nb); zero outside the record */
        for (size_t i = 0; i < nb; i++) {
            size_t j = o + i;                      /* = input index + lead */
            xb[i] = (j >= lead && j - lead < n) ? x[j - lead] : 0.0;
        }
        ldt_allpass(xb, yb, nb, omega, fref, flo, fhi, edge, dir);
        size_t cnt = n - o < hop ? n - o : hop;
        memcpy(y + o, yb + lead, cnt * sizeof *y);
    }
    free(xb); free(yb);
    return 0;
}

void ldt_allpass_span(double omega, double fref, double flo, double fhi, int dir,
                      double *earliest, double *latest)
{
    double D = 1.0 / omega * (dir >= 0 ? 1.0 : -1.0);
    double da = D * log(flo / fref), db = D * log(fhi / fref);
    if (earliest) *earliest = da < db ? da : db;
    if (latest) *latest = da < db ? db : da;
}
