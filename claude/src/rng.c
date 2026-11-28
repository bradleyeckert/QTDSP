/* rng.c -- xoshiro256++ and a polar-method Gaussian.  Reproducible across
 * platforms, which the C library rand() is not. */
#include "ldt.h"
#include <math.h>

static uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }

static uint64_t splitmix(uint64_t *x)
{
    uint64_t z = (*x += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

void ldt_rng_seed(ldt_rng *r, uint64_t seed)
{
    for (int i = 0; i < 4; i++) r->s[i] = splitmix(&seed);
    r->have_spare = 0;
    r->spare = 0.0;
}

static uint64_t next(ldt_rng *r)
{
    uint64_t *s = r->s;
    uint64_t result = rotl(s[0] + s[3], 23) + s[0];
    uint64_t t = s[1] << 17;
    s[2] ^= s[0];  s[3] ^= s[1];  s[1] ^= s[2];  s[0] ^= s[3];
    s[2] ^= t;     s[3] = rotl(s[3], 45);
    return result;
}

double ldt_rng_uniform(ldt_rng *r)
{
    return (double)(next(r) >> 11) * (1.0 / 9007199254740992.0);
}

double ldt_rng_gauss(ldt_rng *r)
{
    if (r->have_spare) { r->have_spare = 0; return r->spare; }
    double u, v, s;
    do {
        u = 2.0 * ldt_rng_uniform(r) - 1.0;
        v = 2.0 * ldt_rng_uniform(r) - 1.0;
        s = u * u + v * v;
    } while (s >= 1.0 || s == 0.0);
    double m = sqrt(-2.0 * log(s) / s);
    r->spare = v * m;
    r->have_spare = 1;
    return u * m;
}
