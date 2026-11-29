/* wav.c -- minimal RIFF/WAVE reader and writer.
 * Reads 8/16/24/32-bit integer PCM and 32/64-bit float, any channel count.
 * Writes 16-bit PCM or 32-bit float.  Samples are doubles in [-1, 1],
 * interleaved by channel. */
#include "ldt.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static uint32_t rd32(const unsigned char *p)
{
    return (uint32_t)p[0] | (uint32_t)p[1] << 8 | (uint32_t)p[2] << 16 | (uint32_t)p[3] << 24;
}
static uint32_t rd16(const unsigned char *p) { return (uint32_t)p[0] | (uint32_t)p[1] << 8; }
static void wr32(unsigned char *p, uint32_t v)
{
    p[0] = (unsigned char)v; p[1] = (unsigned char)(v >> 8);
    p[2] = (unsigned char)(v >> 16); p[3] = (unsigned char)(v >> 24);
}
static void wr16(unsigned char *p, uint32_t v) { p[0] = (unsigned char)v; p[1] = (unsigned char)(v >> 8); }

void ldt_wav_free(ldt_wav *w)
{
    if (w) { free(w->data); w->data = NULL; w->frames = 0; }
}

int ldt_wav_read(const char *path, ldt_wav *w)
{
    memset(w, 0, sizeof *w);
    FILE *fp = fopen(path, "rb");
    if (!fp) return -1;
    unsigned char h[12], ck[8], fmt[40];
    int tag = 0, bits = 0, have_fmt = 0, rc = -1;
    if (fread(h, 1, 12, fp) != 12 || memcmp(h, "RIFF", 4) || memcmp(h + 8, "WAVE", 4)) goto out;
    while (fread(ck, 1, 8, fp) == 8) {
        uint32_t sz = rd32(ck + 4);
        if (!memcmp(ck, "fmt ", 4)) {
            uint32_t take = sz < sizeof fmt ? sz : (uint32_t)sizeof fmt;
            if (take < 16 || fread(fmt, 1, take, fp) != take) goto out;
            tag = (int)rd16(fmt);
            w->channels = (int)rd16(fmt + 2);
            w->rate = (int)rd32(fmt + 4);
            bits = (int)rd16(fmt + 14);
            if (tag == 0xFFFE && take >= 26) tag = (int)rd16(fmt + 24);   /* extensible: sub-format */
            have_fmt = 1;
            if (fseek(fp, (long)(sz - take) + (long)(sz & 1), SEEK_CUR)) goto out;
        } else if (!memcmp(ck, "data", 4)) {
            if (!have_fmt || w->channels < 1 || bits < 8 || bits % 8) goto out;
            if (!((tag == 1 && bits <= 32) || (tag == 3 && (bits == 32 || bits == 64)))) goto out;
            size_t bps = (size_t)bits / 8, cap = 1 << 16, cnt = 0;
            double *d = malloc(cap * sizeof *d);
            unsigned char buf[24576];                                      /* a multiple of 1,2,3,4,8 */
            size_t remain = (sz == 0 || sz == 0xFFFFFFFFu) ? (size_t)-1 : sz; /* streamed: to end of file */
            for (;;) {
                size_t ask = sizeof buf, got;
                if (remain != (size_t)-1 && ask > remain) ask = remain - remain % bps;
                if (!d || !ask || (got = fread(buf, 1, ask, fp)) < bps) break;
                if (remain != (size_t)-1) remain -= got;
                for (size_t i = 0; i + bps <= got; i += bps) {
                    const unsigned char *p = buf + i;
                    double v;
                    if (tag == 3 && bits == 32) { float f; uint32_t u = rd32(p); memcpy(&f, &u, 4); v = f; }
                    else if (tag == 3) { double f; uint64_t u = (uint64_t)rd32(p) | (uint64_t)rd32(p + 4) << 32; memcpy(&f, &u, 8); v = f; }
                    else if (bits == 8) v = ((double)p[0] - 128.0) / 128.0;
                    else if (bits == 16) v = (double)(int16_t)rd16(p) / 32768.0;
                    else if (bits == 24) v = (double)(int32_t)((uint32_t)p[0] << 8 | (uint32_t)p[1] << 16 | (uint32_t)p[2] << 24) / 2147483648.0;
                    else v = (double)(int32_t)rd32(p) / 2147483648.0;
                    if (cnt == cap) {
                        cap *= 2;
                        double *t = realloc(d, cap * sizeof *t);
                        if (!t) { free(d); d = NULL; break; }
                        d = t;
                    }
                    d[cnt++] = v;
                }
            }
            if (!d) goto out;
            w->data = d;
            w->frames = cnt / (size_t)w->channels;
            rc = 0;
            goto out;
        } else if (fseek(fp, (long)sz + (long)(sz & 1), SEEK_CUR)) {
            goto out;
        }
    }
out:
    fclose(fp);
    return rc;
}

int ldt_wav_write(const char *path, const ldt_wav *w, int as_float)
{
    FILE *fp = fopen(path, "wb");
    if (!fp) return -1;
    uint32_t bps = as_float ? 4 : 2, ch = (uint32_t)w->channels;
    uint32_t bytes = (uint32_t)(w->frames * ch * bps);
    unsigned char h[44];
    memcpy(h, "RIFF", 4);  wr32(h + 4, 36 + bytes);  memcpy(h + 8, "WAVEfmt ", 8);
    wr32(h + 16, 16);      wr16(h + 20, as_float ? 3 : 1);  wr16(h + 22, ch);
    wr32(h + 24, (uint32_t)w->rate);  wr32(h + 28, (uint32_t)w->rate * ch * bps);
    wr16(h + 32, ch * bps);  wr16(h + 34, bps * 8);
    memcpy(h + 36, "data", 4);  wr32(h + 40, bytes);
    fwrite(h, 1, 44, fp);
    size_t total = w->frames * ch;
    for (size_t i = 0; i < total; i++) {
        unsigned char b[4];
        if (as_float) {
            float f = (float)w->data[i];
            uint32_t u;
            memcpy(&u, &f, 4);
            wr32(b, u);
        } else {
            double v = w->data[i] * 32768.0;      /* matches the reader; +1.0 clips by one step */
            if (v > 32767.0) v = 32767.0;
            if (v < -32768.0) v = -32768.0;
            wr16(b, (uint32_t)(int32_t)lrint(v) & 0xFFFFu);
        }
        fwrite(b, 1, bps, fp);
    }
    if (bytes & 1) fputc(0, fp);
    fclose(fp);
    return 0;
}
