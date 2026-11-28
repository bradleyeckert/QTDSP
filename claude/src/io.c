/* io.c -- text sample files in, BMP heat maps out. */
#include "ldt.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

double *ldt_read_text(const char *path, size_t *n, double *rate, char *header, size_t hlen)
{
    FILE *fp = fopen(path, "r");
    if (!fp) return NULL;
    size_t cap = 1 << 16, cnt = 0;
    double *x = malloc(cap * sizeof *x);
    char line[512];
    int first = 1;
    if (header && hlen) header[0] = '\0';
    while (x && fgets(line, sizeof line, fp)) {
        char *end;
        double v = strtod(line, &end);
        if (first) {
            first = 0;
            /* "<rate> <header>", "<header>", or just the first sample */
            char *q = end;
            while (*q == ' ' || *q == '\t') q++;
            int numeric = (end != line);
            int rest = (*q != '\0' && *q != '\n' && *q != '\r');
            if (!numeric || rest) {
                if (numeric && rate) *rate = v;
                if (header && hlen) {
                    const char *src = numeric ? q : line;
                    size_t len = strcspn(src, "\r\n");
                    if (len >= hlen) len = hlen - 1;
                    memcpy(header, src, len);
                    header[len] = '\0';
                }
                continue;
            }
        }
        if (end == line) continue;              /* blank or junk line */
        if (cnt == cap) {
            cap *= 2;
            double *t = realloc(x, cap * sizeof *x);
            if (!t) { free(x); x = NULL; break; }
            x = t;
        }
        x[cnt++] = v;
    }
    fclose(fp);
    if (x && n) *n = cnt;
    return x;
}

static void put32(unsigned char *p, uint32_t v)
{
    p[0] = (unsigned char)v; p[1] = (unsigned char)(v >> 8);
    p[2] = (unsigned char)(v >> 16); p[3] = (unsigned char)(v >> 24);
}

/* dark-to-bright perceptual ramp */
static void heat(double u, unsigned char *bgr)
{
    static const unsigned char stops[8][3] = {
        {0, 0, 4}, {40, 11, 84}, {101, 21, 110}, {159, 42, 99},
        {212, 72, 66}, {245, 125, 21}, {250, 193, 39}, {252, 255, 164}};
    if (!(u > 0.0)) u = 0.0;
    if (u > 1.0) u = 1.0;
    double s = u * 7.0;
    int i = (int)s;
    if (i > 6) i = 6;
    double f = s - (double)i;
    for (int c = 0; c < 3; c++) {
        double v = (1.0 - f) * stops[i][c] + f * stops[i + 1][c];
        bgr[2 - c] = (unsigned char)(v + 0.5);
    }
}

int ldt_write_bmp(const char *path, const double *img, size_t rows, size_t cols,
                  double lo, double hi)
{
    FILE *fp = fopen(path, "wb");
    if (!fp) return -1;
    size_t stride = (cols * 3 + 3) & ~(size_t)3;
    unsigned char hdr[54] = {0};
    hdr[0] = 'B'; hdr[1] = 'M';
    put32(hdr + 2, (uint32_t)(54 + stride * rows));
    put32(hdr + 10, 54);
    put32(hdr + 14, 40);
    put32(hdr + 18, (uint32_t)cols);
    put32(hdr + 22, (uint32_t)rows);
    hdr[26] = 1; hdr[28] = 24;
    put32(hdr + 34, (uint32_t)(stride * rows));
    fwrite(hdr, 1, 54, fp);
    unsigned char *line = calloc(stride, 1);
    if (!line) { fclose(fp); return -1; }
    double span = hi > lo ? hi - lo : 1.0;
    for (size_t r = rows; r-- > 0;) {            /* BMP rows run bottom-up */
        for (size_t c = 0; c < cols; c++)
            heat((img[r * cols + c] - lo) / span, line + 3 * c);
        fwrite(line, 1, stride, fp);
    }
    free(line);
    fclose(fp);
    return 0;
}
