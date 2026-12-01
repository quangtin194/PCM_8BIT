/* pcm8.c - PCM 8-bit tren Raspberry Pi 3 Model B
 * Bien dich: gcc -O2 -Wall -ffp-contract=off pcm8.c -o pcm8 -lm
 * Chay     : ./pcm8 <M>      (M = he so rut mau, fs = f_sim / M)
 * Luong tu : dai [-VMAX, VMAX], DELTA = 2*VMAX/LEVELS = 3/256
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <time.h>

#define LEVELS 256
#define VMAX   1.5                          /* bien do luong tu toi da */
#define DELTA  (3.0 / LEVELS)               /* buoc luong tu */

typedef struct { double b0, b1, b2, a1, a2; } Sec;

static double *read_double(const char *name, size_t *n)
{
    FILE *f = fopen(name, "rb");
    if (!f) { perror(name); exit(1); }
    fseek(f, 0, SEEK_END);
    *n = (size_t)ftell(f) / sizeof(double);
    fseek(f, 0, SEEK_SET);
    double *p = malloc(*n * sizeof(double));
    if (!p || fread(p, sizeof(double), *n, f) != *n) { puts("Loi doc file"); exit(1); }
    fclose(f);
    return p;
}

static void write_raw(const char *name, const void *p, size_t size, size_t n)
{
    FILE *f = fopen(name, "wb");
    if (!f) { perror(name); exit(1); }
    fwrite(p, size, n, f);
    fclose(f);
}

/* Mot luot loc: g * H(z), H la chuoi cac phan SOS (transposed DF-II) */
static void pass(double *x, size_t n, const Sec *s, int L, double g)
{
    for (size_t i = 0; i < n; i++) x[i] *= g;
    for (int k = 0; k < L; k++) {
        double z1 = 0.0, z2 = 0.0;
        for (size_t i = 0; i < n; i++) {
            double y = s[k].b0 * x[i] + z1;
            z1 = s[k].b1 * x[i] - s[k].a1 * y + z2;
            z2 = s[k].b2 * x[i] - s[k].a2 * y;
            x[i] = y;
        }
    }
}

static void reverse(double *x, size_t n)
{
    for (size_t i = 0; i < n / 2; i++) {
        double t = x[i]; x[i] = x[n - 1 - i]; x[n - 1 - i] = t;
    }
}

/* Loc hai chieu (xuoi - dao - xuoi - dao): pha bang 0, tuong duong filtfilt */
static void zero_phase(double *x, size_t n, const Sec *s, int L, double g)
{
    pass(x, n, s, L, g);  reverse(x, n);
    pass(x, n, s, L, g);  reverse(x, n);
}

static uint8_t quantize(double x)          /* luong tu hoa + ma hoa 8-bit */
{
    if (x >  VMAX) x =  VMAX;
    if (x < -VMAX) x = -VMAX;
    int q = (int)floor((x + VMAX) / DELTA);
    if (q > LEVELS - 1) q = LEVELS - 1;    /* x = +VMAX cho q = 256, ve 255 */
    return (uint8_t)q;
}

static double dequantize(uint8_t q)        /* giai ma: tam khoang luong tu */
{
    return -VMAX + (q + 0.5) * DELTA;
}

int main(int argc, char **argv)
{
    if (argc < 2) { puts("Cach dung: ./pcm8 <M>"); return 1; }
    size_t M = (size_t)atoi(argv[1]);
    if (M == 0) { puts("M phai > 0"); return 1; }

    size_t N, nc;
    double *x = read_double("input.bin", &N);
    double *c = read_double("sos.bin", &nc);
    int L = (int)c[0];
    double g = c[1];
    if (nc != (size_t)(2 + 6 * L)) { puts("sos.bin sai dinh dang"); return 1; }

    Sec *s = malloc(L * sizeof(Sec));
    for (int k = 0; k < L; k++) {
        const double *r = &c[2 + 6 * k];     /* [b0 b1 b2 1 a1 a2] */
        s[k].b0 = r[0]; s[k].b1 = r[1]; s[k].b2 = r[2];
        s[k].a1 = r[4]; s[k].a2 = r[5];
    }

    size_t Ns = (N + M - 1) / M;
    double  *xs   = malloc(Ns * sizeof(double));
    double  *xd   = malloc(Ns * sizeof(double));
    uint8_t *code = malloc(Ns);
    double  *xr   = malloc(N * sizeof(double));

    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);

    zero_phase(x, N, s, L, g);               /* 1. loc chong chong pho */
    for (size_t k = 0; k < Ns; k++) {
        xs[k]   = x[k * M];                  /* 2. lay mau */
        code[k] = quantize(xs[k]);           /* 3-4. luong tu + ma hoa */
        xd[k]   = dequantize(code[k]);       /* 5. giai ma */
    }
    for (size_t i = 0; i < N; i++) xr[i] = xd[i / M];    /* 6. giu bac 0 */
    zero_phase(xr, N, s, L, g);                          /*  loc khoi phuc */

    clock_gettime(CLOCK_MONOTONIC, &t1);
    double sec = (t1.tv_sec - t0.tv_sec) + (t1.tv_nsec - t0.tv_nsec) * 1e-9;

    write_raw("pcm_code.bin", code, 1, Ns);
    write_raw("sampled.bin", xs, sizeof(double), Ns);
    write_raw("decoded.bin", xd, sizeof(double), Ns);
    write_raw("recon.bin",   xr, sizeof(double), N);

    printf("N = %zu, Ns = %zu, L = %d\n", N, Ns, L);
    printf("Thoi gian xu ly: %.6f s (%.3f us/mau goc)\n", sec, sec * 1e6 / N);
    return 0;
}