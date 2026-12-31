#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <time.h>

enum { N = 128, B = 8192 };
static double rows[B][N], output[B][2];

static uint64_t nanos(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return (uint64_t)t.tv_sec * 1000000000 + t.tv_nsec;
}

static void compute(const double *x, double *out) {
    double mean = 0, energy = 0, a = 0, b = 0;
    for (int i = 0; i < N; ++i) mean += x[i];
    mean /= N;
    for (int i = 0; i < N; ++i) {
        double d = x[i] - mean;
        energy += d * d;
        if (i >= 12) a += d * (x[i-12] - mean);
        if (i >= 24) b += d * (x[i-24] - mean);
    }
    double r = a / energy, s = fmax(0, b) / energy;
    out[0] = a < 0 ? 0 : N*(N+2)*(r*r/(N-12) + s*s/(N-24));
    out[1] = exp(-0.5*out[0]);
}

int main(void) {
    double x[144];
    for (int i = 0; i < 144; ++i) if (scanf("%lf", &x[i]) != 1) return 1;
    for (int i = 0; i < B; ++i)
        for (int j = 0; j < N; ++j) {
            int k = i%16+j;
            rows[i][j] = x[k+1]-x[k];
        }
    for (int run = 0; run < 12; ++run) {
        uint64_t t = nanos();
        for (int i = 0; i < B; ++i) compute(rows[i], output[i]);
        __asm__ volatile("" : : "r"(output) : "memory");
        uint64_t elapsed = nanos()-t;
        if (run >= 3) printf("%llu\n", (unsigned long long)elapsed);
    }
    for (int i = 0; i < B; ++i) printf("%.17e %.17e\n", output[i][0], output[i][1]);
}
