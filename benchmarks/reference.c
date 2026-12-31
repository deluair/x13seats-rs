// Single-threaded, local-linear STL for the unweighted panel specification.
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

enum { N = 6748, B = 49, P = 5, NS = 7, NL = 7, NT = 11 };
static double input[B][N];

static uint64_t nanos(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return (uint64_t)t.tv_sec * 1000000000 + t.tv_nsec;
}

static double tricube(int distance, int h) {
    double r = (double)distance / h;
    double u = 1.0 - r*r*r;
    return u*u*u;
}

// Boundary fits including the one-cycle extrapolations.
static double endpoint(const double *x, int n, int stride, int span, int t) {
    int left = t < span/2 ? 0 : n-span;
    int h = t < span/2 ? span-1-t : t-left;
    double w[NT], total = 0, mean = 0, var = 0, value = 0;
    for (int i = 0; i < span; ++i) {
        w[i] = tricube(abs(left+i-t), h);
        total += w[i];
    }
    for (int i = 0; i < span; ++i) {
        w[i] /= total;
        mean += w[i]*(left+i+1);
    }
    for (int i = 0; i < span; ++i) {
        double d = left+i+1-mean;
        var += w[i]*d*d;
    }
    double slope = sqrt(var) > .001*(n-1) ? (t+1-mean)/var : 0;
    for (int i = 0; i < span; ++i)
        value += w[i]*(1+slope*(left+i+1-mean))*x[(left+i)*stride];
    return value;
}

static void smooth(const double *restrict x, double *restrict y, int span, int stride) {
    int half = span/2, pad = stride == 1 ? 0 : stride;
    double w[NT], total = 0;
    for (int j = 1; j < span-1; ++j) {
        w[j] = tricube(abs(j-half), half);
        total += w[j];
    }
    for (int j = 1; j < span-1; ++j) w[j] /= total;
    int margin = half*stride;
    for (int i = margin; i < N-margin; ++i) y[pad+i] = w[half]*x[i];
    for (int j = 1; j < half; ++j) {
        double c = w[j];
        int lag = (half-j)*stride;
        for (int i = margin; i < N-margin; ++i)
            y[pad+i] += c*(x[i-lag]+x[i+lag]);
    }
    for (int k = 0; k < stride; ++k) {
        int n = (N-k+stride-1)/stride;
        for (int t = pad ? -1 : 0; t < half; ++t) {
            int r = n-1-t;
            y[pad+k+t*stride] = endpoint(x+k,n,stride,span,t);
            y[pad+k+r*stride] = endpoint(x+k,n,stride,span,r);
        }
    }
}

static void fit(const double *restrict x, double out[3][N]) {
    double *season = out[0], *trend = out[1], *work = out[2];
    double ext[N+2*P], a[N];
    for (int i = 0; i < N; ++i) trend[i] = 0;
    for (int step = 0; step < 5; ++step) {
        for (int i = 0; i < N; ++i) work[i] = x[i]-trend[i];
        smooth(work,ext,NS,P);
        // Combined P x P x 3 moving average.
        for (int i = 0; i < N; ++i) {
            double total = ext[i]+ext[i+2*P]+(3*P-2)*ext[i+P];
            for (int j = 1; j < P; ++j)
                total += (3*j)*(ext[i+j]+ext[i+2*P-j]);
            a[i] = total/(3*P*P);
        }
        smooth(a,work,NL,1);
        for (int i = 0; i < N; ++i) {
            season[i] = ext[P+i]-work[i];
            work[i] = x[i]-season[i];
        }
        smooth(work,trend,NT,1);
    }
    for (int i = 0; i < N; ++i) work[i] -= trend[i];
}

int main(void) {
    if (fread(input,sizeof input,1,stdin)!=1) return 1;
    for (int i = 0; i < 11; ++i) {
        uint64_t t = nanos();
        double (*out)[3][N] = malloc(B*sizeof *out);
        if (!out) return 1;
        for (int j = 0; j < B; ++j) fit(input[j],out[j]);
        __asm__ volatile("" : : "r"(out) : "memory");
        uint64_t ns = nanos()-t;
        if (i >= 2 && fwrite(&ns,sizeof ns,1,stdout)!=1) return 1;
        if (i == 10 && fwrite(out,sizeof *out,B,stdout)!=B) return 1;
        free(out);
    }
    return 0;
}
