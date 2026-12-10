/* Independent check of BKLNW Table 15 (Theorem 1b, theta form) on (e^b, XMAX]
 * for every row with e^b < XMAX, k = 1..5, both sides:
 *   lower:  x (1 - M_k / log^k x) <= theta(x)   (worst at x -> p-, theta = theta(p) - log p)
 *   upper:  theta(x) <= x (1 + M_k / log^k x)   (worst at x = p, or x -> T+ at a threshold T)
 * theta is accumulated over a segmented odd sieve with Kahan-compensated double
 * sums of glibc log(p); a rigorous error bound is reported alongside.
 * usage: ./bklnw XMAX [probe_prime] */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define NT 13
static const double T[NT] = {1e5, 5e5, 1e6, 5e6, 1e7, 5e7, 1e8, 1e9, 1e10, 19035709163.0, 2e10, 5e10, 1e11};
static const double MM[NT][5] = {
    {5.5316e-2, 6.4673e-1, 7.5612, 8.9346e1, 1.3441e5}, {2.6724e-2, 3.5744e-1, 4.7808, 6.3944e1, 1.3441e5},
    {2.3240e-2, 3.2309e-1, 4.4916, 6.2444e1, 1.3441e5}, {1.0236e-2, 1.5952e-1, 2.4860, 5.7184e1, 1.3441e5},
    {8.4725e-3, 1.3675e-1, 2.2071, 5.7184e1, 1.3441e5}, {3.8550e-3, 6.8701e-2, 1.2244, 5.7184e1, 1.3441e5},
    {2.7457e-3, 5.0612e-2, 9.4259e-1, 5.7184e1, 1.3441e5}, {9.5913e-4, 2.0087e-2, 4.2065e-1, 5.7184e1, 1.3441e5},
    {3.7787e-4, 8.7526e-3, 2.0274e-1, 5.7184e1, 1.3441e5}, {2.6773e-4, 6.3370e-3, 1.5000e-1, 5.7184e1, 1.3441e5},
    {2.4601e-4, 5.8365e-3, 1.3848e-1, 5.7184e1, 1.3441e5}, {1.8556e-4, 4.5722e-3, 1.1266e-1, 5.7184e1, 1.3441e5},
    {1.3392e-4, 3.4053e-3, 8.6589e-2, 5.7184e1, 1.3441e5}};

/* per segment s = (T[s], T[s+1]] (last: (T[NT-1], XMAX]) the max of g_k and its prime */
static double segmax[NT][2][5]; static uint64_t segarg[NT][2][5];
static double th = 0, comp = 0; static uint64_t nprimes = 0;

static inline void addlog(double v) { double y = v - comp, t = th + y; comp = (t - th) - y; th = t; nprimes++; }
static inline int seg_of(double x) { int s = -1; for (int i = 0; i < NT; i++) if (x > T[i]) s = i; return s; }

static void note(int s, int side, double x, double thx) {
    double L = log(x), lk = 1, d = side == 0 ? (x - thx) : (thx - x);
    for (int k = 0; k < 5; k++) {
        lk *= L;
        double g = d * lk / x;
        if (g > segmax[s][side][k]) { segmax[s][side][k] = g; segarg[s][side][k] = (uint64_t)x; }
    }
}

int main(int argc, char **argv) {
    uint64_t XMAX = (uint64_t)atof(argv[1]);
    uint64_t probe = argc > 2 ? strtoull(argv[2], 0, 10) : 0;
    for (int s = 0; s < NT; s++) for (int a = 0; a < 2; a++) for (int k = 0; k < 5; k++) segmax[s][a][k] = -1e300;
    uint64_t r = (uint64_t)sqrt((double)XMAX) + 2;
    char *small = calloc(r + 1, 1); uint64_t *bp = malloc(sizeof(uint64_t) * r); int nb = 0;
    for (uint64_t i = 2; i <= r; i++) if (!small[i]) { bp[nb++] = i; for (uint64_t j = i * i; j <= r; j += i) small[j] = 1; }
    const uint64_t SEG = 1 << 24;                 /* odd numbers per segment */
    uint8_t *sv = malloc(SEG);
    addlog(log(2.0));
    int tnext = 0;                                /* next threshold to pass */
    for (uint64_t lo = 3; lo <= XMAX; lo += 2 * SEG) {
        uint64_t hi = lo + 2 * SEG - 2; if (hi > XMAX) hi = XMAX;
        memset(sv, 1, SEG);
        for (int i = 1; i < nb; i++) {
            uint64_t p = bp[i]; if (p * p > hi) break;
            uint64_t st = p * p; if (st < lo) { st = ((lo + p - 1) / p) * p; if (!(st & 1)) st += p; }
            for (uint64_t j = st; j <= hi; j += 2 * p) sv[(j - lo) >> 1] = 0;
        }
        for (uint64_t n = lo; n <= hi; n += 2) {
            if (!sv[(n - lo) >> 1]) continue;
            /* thresholds strictly below n: record the right-limit point x -> T+ with theta(T) */
            while (tnext < NT && T[tnext] < (double)n) { note(tnext, 1, T[tnext], th); tnext++; }
            double lp = log((double)n);
            int s = seg_of((double)n);
            if (s >= 0) note(s, 0, (double)n, th);            /* x -> n-: theta(n-) = current th */
            if (n == probe) printf("probe p=%llu theta(p-)=%.6f g1(p-)=%.12e\n", (unsigned long long)n, th, ((double)n - th) * lp / n);
            addlog(lp);
            if (s >= 0) note(s, 1, (double)n, th);            /* x = n: theta(n) */
        }
    }
    double u = ldexp(1.0, -53);
    double err = nprimes * 2 * u * log((double)XMAX) + 2 * u * th + 1e-30;
    printf("XMAX=%llu primes=%llu theta(XMAX)=%.6f  error bound on theta <= %.3e\n", (unsigned long long)XMAX, (unsigned long long)nprimes, th, err);
    for (int j = 0; j < NT; j++) {
        if (T[j] >= XMAX) break;
        for (int a = 0; a < 2; a++) for (int k = 0; k < 5; k++) {
            double best = -1e300; uint64_t arg = 0;
            for (int s = j; s < NT; s++) if (segmax[s][a][k] > best) { best = segmax[s][a][k]; arg = segarg[s][a][k]; }
            /* error in g from the theta error: err * log^k(x)/x at the argmax */
            double ge = err * pow(log((double)arg), k + 1) / (double)arg;
            const char *v = best <= MM[j][k] - ge ? "ok" : (best > MM[j][k] + ge ? "FAILS" : "inconclusive");
            if (k < 3 || strcmp(v, "ok"))
                printf("row X0=%.11g k=%d %s: sup=%.8e at x~%llu  M=%.4e  slack=%.3e  [%s]\n", T[j], k + 1, a ? "upper" : "lower",
                       best, (unsigned long long)arg, MM[j][k], MM[j][k] - best, v);
        }
    }
    return 0;
}
