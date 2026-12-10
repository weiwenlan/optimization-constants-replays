/* Independent solver for the primitive-set saturation game (Erdos 872).
 * Players alternately pick an integer from {2..n} that keeps the chosen set
 * primitive; the game ends when the chosen set is a maximal primitive set.
 * Value = number of moves played; Prolonger maximises, Shortener minimises.
 * L(n): Prolonger moves first.  S(n): Shortener moves first.
 *
 * State: bitmask A of integers still legal (not chosen and comparable to no
 * chosen integer).  Choosing x removes x and everything comparable to it.
 * Reduction used (proved in the README): if k >= 2 legal integers are each
 * comparable to no other legal integer, then value(A) = 2*floor(k/2) +
 * value(A minus 2*floor(k/2) of them), since either player can answer one
 * such move by another (pairing), and such moves change nothing else.
 *
 * Search: alpha-beta (fail-soft) with a fixed-size, always-replace
 * transposition table of [lo, hi] bounds keyed by (A, side to move).
 * usage: ./game872 n_lo n_hi [log2_table_size] */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef unsigned __int128 u128;
static int m;                 /* number of elements: integers 2..n are bits 0..m-1 */
static u128 cmp[128];         /* cmp[i]: bit j set iff i+2, j+2 comparable (incl. i==j) */

typedef struct { uint64_t k0, k1; uint8_t side, lo, hi, used; } Slot;
static Slot *tab; static uint64_t tmask;

static inline int popc(u128 x) { return __builtin_popcountll((uint64_t)x) + __builtin_popcountll((uint64_t)(x >> 64)); }
static inline int low(u128 x) { uint64_t a = (uint64_t)x; return a ? __builtin_ctzll(a) : 64 + __builtin_ctzll((uint64_t)(x >> 64)); }
static inline uint64_t hsh(u128 x, int side) {
    uint64_t h = (uint64_t)x * 0x9E3779B97F4A7C15ULL ^ (uint64_t)(x >> 64) * 0xC2B2AE3D27D4EB4FULL ^ (uint64_t)side * 0x165667B19E3779F9ULL;
    h ^= h >> 29; h *= 0xBF58476D1CE4E5B9ULL; h ^= h >> 32; return h;
}

/* returns the exact value if alpha < value < beta, otherwise a bound on the correct side */
static int search(u128 A, int side, int alpha, int beta) {   /* side 1 = Prolonger to move */
    if (!A) return 0;
    u128 iso = 0;
    for (u128 t = A; t; t &= t - 1) { int i = low(t); if ((cmp[i] & A) == ((u128)1 << i)) iso |= (u128)1 << i; }
    int k = popc(iso), extra = 0;
    if (k >= 2) {
        u128 drop = iso;
        if (k & 1) drop &= drop - 1;            /* keep one isolated integer when k is odd */
        A &= ~drop; extra = k - (k & 1);
        if (!A) return extra;
    }
    alpha -= extra; beta -= extra;
    uint64_t h = hsh(A, side), s = h & tmask;
    int lo = 1, hi = popc(A);                   /* at least one move, at most |A| */
    Slot *e = &tab[s];
    if (e->used && e->k0 == (uint64_t)A && e->k1 == (uint64_t)(A >> 64) && e->side == side) { lo = e->lo; hi = e->hi; }
    if (lo == hi || lo >= beta) return extra + lo;
    if (hi <= alpha) return extra + hi;
    if (alpha < lo) alpha = lo;
    if (beta > hi) beta = hi;
    int a0 = alpha, b0 = beta;
    int best = side ? -1 : 1000;
    u128 tried[128]; int nt = 0;
    for (u128 t = A; t; t &= t - 1) {
        int i = low(t);
        u128 child = A & ~cmp[i];
        int dup = 0;
        for (int q = 0; q < nt; q++) if (tried[q] == child) { dup = 1; break; }
        if (dup) continue;
        tried[nt++] = child;
        int v = 1 + search(child, !side, alpha - 1, beta - 1);
        if (side) { if (v > best) best = v; if (best > alpha) alpha = best; }
        else      { if (v < best) best = v; if (best < beta) beta = best; }
        if (alpha >= beta) break;
    }
    if (best <= a0) hi = best; else if (best >= b0) lo = best; else lo = hi = best;
    e->k0 = (uint64_t)A; e->k1 = (uint64_t)(A >> 64); e->side = side; e->lo = lo; e->hi = hi; e->used = 1;
    return extra + best;
}

int main(int argc, char **argv) {
    int nlo = atoi(argv[1]), nhi = atoi(argv[2]), lg = argc > 3 ? atoi(argv[3]) : 26;
    tab = calloc((size_t)1 << lg, sizeof(Slot)); tmask = ((uint64_t)1 << lg) - 1;
    for (int n = nlo; n <= nhi; n++) {
        m = n - 1;
        for (int i = 0; i < m; i++) { cmp[i] = 0; for (int j = 0; j < m; j++) { int x = i + 2, y = j + 2; if (x % y == 0 || y % x == 0) cmp[i] |= (u128)1 << j; } }
        u128 all = m <= 0 ? 0 : (m == 128 ? ~(u128)0 : (((u128)1 << m) - 1));
        memset(tab, 0, sizeof(Slot) << lg);
        int L = search(all, 1, -1, 1000);
        memset(tab, 0, sizeof(Slot) << lg);
        int S = search(all, 0, -1, 1000);
        printf("%d %d %d\n", n, L, S); fflush(stdout);
    }
    return 0;
}
