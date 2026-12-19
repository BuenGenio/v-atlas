/* threedot: Monte Carlo of descendant trees in the random three-dot (Ledrappier) field.
 *
 * Row 0 is independent fair bits; X_{t+1}(i) = X_t(i) xor X_t(i+1). An occupied site has exactly one
 * occupied parent among (i, t-1) and (i+1, t-1); each occupied root of row 0 (away from the edges)
 * collects its descendants for HMAX rows. Prints, over all roots:
 *   P(height >= h), with sqrt(h) * P (flat if the tail is h^(-1/2));
 *   P(size >= s), with the local exponent between decades (about -1/3 if the tail is s^(-1/3));
 *   P(width <= w), W = A + B + 3, to compare with the catalogue: P(W <= w) = sum_{j <= w} N_j 2^(1-j).
 * These are numerical evidence for the conjectured tails of docs/bricks.md, not a proof.
 *
 * Build and run:  cc -O2 -o threedot threedot.c -lm && ./threedot 400000 2048 1    (L, HMAX, seed)
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

/* splitmix64: its output function is nonlinear over GF(2). (A linear generator such as xorshift would make the
 * row a linear recurrence of rank 64, which this model, itself linear, would notice.) */
static uint64_t st;
static uint64_t rnd(void) {
    uint64_t z = (st += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

int main(int argc, char **argv) {
    long L = argc > 1 ? atol(argv[1]) : 400000;
    int HM = argc > 2 ? atoi(argv[2]) : 2048;
    st = (uint64_t)(argc > 3 ? atoll(argv[3]) : 1);
    unsigned char *X = malloc(L), *Y = malloc(L);
    int *lab = malloc(sizeof(int) * L), *nlab = malloc(sizeof(int) * L);
    int *sa = malloc(sizeof(int) * L), *sb = malloc(sizeof(int) * L), *na = malloc(sizeof(int) * L), *nb = malloc(sizeof(int) * L);
    long *S = calloc(L, sizeof(long));
    int *H = calloc(L, sizeof(int)), *A = calloc(L, sizeof(int)), *B = calloc(L, sizeof(int));
    long lo = HM + 2, hi = L - HM - 2;
    uint64_t word = 0;
    for (long i = 0; i < L; i++) {
        if (i % 64 == 0) word = rnd();
        X[i] = (word >> (i % 64)) & 1;
        lab[i] = (X[i] && i >= lo && i < hi) ? (int)i : -1;
        sa[i] = sb[i] = 0;
        if (lab[i] >= 0) S[i] = 1;
    }
    long len = L;
    for (int t = 0; t < HM; t++, len--) {
        for (long i = 0; i + 1 < len; i++) {
            Y[i] = X[i] ^ X[i + 1];
            nlab[i] = -1;
            if (!Y[i]) continue;
            long p = X[i] ? i : i + 1;                     /* the occupied parent */
            int r = lab[p];
            if (r < 0) continue;
            nlab[i] = r;
            na[i] = sa[p] + (p == i);                      /* short: same column */
            nb[i] = sb[p] + (p != i);                      /* long: one column left */
            S[r]++;
            H[r] = t + 1;
            if (na[i] > A[r]) A[r] = na[i];
            if (nb[i] > B[r]) B[r] = nb[i];
        }
        unsigned char *tx = X; X = Y; Y = tx;
        int *tl;
        tl = lab; lab = nlab; nlab = tl;
        tl = sa; sa = na; na = tl;
        tl = sb; sb = nb; nb = tl;
    }
    long roots = 0;
    for (long r = lo; r < hi; r++) roots += S[r] > 0;
    printf("%ld roots, rows 0..%d\n\n  h      P(height >= h)   sqrt(h) P\n", roots, HM);
    for (int h = 8; h <= HM / 2; h *= 4) {
        long c = 0;
        for (long r = lo; r < hi; r++) c += S[r] && H[r] >= h;
        printf("%5d    %.5f          %.3f\n", h, (double)c / roots, sqrt(h) * c / roots);
    }
    printf("\n  s        P(size >= s)    local exponent\n");
    double prev = 0;
    for (long s = 10; s <= 10000; s *= 10) {
        long c = 0;
        for (long r = lo; r < hi; r++) c += S[r] >= s;
        double p = (double)c / roots;
        if (prev > 0) printf("%7ld    %.5f         %.3f\n", s, p, log10(p / prev));
        else printf("%7ld    %.5f\n", s, p);
        prev = p;
    }
    printf("\n  w   P(width <= w)\n");
    for (int w = 3; w <= 17; w += 2) {
        long c = 0;
        for (long r = lo; r < hi; r++) c += S[r] && H[r] < HM && A[r] + B[r] + 3 <= w;
        printf("%3d   %.5f\n", w, (double)c / roots);
    }
    return 0;
}
