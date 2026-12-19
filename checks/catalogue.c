/* catalogue: count the complete finite bricks of each width in the XOR (three-dot) model.
 *
 * Model: row t+1 is X_{t+1}(c) = X_t(c-1) xor X_t(c). An occupied site (t, a) has exactly one
 * occupied parent; its children are (t+1, a+1) when X_t(a+1) = 0 (a short step) and (t+1, a) when
 * X_t(a-1) = 0 (a long step). A complete brick is an occupied root with all its descendants, both
 * child tests recorded at every node. With A, B the largest short and long counts on root paths,
 * the brick depends only on the row-0 bits at columns -B-1 .. A+1: its width W = A + B + 3.
 *
 * For each W and each B = 0 .. W-3 the program tries every W-bit row with the root bit set, grows the
 * tree, rejects it if it leaves the rectangle, and keeps it if both maxima are attained. Trees are
 * compared exactly (their level masks relative to the root), so the output counts distinct shapes,
 * and checks that no shape arises from two placements (Theorem 2 of docs/bricks.md).
 *
 * Build and run:  cc -O2 -o catalogue catalogue.c && ./catalogue 20     (widths 3 .. 20)
 * Width 26 needs a few minutes. "./catalogue 15 --dump" prints every shape (for checks/bricks.py --shapes).
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAXW 40
typedef struct { uint64_t lvl[MAXW]; } Shape;
static int W_cmp;
static int cmp(const void *x, const void *y) { return memcmp(x, y, sizeof(uint64_t) * W_cmp); }

/* The table of docs/bricks.md; the program fails if it disagrees with any width it computes. */
static const long EXPECT[27] = {0, 0, 0, 1, 0, 1, 2, 2, 4, 7, 10, 19, 32, 55, 104, 184, 338, 631, 1166, 2184,
                                4100, 7695, 14518, 27444, 51930, 98532, 187246};

int main(int argc, char **argv) {
    int wmax = argc > 1 ? atoi(argv[1]) : 20;
    int dump = argc > 2 && !strcmp(argv[2], "--dump");   /* print every shape: width, then its level masks */
    if (wmax > MAXW - 1 || wmax > 62) { fprintf(stderr, "width at most %d\n", MAXW - 1); return 1; }
    long total = 0;
    if (!dump) printf("width  bricks\n");
    for (int W = 3; W <= wmax; W++) {
        uint64_t full = (1ULL << W) - 1;
        size_t cap = 1024, n = 0;
        Shape *found = malloc(cap * sizeof(Shape));
        for (int B = 0; B <= W - 3; B++) {
            int r = B + 1;                                   /* column of the root */
            for (uint64_t w = 0; w <= full; w++) {
                if (!((w >> r) & 1)) continue;
                uint64_t X = w, N = 1ULL << r;
                int t = 0, hitA = 0, hitB = 0, ok = 1;
                Shape s;
                memset(&s, 0, sizeof s);
                while (N) {
                    int lo = t + 1, hi = W - 2;              /* nodes must keep both probes inside */
                    if (lo > hi) { ok = 0; break; }
                    uint64_t inside = ((1ULL << (hi + 1)) - 1) & ~((1ULL << lo) - 1);
                    if (N & ~inside) { ok = 0; break; }
                    hitA |= (N >> hi) & 1;                   /* a node with a = A */
                    hitB |= (N >> lo) & 1;                   /* a node with b = B */
                    s.lvl[t] = N >> r;
                    uint64_t shortc = (N & ~(X >> 1)) << 1, longc = N & ~(X << 1);
                    if (shortc & longc) { fprintf(stderr, "a site with two occupied parents\n"); return 1; }
                    N = (shortc | longc) & full;
                    X = (X ^ (X << 1)) & full;
                    t++;
                }
                if (!(ok && hitA && hitB)) continue;
                if (n == cap) found = realloc(found, (cap *= 2) * sizeof(Shape));
                found[n++] = s;
            }
        }
        W_cmp = MAXW;
        qsort(found, n, sizeof(Shape), cmp);
        size_t distinct = n ? 1 : 0;
        for (size_t i = 1; i < n; i++) distinct += memcmp(&found[i], &found[i - 1], sizeof(Shape)) != 0;
        if (distinct != n) { printf("FAIL width %d: a shape with two placements\n", W); return 1; }
        if (W <= 26 && (long)distinct != EXPECT[W]) { printf("FAIL width %d: %zu, the table says %ld\n", W, distinct, EXPECT[W]); return 1; }
        if (dump) {
            for (size_t i = 0; i < n; i++) {
                printf("%d", W);
                for (int t = 0; t < MAXW && found[i].lvl[t]; t++) printf(" %llx", (unsigned long long)found[i].lvl[t]);
                printf("\n");
            }
        } else printf("%5d  %zu\n", W, distinct);
        total += distinct;
        free(found);
    }
    if (!dump) printf("total  %ld (each shape from exactly one placement; counts agree with docs/bricks.md)\n", total);
    return 0;
}
