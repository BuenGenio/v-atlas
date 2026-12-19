/* kuca_pairs: certify the seven odd-seed counterexamples to Kuca's Conjecture 1.1.
 *
 * For each pair (a, b, s, P) below, regenerate V(a,b) from its seeds and check the
 * hypotheses of Lemma 2 of docs/certificates.md with m = 20000:
 *   1. every even member is below s and at most m;
 *   2. A(i) = A(i + P) for s <= i < s + m;
 *   3. every even n in [s + m, s + m + P - 1] has two distinct odd members x <= m
 *      with 2x < n and n - x a member.
 * The lemma then gives A(n) = A(n + P) for all n >= s. The program also checks that P
 * is the least period (no period P/q for a prime q | P) and that s is the earliest
 * onset (A(s-1) != A(s-1+P)), and prints the prefix size, the terms per period and
 * every even term.
 *
 * Build and run:  cc -O2 -o kuca_pairs kuca_pairs.c && ./kuca_pairs
 * Any other pair with finitely many even terms:  ./kuca_pairs a b s P [m [graph]]
 *   e.g. ./kuca_pairs 42 853 6640308 1706 153540,  or  ./kuca_pairs 15 23 136642014 23466656 20000 graph
 * Memory: about 170 MB for the largest pair; a few seconds in total.
 */
#include <stdio.h>
#include <stdlib.h>

static long M = 20000;   /* witness bound m; a fifth argument overrides it */

static const long CASES[][4] = {   /* a, b, onset s, fundamental difference P */
    {7, 9, 170520, 2218},
    {7, 13, 14062568, 575430},
    {9, 13, 16434, 404918},
    {9, 17, 5781016, 23120},
    {11, 19, 6368910, 8921640},
    {15, 17, 112012438, 768},
    {15, 23, 136642014, 23466656},
};

static int graph = 0;   /* "graph" as a sixth argument: also describe the generating graph */

static int check(long a, long b, long s, long P) {
    long L = s + M + P - 1;
    unsigned char *A = calloc(L + 1, 1);
    long *mem = malloc(sizeof(long) * 4000000), nm = 0;   /* smallest members, for even targets */
    long *odd = malloc(sizeof(long) * 200000), no = 0;    /* odd members <= M (witnesses) */
    long ev[64];
    int ne = 0;
    if (!A || !mem || !odd) { puts("out of memory"); return 0; }
    for (long n = 1; n <= L; n++) {
        int c = 0;
        if (n == a || n == b) c = 1;
        else if (n > b && (n & 1)) {            /* odd n: each pair has exactly one even summand */
            for (int i = 0; i < ne && c < 2; i++) c += A[n - ev[i]];
        } else if (n > b) {                     /* even n: smaller summand x <= n/2, x = y allowed */
            long i;
            for (i = 0; i < nm && c < 2 && 2 * mem[i] <= n; i++) c += A[n - mem[i]];
            if (c < 2 && i == nm && nm == 4000000) { puts("member pool exhausted"); return 0; }
        }
        if (c == 1) {
            A[n] = 1;
            if (nm < 4000000) mem[nm++] = n;
            if (n & 1) { if (n <= M) { if (no == 200000) { puts("witness pool full"); return 0; } odd[no++] = n; } }
            else if (ne < 64) ev[ne++] = n;
            else { puts("too many even terms"); return 0; }
        }
    }
    const char *why = NULL;
    if (ne == 0 || ev[ne - 1] >= s || ev[ne - 1] > M) why = "an even term at or beyond the onset";
    for (long i = s; !why && i < s + M; i++) if (A[i] != A[i + P]) why = "overlap";
    for (long n = s + M + ((s + M) & 1); !why && n <= L; n += 2) {
        int f = 0;
        for (long i = 0; i < no && f < 2 && 2 * odd[i] < n; i++) f += A[n - odd[i]];
        if (f < 2) why = "two small odd witnesses";
    }
    if (!why && A[s - 1] == A[s - 1 + P]) why = "onset is not the earliest";
    long r = P;
    for (long q = 2; !why && r > 1; q++) {
        if (q * q > r) q = r;
        if (r % q) continue;
        long d = P / q, same = 1;
        for (long i = 0; i < P && same; i++) same = A[s + i] == A[s + (i + d) % P];
        if (same) why = "a shorter period";
        while (r % q == 0) r /= q;
    }
    long T = 0, N = 0;
    for (long n = 1; n < s; n++) T += A[n];
    for (long n = s; n < s + P; n++) N += A[n];
    if (why) printf("FAIL V(%ld,%ld): %s\n", a, b, why);
    else {
        printf("PASS V(%ld,%ld)  onset %ld  P %ld  terms below onset %ld  per period %ld  even terms (%d):",
               a, b, s, P, T, N, ne);
        for (int i = 0; i < ne; i++) printf(" %ld", ev[i]);
        printf("\n");
        if (graph) {
            /* The tail is odd, so each occupied residue c has its parent c - e for the unique even term e
             * with c - e occupied (condition 2 of Lemma 1); peel leaves to find the cycles. */
            unsigned char *R = calloc(P, 1), *kids = calloc(P, 1), *gone = calloc(P, 1), *deg = malloc(P);
            int *par = malloc(sizeof(int) * P), *q = malloc(sizeof(int) * P), *dep = calloc(P, sizeof(int));
            long qh = 0, qt = 0, cyc = 0, leaf = 0, one = 0, more = 0, height = 0;
            for (long n = s; n < s + P; n++) if (A[n]) R[n % P] = 1;
            for (long c = 0; c < P; c++) if (R[c]) {
                int np = 0; long p = -1;
                for (int i = 0; i < ne; i++) { long u = ((c - ev[i]) % P + P) % P; if (R[u]) { np++; p = u; } }
                if (np != 1) { printf("FAIL residue %ld has %d parents\n", c, np); return 0; }
                par[c] = (int)p;
                kids[p]++;
            }
            for (long c = 0; c < P; c++) { deg[c] = kids[c]; if (R[c] && !kids[c]) q[qt++] = (int)c; }
            while (qh < qt) { long c = q[qh++]; gone[c] = 1; if (--deg[par[c]] == 0) q[qt++] = par[c]; }
            for (long c = 0; c < P; c++) if (R[c]) {
                if (!gone[c]) cyc++;
                else if (kids[c] == 0) leaf++;
                else if (kids[c] == 1) one++;
                else more++;
            }
            for (long i = qt - 1; i >= 0; i--) {
                long c = q[i];
                dep[c] = (gone[par[c]] ? dep[par[c]] : 0) + 1;
                if (dep[c] > height) height = dep[c];
            }
            printf("     graph: %ld residues on cycles; off them %ld leaves, %ld with one child, %ld with two or more; "
                   "height %ld\n", cyc, leaf, one, more, height);
            free(R); free(kids); free(gone); free(deg); free(par); free(q); free(dep);
        }
    }
    free(A); free(mem); free(odd);
    return why == NULL;
}

int main(int argc, char **argv) {
    int ok = 1;
    if (argc >= 5) {                         /* one case: a b s P [m [graph]] */
        if (argc > 5) M = atol(argv[5]);
        graph = argc > 6;
        return check(atol(argv[1]), atol(argv[2]), atol(argv[3]), atol(argv[4])) ? 0 : 1;
    }
    for (unsigned i = 0; i < sizeof CASES / sizeof CASES[0]; i++)
        ok &= check(CASES[i][0], CASES[i][1], CASES[i][2], CASES[i][3]);
    return ok ? 0 : 1;
}
