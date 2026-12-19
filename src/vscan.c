/* vscan: generate V(a,b) (or V(s1,...,sk)) through L, find its eventual period, and
 * check a finite certificate for it (docs/certificates.md).
 *
 * V(a,b): seeds a < b; each n > b, in increasing order, is accepted iff it has
 * exactly one unordered representation n = x + y, x <= y, x and y earlier terms
 * (x = y allowed). V(s1,...,sk): the same rule after the last seed.
 *
 * Engines (both exact greedy):
 *   bitset  add each accepted x's pairs to saturating 0/1/2+ bitsets: ~|A| L / 256 word ops.
 *   scan    count each n's representations directly, stopping at 2; odd n only need the
 *           even terms. Fast when even terms are few (Finch-type sequences).
 *
 * Output: one JSON object on stdout. With --cert FILE, a certificate case object
 * is written when the sequence is certified. This program is the untrusted
 * search; verify.py is the independent checker.
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef uint64_t u64;
typedef uint32_t u32;
#define GET(v, i) ((int)(((v)[(i) >> 6] >> ((i)&63)) & 1))
#define SETB(v, i) ((v)[(i) >> 6] |= (u64)1 << ((i)&63))

static long L;
static u64 *A; /* membership bitset; A[-1] exists and is 0 */
static long count, evens, last_even;
static long S[64];  /* the seeds, increasing */
static int nS;
/* Non-members n in (b, L]: starved (no representation) or crowded (two or more), by parity. */
static long starved[2], crowded[2], last_starved[2];

static void void_at(long n, int reps) {
    if (reps == 0) { starved[n & 1]++; last_starved[n & 1] = n; }
    else if (reps >= 2) crowded[n & 1]++;
}

static double now(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + 1e-9 * t.tv_nsec;
}

static long gcdl(long a, long b) {
    while (b) { long t = a % b; a = b; b = t; }
    return a;
}

static void accept(long n) {
    SETB(A, n);
    count++;
    if (!(n & 1)) { evens++; last_even = n; }
}

/* ---------- bitset engine ---------- */
static u64 *ONE, *TWO;

static void add_pairs(long x, long a) {
    long q = x >> 6, r = x & 63;
    long hi_bit = 2 * x < L ? 2 * x : L;
    long k0 = (x + a) >> 6, k1 = hi_bit >> 6;
    if (r == 0) {
        for (long k = k0; k <= k1; k++) {
            u64 s = A[k - q];
            TWO[k] |= ONE[k] & s;
            ONE[k] |= s;
        }
    } else {
        for (long k = k0; k <= k1; k++) {
            u64 s = (A[k - q] << r) | (A[k - q - 1] >> (64 - r));
            TWO[k] |= ONE[k] & s;
            ONE[k] |= s;
        }
    }
}

static int gen_bitset(void) {
    long W = (L >> 6) + 2, a = S[0];
    ONE = calloc(W, 8);
    TWO = calloc(W, 8);
    if (!ONE || !TWO) return -1;
    for (int i = 0; i < nS; i++) { accept(S[i]); add_pairs(S[i], a); }
    for (long n = S[nS - 1] + 1; n <= L; n++) {
        if (GET(ONE, n) && !GET(TWO, n)) { accept(n); add_pairs(n, a); }
        else void_at(n, GET(ONE, n) ? 2 : 0);
    }
    free(ONE); free(TWO);
    return 0;
}

/* ---------- scan engine ---------- */
static int gen_scan(long emax, double budget, const char **why) {
    long cap = 1024, nE = 0;
    long *E = malloc(cap * sizeof(long));
    double work = 0;
    for (int i = 0; i < nS; i++) { accept(S[i]); if (!(S[i] & 1)) E[nE++] = S[i]; }
    for (long n = S[nS - 1] + 1; n <= L; n++) {
        int c = 0;
        if (n & 1) { /* odd n = even + odd: each pair is found once, through its even part */
            long i = 0;
            for (; i < nE; i++)
                if (GET(A, n - E[i]) && ++c == 2) break;
            work += i + 1;
        } else { /* even n: pairs x <= n/2, any parity */
            long half = n >> 1, steps = 0;
            for (long w = 0; (w << 6) <= half && c < 2; w++) {
                u64 bits = A[w];
                while (bits) {
                    long x = (w << 6) + __builtin_ctzll(bits);
                    if (x > half) break;
                    steps++;
                    if (GET(A, n - x) && ++c == 2) break;
                    bits &= bits - 1;
                }
            }
            work += steps + 1;
        }
        void_at(n, c);
        if (c == 1) {
            accept(n);
            if (!(n & 1)) {
                if (nE == emax) { *why = "too many even terms for the scan engine"; free(E); return 1; }
                if (nE == cap) E = realloc(E, (cap *= 2) * sizeof(long));
                E[nE++] = n;
            }
        }
        /* Finch-type sequences cost ~20 steps per n; abort early on the others. */
        if (work > budget * n + 5e7) { *why = "scan engine work budget exceeded"; free(E); return 1; }
    }
    free(E);
    return 0;
}

/* ---------- exact cyclic convolution by NTT mod 15*2^27+1 ---------- */
#define MOD 2013265921u
static u32 mpow(u64 b, u64 e) {
    u64 r = 1;
    b %= MOD;
    while (e) { if (e & 1) r = r * b % MOD; b = b * b % MOD; e >>= 1; }
    return (u32)r;
}

static void ntt(u32 *v, long n, int inverse) {
    for (long i = 1, j = 0; i < n; i++) {
        long bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) { u32 t = v[i]; v[i] = v[j]; v[j] = t; }
    }
    for (long len = 2; len <= n; len <<= 1) {
        u32 w = mpow(31, (MOD - 1) / len);
        if (inverse) w = mpow(w, MOD - 2);
        long h = len >> 1;
        u32 *tw = malloc(h * sizeof(u32));
        tw[0] = 1;
        for (long k = 1; k < h; k++) tw[k] = (u64)tw[k - 1] * w % MOD;
        for (long i = 0; i < n; i += len)
            for (long k = 0; k < h; k++) {
                u32 x = v[i + k], y = (u64)v[i + k + h] * tw[k] % MOD;
                v[i + k] = x + y >= MOD ? x + y - MOD : x + y;
                v[i + k + h] = x >= y ? x - y : x + MOD - y;
            }
        free(tw);
    }
    if (inverse) {
        u32 ni = mpow(n, MOD - 2);
        for (long i = 0; i < n; i++) v[i] = (u64)v[i] * ni % MOD;
    }
}

static long nsize;           /* NTT length, a power of two >= 2P */
static u32 *Rhat, *work_buf; /* transform of the R indicator; scratch */

/* out[c] = sum_i u[i] * Rind[(c - i) mod P], exactly (all sums < MOD). */
static void conv_R(const u32 *u, long P, u32 *out) {
    memset(work_buf, 0, nsize * sizeof(u32));
    memcpy(work_buf, u, P * sizeof(u32));
    ntt(work_buf, nsize, 0);
    for (long i = 0; i < nsize; i++) work_buf[i] = (u64)work_buf[i] * Rhat[i] % MOD;
    ntt(work_buf, nsize, 1);
    for (long c = 0; c < P; c++) out[c] = work_buf[c] + work_buf[c + P];
}

static int cmp_long(const void *x, const void *y) {
    long a = *(const long *)x, b = *(const long *)y;
    return (a > b) - (a < b);
}

static void json_list(FILE *f, const long *v, long n) {
    fputc('[', f);
    for (long i = 0; i < n; i++) fprintf(f, i ? ",%ld" : "%ld", v[i]);
    fputc(']', f);
}

int main(int argc, char **argv) {
    if (argc < 3 || (!strchr(argv[1], ',') && argc < 4)) {
        fprintf(stderr, "usage: vscan a b L | vscan s1,s2,...,sk L\n"
                        "       [--engine auto|bitset|scan] [--cert FILE] [--bits FILE] [--edges FILE] [--maxP P]\n");
        return 2;
    }
    int argi;
    if (strchr(argv[1], ',')) { /* a seed list */
        for (char *q = argv[1]; *q && nS < 64; ) {
            S[nS++] = strtol(q, &q, 10);
            if (*q == ',') q++;
        }
        L = atol(argv[2]);
        argi = 3;
    } else {
        S[0] = atol(argv[1]); S[1] = atol(argv[2]); nS = 2;
        L = atol(argv[3]);
        argi = 4;
    }
    long a = S[0], b = S[1], last = S[nS - 1], g = 0;
    const char *cert = NULL, *engine = "auto", *bits = NULL, *edges = NULL;
    long maxP = L / 2 - 32, maxP_analyse = 1L << 25;
    for (int i = argi; i + 1 < argc; i += 2) {
        if (!strcmp(argv[i], "--cert")) cert = argv[i + 1];
        else if (!strcmp(argv[i], "--bits")) bits = argv[i + 1];
        else if (!strcmp(argv[i], "--edges")) edges = argv[i + 1];
        else if (!strcmp(argv[i], "--maxP")) maxP = atol(argv[i + 1]);
        else if (!strcmp(argv[i], "--engine")) engine = argv[i + 1];
        else { fprintf(stderr, "unknown option %s\n", argv[i]); return 2; }
    }
    for (int i = 0; i < nS; i++) {
        g = gcdl(S[i], g);
        if (S[i] <= 0 || (i && S[i] <= S[i - 1])) { fprintf(stderr, "seeds must be positive and increasing\n"); return 2; }
    }
    if (nS < 2 || g != 1 || !(last < L / 4)) {
        fprintf(stderr, "need at least two seeds with gcd 1 and the last seed below L/4\n");
        return 2;
    }
    long W = (L >> 6) + 2;
    u64 *Araw = calloc(W + 1, 8);
    if (!Araw) { fprintf(stderr, "out of memory\n"); return 3; }
    A = Araw + 1;

    double t0 = now();
    const char *note = NULL;
    int rc;
    if (!strcmp(engine, "scan") || !strcmp(engine, "auto")) rc = gen_scan(1L << 20, 400.0, &note);
    else if (!strcmp(engine, "bitset")) rc = gen_bitset();
    else { fprintf(stderr, "unknown engine\n"); return 2; }
    if (rc == 1 && !strcmp(engine, "auto")) { /* not Finch-type: start again with the bitset engine */
        memset(Araw, 0, (W + 1) * 8);
        count = evens = last_even = 0;
        memset(starved, 0, sizeof starved); memset(crowded, 0, sizeof crowded);
        memset(last_starved, 0, sizeof last_starved);
        engine = "auto:bitset";
        rc = gen_bitset();
    } else if (!strcmp(engine, "auto")) engine = "auto:scan";
    if (rc < 0) { fprintf(stderr, "out of memory\n"); return 3; }
    double t_gen = now() - t0;
    if (bits && rc == 0) { /* bit n of the file is bit (n & 7) of byte (n >> 3), n = 0..L */
        FILE *fb = fopen(bits, "wb");
        if (!fb) { perror(bits); return 4; }
        unsigned char *bytes = (unsigned char *)A; /* little-endian words: byte order matches */
        fwrite(bytes, 1, (size_t)(L >> 3) + 1, fb);
        fclose(fb);
    }
    if (rc == 1) { /* aborted scan: report and stop */
        printf("{\"a\":%ld,\"b\":%ld,\"seeds\":", a, b);
        json_list(stdout, S, nS);
        printf(",\"L\":%ld,\"engine\":\"%s\",\"status\":\"aborted\",\"note\":\"%s\","
               "\"gen_seconds\":%.3f}\n", L, engine, note, t_gen);
        return 0;
    }

    /* Period search: the smallest p whose periodic window [s, L] holds p + 64
     * matched comparisons. Small p can match by chance, so below 64 keep looking. */
    long P = 0, n0 = 0, maxT = 0, N1 = 0, N2 = 0, Nuse = 0, Mstar = 0;
    long tail_starved = 0, tail_crowded = 0, tail_starved_even = 0;
    u32 *TC = NULL; /* for c in R: the unique t in T with c - t in R (condition (ii)) */
    const char *status = "undetermined", *lemma = NULL;
    long nT = 0, nR = 0, Teven = 0, Reven = 0, RRsize = 0;
    int cond_ok = -1, minimal = -1;
    long *T = NULL, *R = NULL;
    double t1 = now();
    long trail_p = 0, trail_window = 0, best_excess = -1; /* persistence: longest periodic window ending at L */
    for (long p = 1; p <= maxP; p++) {
        long j = L - p;
        while (j > last && GET(A, j) == GET(A, j + p)) j--;
        long s = j + 1;
        if (L - s + 1 >= 2 * p + 64 && L - s + 1 > best_excess) { /* a significant window: two periods + 64 */
            best_excess = L - s + 1; trail_p = p; trail_window = L - s + 1;
        }
        if (L - s + 1 < 2 * p + 64 || L - s + 1 < (L >> 6)) continue; /* too short to mean much */
        if (p > maxP_analyse) { P = p; n0 = s; status = "periodic_too_large"; break; }

        long mt = s - 1;
        while (mt > 0 && !GET(A, mt)) mt--;
        long base = 2 * mt + 1 > mt + s ? 2 * mt + 1 : mt + s;
        long n1 = base > 2 * s + 4 * p ? base : 2 * s + 4 * p;

        /* Residues, R+R, f, and condition (iii), all by exact convolution. */
        long ntT = 0, ntR = 0;
        for (long n = 1; n < s; n++) ntT += GET(A, n);
        long *tT = malloc(8 * (ntT + 1)), *tR = malloc(8 * (p + 1));
        char *inR = calloc(p, 1);
        ntT = 0;
        for (long n = 1; n < s; n++) if (GET(A, n)) tT[ntT++] = n;
        for (long n = s; n < s + p; n++) if (GET(A, n)) inR[n % p] = 1;
        for (long c = 0; c < p; c++) if (inR[c]) tR[ntR++] = c;

        nsize = 1;
        while (nsize < 2 * p) nsize <<= 1;
        Rhat = calloc(nsize, sizeof(u32));
        work_buf = malloc(nsize * sizeof(u32));
        u32 *u = calloc(p, sizeof(u32)), *rr = malloc(p * sizeof(u32)), *f = malloc(p * sizeof(u32));
        for (long c = 0; c < p; c++) Rhat[c] = inR[c];
        ntt(Rhat, nsize, 0);
        for (long c = 0; c < p; c++) u[c] = inR[c];
        conv_R(u, p, rr);
        memset(u, 0, p * sizeof(u32));
        for (long i = 0; i < ntT; i++) u[tT[i] % p]++;
        conv_R(u, p, f);
        int ok = 1;
        long rrs = 0, ts = 0, tc = 0, tse = 0;
        for (long c = 0; c < p; c++) {
            rrs += rr[c] > 0;
            if ((int)inR[c] != (rr[c] == 0 && f[c] == 1)) ok = 0;
            if (!inR[c] && rr[c] == 0 && f[c] == 0) { ts++; tse += !(c & 1); }
            else if (!inR[c]) tc++;
        }
        /* Under (ii) each c in R has exactly one t in T with c - t in R, so the sum of the T
         * terms in each residue class, convolved with R, is that t exactly. */
        u32 *tcv = NULL;
        if (ok) {
            tcv = malloc(p * sizeof(u32));
            memset(u, 0, p * sizeof(u32));
            for (long i = 0; i < ntT; i++) {
                long r = tT[i] % p;
                u[r] = (u32)(((u64)u[r] + (u64)tT[i]) % MOD);
            }
            conv_R(u, p, tcv);
        }
        if (!ok && L - s + 1 < L / 16) { /* a short window that fails (ii): chance, keep looking */
            free(u); free(rr); free(f); free(Rhat); free(work_buf); free(tcv);
            free(tT); free(tR); free(inR);
            continue;
        }
        /* Smallest M in [s, s+2p-1] with >= 2 tail x <= M, c - x in R, for all c in R+R. */
        long lo = s, hi = s + 2 * p - 1;
        while (lo < hi) {
            long M = (lo + hi) / 2;
            memset(u, 0, p * sizeof(u32));
            for (long x = s; x <= M; x++) if (GET(A, x)) u[x % p]++;
            conv_R(u, p, f);
            int good = 1;
            for (long c = 0; c < p && good; c++) if (rr[c] && f[c] < 2) good = 0;
            if (good) hi = M; else lo = M + 1;
        }
        long n2 = base > 2 * lo ? base : 2 * lo;
        free(u); free(rr); free(f); free(Rhat); free(work_buf);

        if (ok && (n1 <= L || n2 <= L)) {
            P = p; n0 = s; maxT = mt; N1 = n1; N2 = n2; Mstar = lo; cond_ok = ok;
            tail_starved = ts; tail_crowded = tc; tail_starved_even = tse;
            T = tT; R = tR; nT = ntT; nR = ntR; RRsize = rrs; TC = tcv;
            Nuse = n1 <= L ? n1 : n2;
            lemma = n1 <= L ? "v1" : "v2";
            status = "certified";
            /* Minimal period: R is not invariant under P/q for any prime q | P. */
            minimal = 1;
            long m = P;
            for (long q = 2; q <= m; q++) {
                if (m % q) continue;
                while (m % q == 0) m /= q;
                long d = P / q, inv = 1;
                for (long i = 0; i < nR && inv; i++) inv = inR[(R[i] + d) % P];
                if (inv) minimal = 0;
            }
            for (long i = 0; i < nT; i++) Teven += !(T[i] & 1);
            for (long i = 0; i < nR; i++) Reven += !(R[i] & 1);
            free(inR);
            break;
        }
        free(tT); free(tR); free(inR); free(tcv);
        if (p >= 64) { /* a real periodic window that does not certify yet */
            P = p; n0 = s; maxT = mt; N1 = n1; N2 = n2; cond_ok = ok;
            status = ok ? "periodic_uncertified" : "periodic_condition_fails";
            break;
        }
    }
    /* Generating graph of a certified tail: edge (c - t_c) -> c of weight t_c for each c in R.
     * Every residue has in-degree one, so each component has one cycle, whose weights sum to
     * k P (k = its winding number). */
    char *gjson = NULL;
    size_t gjlen = 0;
    if (!strcmp(status, "certified") && TC) {
        if (edges && nR <= 1000000) { /* "c t_c" for every tail residue c: the generating graph, for motifs.py */
            FILE *fe = fopen(edges, "w");
            if (!fe) { perror(edges); return 4; }
            for (long i = 0; i < nR; i++) fprintf(fe, "%ld %u\n", R[i], TC[R[i]]);
            fclose(fe);
        }
        FILE *g = open_memstream(&gjson, &gjlen);
        int32_t *pos = malloc(P * sizeof(int32_t));
        for (long c = 0; c < P; c++) pos[c] = -1;
        for (long i = 0; i < nR; i++) pos[R[i]] = (int32_t)i;
        long *par = malloc(nR * sizeof(long)), *wt = malloc(nR * sizeof(long));
        long *path = malloc(nR * sizeof(long)), *depth = malloc(nR * sizeof(long));
        char *st = calloc(nR, 1);
        int gok = 1;
        for (long i = 0; i < nR; i++) {
            long c = R[i], t = TC[c], r = ((c - t) % P + P) % P;
            if (t <= 0 || t >= n0 || !GET(A, t) || pos[r] < 0) gok = 0;
            par[i] = pos[r] < 0 ? i : pos[r];
            wt[i] = t;
            depth[i] = -1;
        }
        enum { CMAX = 32 };
        long ncyc = 0, kmax = 0, on_cyc = 0, even_on = 0, clen[CMAX], ck[CMAX], cev[CMAX];
        /* A residue mod an odd P has no parity (n and n + P differ), so for odd P the cycles are
         * lifted to Z/2P: a cycle of length L and winding k gives one cycle of length 2L if k is odd
         * (L even terms, forced) and two of length L if k is even (e and L - e even terms). */
        long lift_len[2 * CMAX], lift_even[2 * CMAX], nlift = 0;
        for (long i = 0; i < nR; i++) {
            if (st[i]) continue;
            long np = 0, j = i;
            while (!st[j]) { st[j] = 1; path[np++] = j; j = par[j]; }
            if (st[j] == 1) { /* a new cycle through j */
                long len = 0, wsum = 0, ev = 0, x = j;
                do { len++; wsum += wt[x]; ev += !(R[x] & 1); depth[x] = 0; x = par[x]; } while (x != j);
                if (wsum % P) gok = 0;
                if (ncyc < CMAX) { clen[ncyc] = len; ck[ncyc] = wsum / P; cev[ncyc] = ev; }
                if ((P & 1) && ncyc < CMAX) {
                    if ((wsum / P) & 1) { lift_len[nlift] = 2 * len; lift_even[nlift++] = len; }
                    else {
                        long par_ = R[j] & 1, e = 0, y = j; /* parent parity = parity - t */
                        do { e += (par_ == 0); par_ ^= (wt[y] & 1); y = par[y]; } while (y != j);
                        lift_len[nlift] = len; lift_even[nlift++] = e;
                        lift_len[nlift] = len; lift_even[nlift++] = len - e;
                    }
                }
                ncyc++;
                if (wsum / P > kmax) kmax = wsum / P;
                if (P & 1) { on_cyc += 2 * len; even_on += len; }  /* over the lifted cycles */
                else { on_cyc += len; even_on += ev; }
            }
            for (long q = 0; q < np; q++) st[path[q]] = 2;
        }
        long maxdepth = 0;
        for (long i = 0; i < nR; i++) {
            long np = 0, j = i;
            while (depth[j] < 0) { path[np++] = j; j = par[j]; }
            long d = depth[j];
            while (np) depth[path[--np]] = ++d;
            if (depth[i] > maxdepth) maxdepth = depth[i];
        }
        for (long x = 1; x < (ncyc < CMAX ? ncyc : CMAX); x++) /* longest cycles first */
            for (long y = x; y > 0 && clen[y] > clen[y - 1]; y--) {
                long t0 = clen[y]; clen[y] = clen[y - 1]; clen[y - 1] = t0;
                t0 = ck[y]; ck[y] = ck[y - 1]; ck[y - 1] = t0;
                t0 = cev[y]; cev[y] = cev[y - 1]; cev[y - 1] = t0;
            }
        long nc = ncyc < CMAX ? ncyc : CMAX, ncg = 0;
        long *ws = malloc(nR * sizeof(long)), *cw = malloc(nR * sizeof(long));
        memcpy(ws, wt, nR * sizeof(long));
        for (long i = 0; i < nR; i++) if (depth[i] == 0) cw[ncg++] = wt[i];
        qsort(ws, nR, sizeof(long), cmp_long);
        qsort(cw, ncg, sizeof(long), cmp_long);
        long W = 0, WC = 0;
        for (long i = 0; i < nR; i++) W += (i == 0 || ws[i] != ws[i - 1]);
        for (long i = 0; i < ncg; i++) WC += (i == 0 || cw[i] != cw[i - 1]);
        fprintf(g, "{\"ok\":%s,\"cycles\":%ld,\"k_max\":%ld,\"on_cycles\":%ld,\"even_on_cycles\":%ld,"
                   "\"max_depth\":%ld,\"generators\":%ld,\"cycle_generators\":%ld",
                gok ? "true" : "false", ncyc, kmax, on_cyc, even_on, maxdepth, W, WC);
        fprintf(g, ",\"cycle_len\":"); json_list(g, clen, nc);
        fprintf(g, ",\"winding\":"); json_list(g, ck, nc);
        fprintf(g, ",\"cycle_even\":"); json_list(g, cev, nc);
        fprintf(g, ",\"parity\":\"%s\"", (P & 1) ? "lifted" : "exact");
        if (P & 1) {
            fprintf(g, ",\"lifted\":[");
            for (long q = 0; q < nlift; q++) fprintf(g, q ? ",[%ld,%ld]" : "[%ld,%ld]", lift_len[q], lift_even[q]);
            fprintf(g, "]");
        }
        for (int pass = 0; pass < 2; pass++) { /* generator -> how many residues it produces */
            long *v = pass ? cw : ws, n = pass ? ncg : nR, distinct = pass ? WC : W;
            if (distinct > 64) continue;
            fprintf(g, pass ? ",\"cycle_gen_counts\":{" : ",\"gen_counts\":{");
            for (long i = 0, k = 0; i < n; i++)
                if (i == n - 1 || v[i] != v[i + 1]) {
                    long cnt = 1;
                    while (i - cnt >= 0 && v[i - cnt] == v[i]) cnt++;
                    fprintf(g, k++ ? ",\"%ld\":%ld" : "\"%ld\":%ld", v[i], cnt);
                }
            fprintf(g, "}");
        }
        fprintf(g, "}");
        fclose(g);
        free(pos); free(par); free(wt); free(path); free(depth); free(st); free(ws); free(cw);
    }
    double t_an = now() - t1;

    /* Gaps: the largest overall, and a histogram and factor complexity p(k), k <= KMAX,
     * of the gap word over the last GW gaps (counted exactly: hash, then compare). */
    enum { GW = 1 << 20, KMAX = 24 };
    u32 *ring = malloc(GW * sizeof(u32));
    long ngaps = 0, prev = -1, max_gap = 0, max_gap_at = 0;
    for (long w = 0; w <= (L >> 6); w++) {
        u64 bits = A[w];
        while (bits) {
            long x = (w << 6) + __builtin_ctzll(bits);
            bits &= bits - 1;
            if (x > L) break;
            if (prev >= 0) {
                long g = x - prev;
                if (g > max_gap) { max_gap = g; max_gap_at = prev; }
                ring[ngaps++ & (GW - 1)] = (u32)g;
            }
            prev = x;
        }
    }
    long m = ngaps < GW ? ngaps : GW;
    u32 *gw = malloc((m + 1) * sizeof(u32));
    for (long i = 0; i < m; i++) gw[i] = ring[(ngaps - m + i) & (GW - 1)];
    free(ring);
    long hist_n = 0, *hist_g = malloc((m + 1) * sizeof(long)), *hist_c = malloc((m + 1) * sizeof(long));
    long complexity[KMAX + 1] = {0};
    if (m > 0) {
        long tsz = 1;
        while (tsz < 2 * m) tsz <<= 1;
        int32_t *tab = malloc(tsz * sizeof(int32_t));
        u64 *H = malloc(m * sizeof(u64));
        for (long i = 0; i < m; i++) H[i] = 0;
        for (int k = 1; k <= KMAX && k <= m; k++) {
            memset(tab, 0xff, tsz * sizeof(int32_t));
            long distinct = 0;
            for (long i = 0; i + k <= m; i++) {
                H[i] = H[i] * 0x9E3779B97F4A7C15ULL + gw[i + k - 1] + 1;
                u64 h = H[i] ^ (H[i] >> 29);
                long slot = (long)(h & (tsz - 1));
                for (;;) {
                    int32_t j = tab[slot];
                    if (j < 0) { tab[slot] = (int32_t)i; distinct++; break; }
                    if (H[j] == H[i] && !memcmp(gw + j, gw + i, k * sizeof(u32))) break;
                    slot = (slot + 1) & (tsz - 1);
                }
                if (k == 1 && tab[slot] == (int32_t)i) { hist_g[hist_n] = gw[i]; hist_c[hist_n++] = 0; }
            }
            complexity[k] = distinct;
        }
        /* histogram: count each gap value in the window (p(1) distinct values) */
        for (long i = 0; i < m; i++)
            for (long j = 0; j < hist_n; j++)
                if (hist_g[j] == gw[i]) { hist_c[j]++; break; }
        free(tab); free(H);
    }
    free(gw);

    long first[40], nf = 0;
    for (long n = 1; n <= L && nf < 40; n++) if (GET(A, n)) first[nf++] = n;

    printf("{\"a\":%ld,\"b\":%ld,\"seeds\":", a, b);
    json_list(stdout, S, nS);
    printf(",\"L\":%ld,\"engine\":\"%s\",\"status\":\"%s\",\"count\":%ld,"
           "\"evens_through_L\":%ld,\"last_even\":%ld,\"gen_seconds\":%.3f,\"analysis_seconds\":%.3f",
           L, engine, status, count, evens, last_even, t_gen, t_an);
    if (P) printf(",\"n0\":%ld,\"period\":%ld", n0, P);
    if (!strcmp(status, "certified")) {
        int evens_inf = (P & 1) ? nR > 0 : Reven > 0;
        printf(",\"max_T\":%ld,\"T_size\":%ld,\"R_size\":%ld,\"T_even\":%ld,\"R_even\":%ld,"
               "\"evens_infinite\":%s,\"minimal\":%s,\"verified_through\":%ld,\"lemma\":\"%s\","
               "\"N_v1\":%ld,\"N_v2\":%ld,\"M_star\":%ld,\"RR_size\":%ld,\"condition_1\":%s",
               maxT, nT, nR, Teven, Reven, evens_inf ? "true" : "false", minimal ? "true" : "false",
               Nuse, lemma, N1, N2, Mstar, RRsize, cond_ok ? "true" : "false");
    } else if (P && N1) {
        long need = N1 < N2 ? N1 : N2;
        printf(",\"max_T\":%ld,\"N_v1\":%ld,\"N_v2\":%ld,\"L_needed\":%ld,\"condition_1\":%s",
               maxT, N1, N2, need, cond_ok ? "true" : "false");
    }
    printf(",\"trail_p\":%ld,\"trail_window\":%ld", trail_p, trail_window);
    printf(",\"max_gap\":%ld,\"max_gap_at\":%ld,\"starved_even\":%ld,\"starved_odd\":%ld,"
           "\"crowded_even\":%ld,\"crowded_odd\":%ld,\"last_starved_even\":%ld,\"last_starved_odd\":%ld",
           max_gap, max_gap_at, starved[0], starved[1], crowded[0], crowded[1], last_starved[0], last_starved[1]);
    if (!strcmp(status, "certified"))
        printf(",\"tail_starved_residues\":%ld,\"tail_crowded_residues\":%ld,\"tail_starved_even_residues\":%ld",
               tail_starved, tail_crowded, tail_starved_even);
    if (gjson) { printf(",\"graph\":%s", gjson); free(gjson); }
    printf(",\"gap_window\":%ld,\"gap_hist\":{", m);
    for (long j = 0; j < hist_n; j++) printf(j ? ",\"%ld\":%ld" : "\"%ld\":%ld", hist_g[j], hist_c[j]);
    printf("},\"complexity\":[");
    for (int k = 1; k <= KMAX; k++) printf(k > 1 ? ",%ld" : "%ld", complexity[k]);
    printf("]");
    free(hist_g); free(hist_c);
    printf(",\"first\":");
    json_list(stdout, first, nf);
    printf("}\n");

    if (cert && !strcmp(status, "certified")) {
        FILE *fp = fopen(cert, "w");
        if (!fp) { perror(cert); return 4; }
        fprintf(fp, "{\"seeds\":");
        json_list(fp, S, nS);
        fprintf(fp, ",\"n0\":%ld,\"period\":%ld,\"verified_through\":%ld,\"lemma\":\"%s\",\"prefix\":",
                n0, P, Nuse, lemma);
        json_list(fp, T, nT);
        fprintf(fp, ",\"residues\":");
        json_list(fp, R, nR);
        fprintf(fp, ",\"tail_even_residues\":[");
        for (long i = 0, k = 0; i < nR; i++)
            if (!(R[i] & 1)) fprintf(fp, k++ ? ",%ld" : "%ld", R[i]);
        fprintf(fp, "],\"prefix_even_terms\":[");
        for (long i = 0, k = 0; i < nT; i++)
            if (!(T[i] & 1)) fprintf(fp, k++ ? ",%ld" : "%ld", T[i]);
        fprintf(fp, "]}\n");
        fclose(fp);
    }
    return 0;
}
