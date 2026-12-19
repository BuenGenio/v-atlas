#!/usr/bin/env python3
"""V(1, m, m+2) for every m >= 7: an exact, computer-assisted proof, plus a brute-force cross-check.

Three statements are checked (docs/family.md):

  (A) membership  V(1,m,m+2) = T(m) u {n >= 16m-1 : n mod (18m-3) in R(m)}, least period 18m-3,
                  earliest onset 16m-1;
  (B) two clocks  the label min(2, #representations) is periodic from 17m-1 on, and the only late
                  disagreement before that is at h = 17m-2, where the counts are 0 at h and 4 at h + P;
  (C) the void    the residues whose late targets have no representation are H = (12m-1) - I (mod P),
                  where I is the set of occupied residues whose two neighbours are occupied; the late
                  count classes are 0 (3m-8 residues), 1 (R, 3m+3), 2 (seven), 4 (one), unbounded (12m-6).

Method. Every set involved is a union of intervals whose endpoints are affine in m. For two intervals the
number of ways to write n as x + y is at least j+1 on an explicit interval (see pair_ranges), so all counts,
capped, are step functions with affine breakpoints. The script sweeps those breakpoints. It does so for each
m = 7 .. M0-1 separately, and once symbolically for m = M0 + q, where q stands for every integer q >= 0:
a breakpoint is a pair (a, b) meaning a + b*q, and two breakpoints are compared only when their order is the
same for every q >= 0 (otherwise the script stops). Standard library only.

Usage: family.py [--brute M]   (--brute also regenerates V(1,m,m+2) for 7 <= m <= M by the greedy rule)
The script always runs a control: moving any end of any interval of T or R by one must make the sweep of (A) fail.
"""
import sys
from collections import defaultdict
from typing import NamedTuple


class Aff(NamedTuple):
    """The integer a + b*q for an arbitrary integer q >= 0."""
    a: int
    b: int = 0

    def __add__(self, o):
        o = o if isinstance(o, Aff) else Aff(o)
        return Aff(self.a + o.a, self.b + o.b)

    def __sub__(self, o):
        o = o if isinstance(o, Aff) else Aff(o)
        return Aff(self.a - o.a, self.b - o.b)

    def __rmul__(self, k):
        return Aff(k * self.a, k * self.b)

    def __neg__(self):
        return Aff(-self.a, -self.b)


class Unstable(Exception):
    pass


def lt(x, y):
    """x < y, required to have the same truth value for every q >= 0."""
    x, y = (v if isinstance(v, Aff) else Aff(v) for v in (x, y))
    if x.a < y.a:
        if x.b > y.b:
            raise Unstable(f'{x} < {y} changes with q')
        return True
    if x.b < y.b:
        raise Unstable(f'{x} >= {y} changes with q')
    return False


def le(x, y):
    return not lt(y, x)


def need(ok, why):
    if not ok:
        raise AssertionError(why)


# ---------------------------------------------------------------- the family, as intervals

def family(m):
    """P, onset, prefix T and residues R of V(1,m,m+2) as lists of closed intervals (docs/family.md)."""
    pt = lambda x: (x, x)
    P = 18 * m - 3
    T = [pt(Aff(1) + 0 * m), pt(m), (m + 2, 2 * m - 1), pt(2 * m + 2), pt(4 * m - 1), (4 * m + 1, 4 * m + 3),
         (5 * m - 1, 5 * m), (7 * m - 1, 7 * m), (7 * m + 2, 8 * m - 3), pt(8 * m - 1), pt(10 * m),
         pt(11 * m - 2), pt(13 * m - 2), (13 * m, 14 * m - 3)]
    R = [(m + 1, 2 * m - 1), pt(4 * m), (7 * m - 1, 8 * m - 2), pt(10 * m - 1), pt(11 * m - 2),
         (13 * m - 2, 13 * m - 1), (16 * m - 2, 17 * m - 4)]
    return P, 16 * m - 1, T, R


def size(intervals):
    return sum((u - l + 1 for l, u in intervals), Aff(0))


def pair_ranges(I, J, same, cap):
    """Ranges where the number of unordered pairs x <= y, x in I, y in J, x + y = n is >= j+1, j < cap.
    I = [l, u] lies entirely before J = [v, w], or same=True and I = J."""
    (l, u), (v, w) = I, J
    out = []
    for j in range(cap):
        if same:
            if le(Aff(2 * j), u - l):
                out.append((2 * l + 2 * j, 2 * u - 2 * j))
        elif le(Aff(j), u - l) and le(Aff(j), w - v):
            out.append((l + v + j, u + w - j))
    return out


def ordered_ranges(I, J, cap):
    """Ranges where #{(x, y) in I x J : x + y = n} >= j+1, j < cap (two different sets, ordered pairs)."""
    (l, u), (v, w) = I, J
    return [(l + v + j, u + w - j) for j in range(cap) if le(Aff(j), u - l) and le(Aff(j), w - v)]


class Sweep:
    """Step functions given by +1 at each range start and -1 just after its end, in named columns."""

    def __init__(self, columns):
        self.cols = columns
        self.ev = defaultdict(lambda: [0] * len(columns))

    def add(self, lo, hi, col, shift=Aff(0)):
        need(le(lo, hi), 'empty range')
        k = self.cols.index(col)
        self.ev[lo - shift][k] += 1
        self.ev[hi + 1 - shift][k] -= 1

    def mark(self, *points):
        for p in points:
            self.ev[p]

    def segments(self):
        """Yield (start, next_start, values): the columns are constant on [start, next_start)."""
        keys = sorted(self.ev, key=lambda x: (x.a, x.b))
        for x, y in zip(keys, keys[1:]):
            if not lt(x, y):
                raise Unstable(f'breakpoints {x}, {y} not strictly ordered for all q')
        run = [0] * len(self.cols)
        for x, y in zip(keys, keys[1:]):
            run = [r + d for r, d in zip(run, self.ev[x])]
            yield x, y, dict(zip(self.cols, run))


def blocks(m):
    """Every member of the candidate below 6P, as ordered disjoint intervals."""
    P, n0, T, R = family(m)
    S = T + [(n0, 17 * m - 4)]
    out = S + [(l + j * P, u + j * P) for j in range(1, 6) for l, u in R]
    prev = Aff(0)
    for l, u in out:
        need(lt(prev, l) and le(l, u), 'blocks out of order')
        prev = u
    need(lt(S[-1][1], P) and lt(prev, 6 * P), 'block range')
    return out


def count_sweep(m, cap, shift_cols=False):
    P = family(m)[0]
    B = blocks(m)
    sw = Sweep(['member', 'count', 'later'] if shift_cols else ['member', 'count'])
    for i, I in enumerate(B):
        sw.add(I[0], I[1], 'member')
        for J in B[i:]:
            for lo, hi in pair_ranges(I, J, J is I, cap):
                sw.add(lo, hi, 'count')
                if shift_cols:
                    sw.add(lo, hi, 'later', shift=P)    # later(t) = count(t + P)
    return sw


# ---------------------------------------------------------------- (A) membership

def check_membership(m, sizes=True):
    """The greedy rule holds for the candidate at every n in [m+3, 6P). Counts capped at 2 per interval pair.
    By the periodicity argument of docs/family.md this proves (A) for this m (or for all m = M0 + q)."""
    P, n0, T, R = family(m)
    need(not sizes or (size(T) == 3 * m + 7 and size(R) == 3 * m + 3), 'sizes')
    need(T[0] == (Aff(1), Aff(1)) and T[1] == (m, m) and T[2][0] == m + 2, 'the seeds open T')
    need(all(lt(m + 2, l) for l, u in T[3:]), 'no other term of T up to m + 2')
    lo, hi = m + 3, 6 * P
    sw = count_sweep(m, 2)
    sw.mark(lo, hi)
    for x, y, v in sw.segments():
        if le(lo, x) and lt(x, hi):
            need((v['member'] == 1) == (v['count'] == 1), f'greedy rule fails at {x}')
    # least period: the run [7m-1, 8m-2] of length m is the unique longest run of R on the circle
    runs = [u - l + 1 for l, u in R]
    longest = runs[2]
    need(all(lt(r, longest) for i, r in enumerate(runs) if i != 2), 'unique longest run')
    need(lt(R[-1][1] + 1, P + R[0][0]) and lt(Aff(0), R[0][0]), 'first and last runs do not touch mod P')
    for (l1, u1), (l2, u2) in zip(R, R[1:]):
        need(lt(u1 + 1, l2), 'runs separated')
    # earliest onset: 16m-2 is in R but not a member (it is not in T, and it is below the onset 16m-1)
    need(R[-1][0] == 16 * m - 2 and all(lt(u, 16 * m - 2) or lt(16 * m - 2, l) for l, u in T), 'onset witness')


# ---------------------------------------------------------------- (B) two clocks

def check_clocks(m):
    """For t in [16m-1, 5P): min(2, c(t)) = min(2, c(t+P)), except at h = 17m-2 with c(h) = 0, c(h+P) = 4.
    Counts are capped at 5 per interval pair, so a total of at most 4 is exact."""
    P = family(m)[0]
    lo, hi, h = 16 * m - 1, 5 * P, 17 * m - 2
    sw = count_sweep(m, 5, shift_cols=True)
    sw.mark(lo, hi, h, h + 1)
    seen = False
    for x, y, v in sw.segments():
        if le(lo, x) and lt(x, hi):
            if x == h:
                need(y == h + 1 and v['count'] == 0 and v['later'] == 4, 'the delayed site')
                seen = True
            else:
                need(min(2, v['count']) == min(2, v['later']), f'second discrepancy at {x}')
    need(seen, 'h not swept')


# ---------------------------------------------------------------- (C) the void

def check_void(m):
    """Late count classes by residue: D = R + R (unbounded), otherwise f(c) = #{t in T : c - t in R}."""
    P, n0, T, R = family(m)
    pt = lambda x: (x, x)
    H = [(4 * m + 2, 5 * m - 1), (10 * m + 1, 11 * m - 3), (13 * m + 1, 14 * m - 3)]
    F2 = [pt(v) for v in (m, 4 * m + 1, 10 * m - 2, 10 * m, 13 * m, 16 * m - 3, 17 * m - 3)]
    F4 = [pt(7 * m - 2)]
    sw = Sweep(['R', 'H', 'F2', 'F4', 'D', 'f'])
    for col, ivs in (('R', R), ('H', H), ('F2', F2), ('F4', F4)):
        for l, u in ivs:
            need(le(Aff(0), l) and lt(u, P), 'residue range')
            sw.add(l, u, col)
    for i, I in enumerate(R):                       # R + R, folded mod P (sums lie below 2P)
        for J in R[i:]:
            for lo, hi in pair_ranges(I, J, J is I, 1):
                sw.add(lo, hi, 'D')
                sw.add(lo, hi, 'D', shift=P)
    for I in T:                                     # T + R with multiplicity, capped at 5 per pair
        for J in R:
            for lo, hi in ordered_ranges(I, J, 5):
                sw.add(lo, hi, 'f')
                sw.add(lo, hi, 'f', shift=P)
    sw.mark(Aff(0), P)
    total = defaultdict(lambda: Aff(0))
    for x, y, v in sw.segments():
        if not (le(Aff(0), x) and lt(x, P)):
            continue
        cls = [k for k in ('R', 'H', 'F2', 'F4') if v[k]] + (['D'] if v['D'] else [])
        need(len(cls) == 1, f'residues at {x} are in classes {cls}')
        want = {'R': 1, 'H': 0, 'F2': 2, 'F4': 4}.get(cls[0])
        need(cls[0] == 'D' or v['f'] == want, f'late count at {x} is {v["f"]}, class {cls[0]}')
        total[cls[0]] = total[cls[0]] + (y - x)
    need(total['R'] == 3 * m + 3 and total['H'] == 3 * m - 8 and total['F2'] == Aff(7)
         and total['F4'] == Aff(1) and total['D'] == 12 * m - 6, 'class sizes')
    # H is the reflection c -> 12m - 1 - c of the interiors of the runs of R (mod P)
    k = 12 * m - 1
    interiors = [(l + 1, u - 1) for l, u in R if le(l + 2, u)]
    refl = []
    for l, u in interiors:
        lo, hi = k - u, k - l
        if lt(hi, Aff(0)):
            lo, hi = lo + P, hi + P
        need(le(Aff(0), lo) and lt(hi, P), 'reflection wraps inside an interval')
        refl.append((lo, hi))
    need(sorted(refl, key=lambda iv: (iv[0].a, iv[0].b)) == H, 'H is not the reflected interior')


# ---------------------------------------------------------------- the generating graph

def check_graph(m):
    """One cycle of length 2m and winding 1. By (A) each occupied residue has a unique parent (condition (ii) of
    Lemma 1), so it suffices to exhibit one: inside a run of R the predecessor, by the increment 1 in T, and for
    the first vertex of each run the table below. The cycle is then read off the runs."""
    P, n0, T, R = family(m)
    inside = lambda x, ivs: [i for i, (l, u) in enumerate(ivs) if le(l, x) and le(x, u)]
    reduce = lambda x: x - P if le(P, x) else x
    need(inside(Aff(1), T), 'increment 1 is a prefix term')
    jumps = [(17 * m - 4, 2 * m + 2), (2 * m - 2, 2 * m + 2), (2 * m - 1, 5 * m), (8 * m - 3, 2 * m + 2),
             (7 * m - 1, 4 * m - 1), (8 * m - 2, 5 * m), (11 * m - 2, 5 * m)]      # (parent, increment) of each run start
    source_run = []
    for (l, u), (src, inc) in zip(R, jumps):
        need(inside(inc, T) and len(inside(src, R)) == 1, 'jump into a run start')
        need(reduce(src + inc) == l, 'jump lands on the run start')
        source_run.append(inside(src, R)[0])
    # follow run starts: 0 -> ... until a run repeats; that loop of runs is the only cycle of the run graph
    seen, k = [], 0
    while k not in seen:
        seen.append(k)
        k = source_run[k]
    loop = seen[seen.index(k):]
    others = [j for j in range(len(R)) if j not in loop]
    for j in others:                                  # every other run drains into the loop
        path, x = [], j
        while x not in loop:
            need(x not in path, 'a second cycle')
            path.append(x)
            x = source_run[x]
    # along the cycle: from each source down to the start of its run by steps of 1, then the jump
    length, total = Aff(0), Aff(0)
    for j in loop:
        src, inc = jumps[j]
        l_src = R[source_run[j]][0]
        length = length + (src - l_src + 1)
        total = total + (src - l_src) + inc
    need(length == 2 * m and total == P, f'cycle length {length}, increments {total}')


# ---------------------------------------------------------------- driver

def prove(M0=48):
    for m in range(7, M0):
        for f in (check_membership, check_clocks, check_void, check_graph):
            f(Aff(m))
    for f in (check_membership, check_clocks, check_void, check_graph):
        f(Aff(M0, 1))
    print(f'PASS (A) membership, (B) two clocks, (C) void, and the generating graph (one cycle, length 2m, '
          f'winding 1): m = 7..{M0 - 1} one by one, and m = {M0} + q symbolically for every q >= 0')


def brute(M):
    """Regenerate V(1,m,m+2) by the greedy rule and compare with the formulas (independent of the sweep)."""
    for m in range(7, M + 1):
        P = 18 * m - 3
        N = 16 * m + 10 * P
        seeds = {1, m, m + 2}
        cnt = [0] * (N + 1)
        mem = [False] * (N + 1)
        terms = []
        for n in range(1, N + 1):
            if n in seeds or (n > m + 2 and cnt[n] == 1):
                mem[n] = True
                terms.append(n)
                for x in terms:
                    if x + n > N:
                        break
                    cnt[x + n] += 1
        _, n0, T, R = family(Aff(m))
        n0 = n0.a
        Rset = {r for l, u in R for r in range(l.a, u.a + 1)}
        Tset = {t for l, u in T for t in range(l.a, u.a + 1)}
        need({n for n in range(1, n0) if mem[n]} == Tset, f'm={m}: prefix')
        need(all(mem[n] == (n % P in Rset) for n in range(n0, N + 1)), f'm={m}: tail')
        need(not mem[n0 - 1] and (n0 - 1) % P in Rset, f'm={m}: onset')
        h = 17 * m - 2
        late = [n for n in range(16 * m - 1, N - P + 1) if min(2, cnt[n]) != min(2, cnt[n + P])]
        need(late == [h], f'm={m}: clocks')
        need(all(cnt[h + j * P] == 2 * j + 2 for j in range(1, 8)), f'm={m}: counts at h + jP')
        base = n0 + 6 * P
        H = {(base + i) % P for i in range(P) if cnt[base + i] == 0}
        I = {r for r in Rset if (r - 1) % P in Rset and (r + 1) % P in Rset}
        need(H == {(12 * m - 1 - r) % P for r in I}, f'm={m}: void')
        # one oriented triple separates I from its reflection H: x, x + 6m - 2, x - 3m
        triple = lambda X: sum(1 for x in X if (x + 6 * m - 2) % P in X and (x - 3 * m) % P in X)
        need(triple(I) == m - 3 and triple(H) == 0, f'm={m}: oriented triple')
    for m in range(3, 7):                     # below 7 the template is wrong
        P = 18 * m - 3
        N = 16 * m + 20 * P
        seeds = {1, m, m + 2}
        cnt, mem, terms = [0] * (N + 1), [False] * (N + 1), []
        for n in range(1, N + 1):
            if n in seeds or (n > m + 2 and cnt[n] == 1):
                mem[n] = True
                terms.append(n)
                for x in terms:
                    if x + n > N:
                        break
                    cnt[x + n] += 1
        _, n0, T, R = family(Aff(m))
        Rset = {r % P for l, u in R for r in range(l.a, u.a + 1)}
        need(not all(mem[n] == (n % P in Rset) for n in range(n0.a, N + 1)), f'm={m}: the template should fail')
    print(f'PASS brute force: V(1,m,m+2) regenerated for m = 7..{M}; formulas, clocks, void and the '
          f'oriented triple agree; for m = 3..6 the template fails')


def mutations():
    """Control: every one-step change to T or R (moving a lower end, an upper end or a whole interval by one)
    must be rejected by the sweep of (A), with the size test switched off."""
    global family
    original = family
    total = caught = 0
    point = original(Aff(7))
    for which, count in (('T', 14), ('R', 7)):
        for k in range(count):
            single = (point[2] if which == 'T' else point[3])[k][0] == (point[2] if which == 'T' else point[3])[k][1]
            moves = [(1, 1)] if single else [(1, 0), (0, 1), (1, 1)]   # lower end, upper end, whole interval
            for dl, du in moves:
                for delta in (-1, 1):
                    def mutant(m, which=which, k=k, d=(dl * delta, du * delta)):
                        P, n0, T, R = original(m)
                        L = list(T if which == 'T' else R)
                        l, u = L[k]
                        L[k] = (l + d[0], u + d[1])
                        return (P, n0, L, R) if which == 'T' else (P, n0, T, L)
                    family = mutant
                    total += 1
                    try:
                        for m in (Aff(7), Aff(12), Aff(48, 1)):
                            check_membership(m, sizes=False)
                    except (AssertionError, Unstable):
                        caught += 1
    family = original
    need(caught == total, f'only {caught} of {total} mutations rejected')
    print(f'PASS control: all {total} one-step changes to the description (each lower end, upper end or whole '
          f'interval moved by one) are rejected, with the size test switched off')


if __name__ == '__main__':
    prove()
    mutations()
    if '--brute' in sys.argv:
        brute(int(sys.argv[sys.argv.index('--brute') + 1]))
