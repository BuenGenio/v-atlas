#!/usr/bin/env python3
"""Independent exact checker for V(a,b) finite certificates.

A certificate (format V-certificate-v1 case) gives seeds (a,b) or (s1,...,sk), n0, period P,
verified_through N, prefix T and residues R. It proves
    V(seeds) = T  u  {n >= n0 : n mod P in R}
by the certificate lemma (docs/certificates.md), provided that N >= max(2 max T + 1, max T + n0) and
  (i)   the greedy unique-representation rule holds for that set at every n in (last seed, N],
  (ii)  for every c mod P:  c in R  <=>  c not in R+R  and  #{t in T : c-t in R} = 1,
  (iii) every c in R+R has two tail terms x with n0 <= x <= (N+1)/2 and c - x in R mod P
        (automatic when N >= 2 n0 + 4P, the original form of the lemma; reported as lemma=v1).

Representation counts come from exact polynomial products (Kronecker substitution,
multiplied by the decimal module), not from bitsets or from vscan. Standard library only.

Usage: verify.py [--json] [--strict] CERT.json ...   (a case object or a {"cases": [...]} file)
--strict also requires a least period P and an earliest onset n0.
"""
import decimal
from array import array
import json
import sys
from math import gcd


class Fail(Exception):
    pass


def need(ok, why):
    if not ok:
        raise Fail(why)


def poly_mul(p, q, keep=None):
    """Exact product of polynomials with nonnegative integer coefficients: an array of its
    first `keep` coefficients (all of them by default)."""
    mp, mq = max(p, default=0), max(q, default=0)
    k = len(str(max(mp, 1) * max(mq, 1) * min(len(p), len(q))))
    def enc(v, mx):  # sum v[i] 10^(k i), built from one shared k-digit piece per value
        piece = [str(c).zfill(k).encode() for c in range(mx + 1)]
        return decimal.Decimal(b''.join([piece[c] for c in reversed(v)]).decode())
    n = len(p) + len(q) - 1
    keep = n if keep is None else min(keep, n)
    ctx = decimal.Context(prec=k * n + 2, Emax=decimal.MAX_EMAX,
                          traps=[decimal.Inexact, decimal.Rounded, decimal.Overflow])
    s = str(ctx.multiply(enc(p, mp), enc(q, mq)))
    need(s.isdigit(), 'unexpected decimal form')
    out, end = array('q', bytes(8 * keep)), len(s)
    for i in range(keep):
        hi = end - k * i
        if hi <= 0:
            break
        out[i] = int(s[max(hi - k, 0):hi])
    return out


def square_prefix(m, N, block=1 << 23):
    """Coefficients 0..N of m(x)^2 (ordered pair counts), from products of blocks of m, so
    that no single exact multiplication needs more than a few GB."""
    if N < block:
        return poly_mul(m, m, keep=N + 1)
    out = array('q', bytes(8 * (N + 1)))
    nb = N // block + 1
    for i in range(nb):
        bi = m[i * block:(i + 1) * block]
        for j in range(i, nb):
            base = (i + j) * block
            if base > N:
                break
            bj = m[j * block:(j + 1) * block]
            if not any(bi) or not any(bj):
                continue
            w = 1 if i == j else 2  # pairs (x in block i, y in block j) and the swapped ones
            for t, c in enumerate(poly_mul(bi, bj, keep=N + 1 - base)):
                if c:
                    out[base + t] += w * c
    return out


def check_greedy(m, N, b, block=1 << 23):
    """Check the greedy rule at every n in (b, N] from exact ordered pair counts. For large N the
    square of m is built window by window: the product of blocks i and j covers windows i + j
    (its low half) and i + j + 1 (its high half), so each window of counts is complete once all
    pairs with i + j <= its index are in, and it is decoded, checked and dropped."""
    def check(lo, counts):
        for i, o in enumerate(counts):
            n = lo + i
            if b < n <= N:
                reps = (o + (m[n // 2] if n % 2 == 0 else 0)) // 2
                if (reps == 1) != bool(m[n]):
                    raise Fail(f'greedy rule fails at n={n} (reps={reps}, member={m[n]})')
    if N < block:
        check(0, poly_mul(m, m, keep=N + 1))
        return
    nb = N // block + 1
    k = len(str(nb * block + 1))  # an ordered count at n never exceeds n + 1
    piece = [b'0' * k, b'0' * (k - 1) + b'1']
    ctx = decimal.Context(prec=2 * k * block + 10, Emax=decimal.MAX_EMAX,
                          traps=[decimal.Inexact, decimal.Rounded, decimal.Overflow])

    def enc(i):
        blk = m[i * block:(i + 1) * block]
        return decimal.Decimal(b''.join([piece[c] for c in reversed(blk)]).decode()) if any(blk) else None
    carry = decimal.Decimal(0)
    for w in range(nb):  # window w: n in [w*block, (w+1)*block)
        acc, nxt = carry, decimal.Decimal(0)
        for i in range(w // 2 + 1):
            j = w - i
            if j >= nb:
                continue
            ei, ej = enc(i), enc(j)
            if ei is None or ej is None:
                continue
            prod = ctx.multiply(ei, ej)
            if i != j:
                prod = ctx.multiply(prod, 2)  # the pairs (x in block j, y in block i) as well
            ps = str(prod)  # split at k*block digits by slicing: linear, unlike a division
            need(ps.isdigit(), 'unexpected decimal form')
            lo = decimal.Decimal(ps[-k * block:])
            hi = decimal.Decimal(ps[:-k * block] or '0')
            acc, nxt = ctx.add(acc, lo), ctx.add(nxt, hi)
        carry = nxt
        s = str(acc)
        need(s.isdigit(), 'unexpected decimal form')
        end = len(s)
        counts = [int(s[max(end - k * (t + 1), 0):end - k * t]) if end - k * t > 0 else 0 for t in range(block)]
        check(w * block, counts)


def cyclic(v, P):
    out = [0] * P
    for i, c in enumerate(v):
        out[i % P] += c
    return out


def check(case):
    seeds = list(case['seeds'])
    k, b = len(seeds), seeds[-1]  # b: the last seed; the rule starts after it
    n0, P, N = case['n0'], case['period'], case['verified_through']
    T, Rl = case['prefix'], case['residues']
    R = set(Rl)
    need(k >= 2 and seeds == sorted(set(seeds)) and seeds[0] > 0 and b < n0 and P > 0, 'bad parameters')
    need(gcd(*seeds) == 1, 'seeds must have gcd 1')
    need(T == sorted(set(T)) and T[:k] == seeds and T[-1] < n0, 'bad prefix T')
    need(Rl == sorted(R) and R and all(0 <= r < P for r in R), 'bad residues R')
    maxT = T[-1]
    need(N >= max(2 * maxT + 1, maxT + n0), 'N below the lemma bound')
    lemma = 'v1' if N >= 2 * n0 + 4 * P else 'v2'

    # (i) exact counts of unordered representations for every n <= N.
    m = bytearray(N + 1)
    for t in T:
        m[t] = 1
    for r in R:
        start = n0 + (r - n0) % P
        if start <= N:
            m[start:N + 1:P] = b'\x01' * len(range(start, N + 1, P))
    check_greedy(m, N, b)

    # (ii) the residue criterion, again by exact polynomial products mod x^P - 1.
    r_ind = bytearray(P)
    for r in R:
        r_ind[r] = 1
    RR = cyclic(poly_mul(r_ind, r_ind), P)
    h = cyclic(m[:maxT + 1], P)
    f = cyclic(poly_mul(h, r_ind), P)
    for c in range(P):
        if (c in R) != (RR[c] == 0 and f[c] == 1):
            raise Fail(f'residue criterion fails at c={c}')

    # (iii) for the sharper lemma: every c in R+R has two tail terms x <= (N+1)//2
    # with c - x in R. (Implied when N >= 2 n0 + 4P, the original lemma.)
    if lemma == 'v2':
        M = (N + 1) // 2
        need(M >= n0, 'window for condition (iii) is empty')
        window = [0] * P  # tail terms x in [n0, M], by residue
        for x in range(n0, M + 1):
            if m[x]:
                window[x % P] += 1
        g = cyclic(poly_mul(window, r_ind), P)
        for c in range(P):
            if RR[c] and g[c] < 2:
                raise Fail(f'condition (iii) fails at c={c}')

    # Small cases: the literal definition with nested loops as a third method.
    if N <= 4000:
        A = [n for n in range(N + 1) if m[n]]
        cnt = [0] * (N + 1)
        for i, x in enumerate(A):
            for y in A[i:]:
                if x + y > N:
                    break
                cnt[x + y] += 1
        need({n for n in range(b + 1, N + 1) if cnt[n] == 1} == set(A[k:]),
             'nested-loop count disagrees')

    minimal = not any(P % d == 0 and all((r + d) % P in R for r in R) for d in range(1, P))
    # earliest onset: n0 - 1 itself must break the period (its membership differs from that of n0 - 1 + P)
    earliest = ((n0 - 1) in set(T)) != ((n0 - 1) % P in R)
    evens_inf = (P % 2 == 1) or any(r % 2 == 0 for r in R)
    return {
        'seeds': seeds, 'n0': n0, 'period': P, 'verified_through': N, 'lemma': lemma,
        'T_size': len(T), 'R_size': len(R), 'RR_size': sum(1 for c in range(P) if RR[c]),
        'T_even': sum(1 for t in T if t % 2 == 0), 'R_even': sum(1 for r in R if r % 2 == 0),
        'evens_infinite': evens_inf, 'minimal': minimal, 'earliest_onset': earliest,
        'density': f'{len(R) // gcd(len(R), P)}/{P // gcd(len(R), P)}',
    }


def main(argv):
    as_json = '--json' in argv
    strict = '--strict' in argv  # also fail unless P is least and n0 earliest
    files = [x for x in argv if x not in ('--json', '--strict')]
    if not files:
        print(__doc__)
        return 2
    bad = 0
    for path in files:
        with open(path) as fh:
            data = json.load(fh)
        for case in data.get('cases', [data]):
            try:
                res = dict(check(case), ok=True)
                if strict and not (res['minimal'] and res['earliest_onset']):
                    raise Fail('period not least or onset not earliest')
            except Fail as e:
                res = {'seeds': case.get('seeds'), 'ok': False, 'error': str(e)}
                bad += 1
            if as_json:
                print(json.dumps(res))
            elif res['ok']:
                print(f"PASS V{tuple(res['seeds'])}: n0={res['n0']} P={res['period']}"
                      f"{' (minimal)' if res['minimal'] else ' (NOT minimal)'}"
                      f"{'' if res['earliest_onset'] else ' (onset not earliest)'} N={res['verified_through']}"
                      f" |T|={res['T_size']} |R|={res['R_size']} |R+R|={res['RR_size']}"
                      f" density={res['density']} evens {'infinite' if res['evens_infinite'] else 'finite'} lemma={res['lemma']}")
            else:
                print(f"FAIL V{tuple(res['seeds'])}: {res['error']}")
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main(sys.argv[1:]))
