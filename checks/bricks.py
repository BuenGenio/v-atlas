#!/usr/bin/env python3
"""Bricks in V(2,n): the local rule, ancestral addresses and the exact rank of a complete brick.

Reads certified tails (certificates/2-n.json). For odd y the tail of V(2,n) satisfies
X(t) = X(t-1) xor X(t-n), where X(t) = [y0 + 2t is a member]. Checks (docs/bricks.md):

  1. the recurrence holds around one full period of the odd terms;
  2. ancestral addresses: following the occupied parent back n-1 steps (0 = back 1, 1 = back n) gives
     a different word at every occupied position of one least period;
  3. every complete off-cycle brick S with largest short count A and largest long count B has
     rank min(d, A + B + 3), where d is the degree of the minimal polynomial of X;
  4. forbidden shapes: no off-cycle node whose only child is a leaf;
  5. on a full orbit (primitive minimal polynomial of degree n), each brick type occurs exactly
     2^(d - rank) times per period;
  6. on a full orbit, the bricks of width W <= n are exactly the catalogue's (checks/catalogue.c).

Usage: bricks.py CERT [CERT ...] [--sample K] [--shapes FILE]
  --sample K     K random bricks per certificate (default: all)
  --shapes FILE  compare with `catalogue W --dump` shape by shape (otherwise by count)
Standard library only.
"""
import json
import random
import sys

# Bricks of each width in the infinite model, as counted by checks/catalogue.c
CATALOGUE = {3: 1, 4: 0, 5: 1, 6: 2, 7: 2, 8: 4, 9: 7, 10: 10, 11: 19, 12: 32, 13: 55, 14: 104, 15: 184,
             16: 338, 17: 631, 18: 1166, 19: 2184, 20: 4100, 21: 7695, 22: 14518, 23: 27444, 24: 51930,
             25: 98532, 26: 187246}


def orbit(cert):
    a, n = cert['seeds']
    assert a == 2, 'two-even tails of V(2, n) only'
    P, n0, R = cert['period'], cert['n0'], set(cert['residues'])
    assert P % 2 == 0
    y0 = n0 + 1 - n0 % 2                         # first odd integer >= n0
    Q = P // 2
    X = [int((y0 + 2 * t) % P in R) for t in range(Q)]
    return n, Q, X


def berlekamp_massey(s):
    """Degree d and connection polynomial c (list of bits, c[0] = 1) of the shortest LFSR for s."""
    c, b = [1], [1]
    L, m = 0, 1
    for i in range(len(s)):
        d = s[i]
        for j in range(1, L + 1):
            d ^= c[j] & s[i - j]
        if d == 0:
            m += 1
            continue
        t = c[:]
        c = c + [0] * (len(b) + m - len(c))
        for j, bj in enumerate(b):
            c[j + m] ^= bj
        if 2 * L <= i:
            L, b, m = i + 1 - L, t, 1
        else:
            m += 1
    return L, (c + [0] * (L + 1))[:L + 1]


def rank(vectors):
    basis, r = {}, 0
    for v in vectors:
        while v:
            h = v.bit_length() - 1
            if h not in basis:
                basis[h] = v
                r += 1
                break
            v ^= basis[h]
    return r


SHAPES = None   # set by --shapes FILE: the output of `catalogue W --dump`


def levels(shape):
    """A brick as catalogue.c writes it: for each level a + b, the set of short counts a as a bit mask."""
    masks = {}
    for _, a, b in shape:
        masks[a + b] = masks.get(a + b, 0) | (1 << a)
    return tuple(masks[t] for t in range(len(masks)))


def check(path, sample):
    cert = json.load(open(path))
    n, Q, X = orbit(cert)
    assert all(X[t] == X[t - 1] ^ X[t - n] for t in range(Q)), 'recurrence'
    occ = [t for t in range(Q) if X[t]]

    # 2. addresses
    addr = set()
    for t in occ:
        word, u = 0, t
        for i in range(n - 1):
            if X[(u - 1) % Q]:
                u -= 1
            else:
                word |= 1 << i
                u -= n
            assert X[u % Q], 'ancestor not occupied'
        addr.add(word)
    assert len(addr) == len(occ), 'two positions share an address'

    # the generating graph on occupied positions, and its cycles
    parent = {t: (t - 1) % Q if X[(t - 1) % Q] else (t - n) % Q for t in occ}
    kids = {t: [] for t in occ}
    for t, p in parent.items():
        kids[p].append(t)
    indeg = {t: len(kids[t]) for t in occ}
    stack = [t for t in occ if indeg[t] == 0]
    off = set()
    while stack:
        t = stack.pop()
        off.add(t)
        p = parent[t]
        indeg[p] -= 1
        if indeg[p] == 0:
            stack.append(p)

    # 4. no off-cycle node has a leaf as its only child
    for t in off:
        if len(kids[t]) == 1 and not kids[kids[t][0]]:
            raise AssertionError(f'lone leaf below {t}')

    # 3. ranks.  The probe "X at offset j from the root" is x^j modulo the minimal polynomial g.
    d, c = berlekamp_massey(X[:4 * n] if Q > 4 * n else X * 4)
    g = sum(1 << (d - j) for j, cj in enumerate(c) if cj)
    roots = sorted(off)
    if sample and sample < len(roots):
        roots = random.Random(1).sample(roots, sample)
    powers = [1]
    checked = wide = 0
    primitive = Q == 2 ** d - 1 and d == n      # the orbit is every nonzero state
    occurrences, rank_of, width_of = {}, {}, {}
    for root in roots:
        nodes, stack = [(root, 0, 0, 0)], [(root, 0, 0, 0)]
        while stack:
            t, o, A, B = stack.pop()
            for k in kids[t]:
                short = (k - t) % Q == 1
                item = (k, o + (1 if short else n), A + short, B + (not short))
                nodes.append(item)
                stack.append(item)
        A = max(x[2] for x in nodes)
        B = max(x[3] for x in nodes)
        probes = {0} | {o + 1 for _, o, _, _ in nodes} | {o + n - 1 for _, o, _, _ in nodes}
        while len(powers) <= max(probes):
            v = powers[-1] << 1
            powers.append(v ^ g if v >> d & 1 else v)
        r = rank(powers[j] for j in probes)
        assert r == min(d, A + B + 3), f'rank {r} at root {root}, A={A}, B={B}, d={d}'
        checked += 1
        wide += A + B + 3 > d
        shape = frozenset((o, a_, b_) for _, o, a_, b_ in nodes)    # the labelled tree, up to position
        occurrences[shape] = occurrences.get(shape, 0) + 1
        rank_of[shape] = r
        width_of[shape] = A + B + 3
    law = ''
    if primitive and not sample:
        # 5. count law: on a full orbit a brick of rank r occurs exactly 2^(d - r) times per period
        assert all(occurrences[s] == 2 ** (d - rank_of[s]) for s in occurrences), 'count law'
        # 6. on a full orbit every brick of width W <= n occurs: compare with the catalogue, shape by shape
        mine = {levels(s) for s, w in width_of.items() if w <= n}
        if SHAPES is not None:
            theirs = {sh for w, sh in SHAPES if w <= n}
            assert mine == theirs, 'the bricks of width <= n differ from the catalogue'
            how = 'shape by shape'
        else:
            by_width = {}
            for s, w in width_of.items():
                by_width[w] = by_width.get(w, 0) + 1
            assert all(by_width.get(w, 0) == CATALOGUE[w] for w in range(3, n + 1)), 'catalogue'
            how = 'by count'
        law = (f'; each of the {len(occurrences)} brick types occurs 2^(d - rank) times; '
               f'the {len(mine)} types of width <= {n} are the catalogue\'s ({how})')
    print(f'PASS V(2,{n}): odd period {Q}, {len(occ)} occupied, {len(addr)} distinct addresses, '
          f'{len(occ) - len(off)} on cycles; rank = min(d, A+B+3) on {checked} bricks (d = {d}, {wide} with W > d){law}')


if __name__ == '__main__':
    args = sys.argv[1:]
    sample = 0
    if '--shapes' in args:
        i = args.index('--shapes')
        SHAPES = [(int(w), tuple(int(x, 16) for x in rest))
                  for w, *rest in (line.split() for line in open(args[i + 1]))]
        del args[i:i + 2]
    if '--sample' in args:
        i = args.index('--sample')
        sample = int(args[i + 1])
        del args[i:i + 2]
    for p in args:
        check(p, sample)
