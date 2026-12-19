#!/usr/bin/env python3
"""Reconstruction from empty pairs (docs/bricks.md, "What the gaps determine").

On a ring of length L, mark the positions where a row has 00 (x_i = x_{i-1} = 0). Do the same for the
next two rows of the XOR update y_i = x_i xor x_{i-1}. Claim: these three masks determine the row,
except for the rotations of the periodic rows ...0101... (L even) and ...011011... (3 divides L).
This script checks every row of every ring length from 3 to LMAX. Standard library only.

Usage: rings.py [LMAX]   (default 16)
"""
import sys
from collections import defaultdict


def masks(x, L):
    full = (1 << L) - 1
    rot = lambda v: ((v << 1) | (v >> (L - 1))) & full        # bit i of rot(v) is bit i-1 of v
    out = []
    for _ in range(3):
        out.append(~x & ~rot(x) & full)
        x = x ^ rot(x)
    return tuple(out)


def periodic(x, L, word):
    p = len(word)
    if L % p:
        return False
    bits = ''.join(str(x >> i & 1) for i in range(L))
    return any(bits == (word[k:] + word[:k]) * (L // p) for k in range(p))


def main(lmax):
    for L in range(3, lmax + 1):
        groups = defaultdict(list)
        for x in range(1 << L):
            groups[masks(x, L)].append(x)
        ambiguous = [g for g in groups.values() if len(g) > 1]
        for g in ambiguous:
            for x in g:
                assert periodic(x, L, '01') or periodic(x, L, '011'), f'L={L}: unexpected ambiguity {g}'
        expected = (L % 2 == 0) + (L % 3 == 0)
        assert len(ambiguous) == expected, f'L={L}: {len(ambiguous)} ambiguous classes, expected {expected}'
    print(f'PASS three masks determine the row on every ring of length 3..{lmax}, '
          f'except the rotations of 01 and 011')


if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 16)
