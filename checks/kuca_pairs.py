#!/usr/bin/env python3
"""A second, independent implementation of Lemma 2 (docs/certificates.md) for the smaller counterexamples.

checks/kuca_pairs.c certifies all seven odd-seed pairs. This script redoes two of them with different code, in
the Python standard library, so that the result does not rest on a single program: it counts representations
of every n through L = s + m + P - 1 directly from the definition (all members x <= n/2, stopping at two), then
checks the three conditions of Lemma 2, the least period and the earliest onset.

Usage: kuca_pairs.py [a b s P ...]    (default: V(7,9) and V(9,13); m = 20000)
"""
import sys

M = 20000


def certify(a, b, s, P, m=M):
    L = s + m + P - 1
    member = bytearray(L + 1)
    members = []
    for n in range(1, L + 1):
        if n == a or n == b:
            reps = 1
        elif n < b:
            reps = 0
        else:
            reps = 0
            for x in members:                      # increasing; x = n - x allowed
                if 2 * x > n:
                    break
                if member[n - x]:
                    reps += 1
                    if reps == 2:
                        break
        if reps == 1:
            member[n] = 1
            members.append(n)
    evens = [x for x in members if x % 2 == 0]
    assert evens and max(evens) < s and max(evens) <= m, 'condition 1: an even term at or beyond the onset'
    assert member[s:s + m] == member[s + P:s + P + m], 'condition 2: the overlap'
    small_odd = [x for x in members if x % 2 and x <= m]
    for n in range(s + m + (s + m) % 2, L + 1, 2):
        found = 0
        for x in small_odd:
            if 2 * x >= n:
                break
            if member[n - x]:
                found += 1
                if found == 2:
                    break
        assert found == 2, f'condition 3 at {n}'
    assert member[s - 1] != member[s - 1 + P], 'onset not earliest'
    q, r = 2, P
    while r > 1:
        if r % q == 0:
            d = P // q
            block = member[s:s + P]
            assert block != block[d:] + block[:d], f'period P/{q}'
            while r % q == 0:
                r //= q
        q += 1
    print(f'PASS V({a},{b}) by a second implementation: onset {s}, period {P}, '
          f'{sum(member[s:s + P])} terms per period, even terms {evens}')


if __name__ == '__main__':
    args = [int(x) for x in sys.argv[1:]]
    cases = [args[i:i + 4] for i in range(0, len(args), 4)] or [[7, 9, 170520, 2218], [9, 13, 16434, 404918]]
    for case in cases:
        certify(*case)
