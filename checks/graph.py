#!/usr/bin/env python3
"""The generating graph of a certified tail (docs/certificates.md, "Generating graph").

Each occupied residue c has exactly one prefix term t with c - t occupied (condition (ii) of the
lemma); the edge c - t -> c carries the label t. The reversed graph is a function on the residues,
so every component has one cycle. Reports cycles, windings, depth, labels, even residues and
parity-changing edges, and optionally checks expectations:

  graph.py certificates/4-5.json --expect v45
  graph.py CERT --expect odd-family:K      V(8, 10+16K, 19+24K): the conjectured formulas at K

Standard library only.
"""
import json
import sys


def build(cert):
    P, R, T = cert['period'], set(cert['residues']), cert['prefix']
    parent, label = {}, {}
    for c in R:
        ts = [t for t in T if (c - t) % P in R]
        assert len(ts) == 1, f'residue {c} has {len(ts)} parents'
        label[c], parent[c] = ts[0], (c - ts[0]) % P
    kids = {c: [] for c in R}
    for c, p in parent.items():
        kids[p].append(c)
    indeg = {c: len(kids[c]) for c in R}
    stack, off = [c for c in R if indeg[c] == 0], []
    while stack:
        c = stack.pop()
        off.append(c)
        indeg[parent[c]] -= 1
        if indeg[parent[c]] == 0:
            stack.append(parent[c])
    on = R - set(off)
    cycles, seen = [], set()
    for c in sorted(on):
        if c in seen:
            continue
        cyc, x = [], c
        while x not in seen:
            seen.add(x)
            cyc.append(x)
            x = parent[x]
        cycles.append(cyc)
    depth = {c: 0 for c in on}
    for c in reversed(off):
        depth[c] = depth[parent[c]] + 1
    return P, R, parent, label, kids, cycles, depth


def summary(cert):
    P, R, parent, label, kids, cycles, depth = build(cert)
    windings = [sum(label[c] for c in cyc) // P for cyc in cycles]
    for cyc, k in zip(cycles, windings):
        assert sum(label[c] for c in cyc) == k * P
    even = sorted(c for c in R if c % 2 == 0) if P % 2 == 0 else None
    flips = sorted((parent[c], label[c], c) for c in R if label[c] % 2) if P % 2 == 0 else None
    return dict(P=P, R=R, parent=parent, label=label, kids=kids, cycles=cycles, windings=windings,
                depth=max(depth.values()), even=even, flips=flips)


def expect_v45(s):
    assert s['P'] == 202 and len(s['R']) == 33
    assert s['even'] == [22, 66, 72, 104, 110, 148, 192]
    assert len(s['cycles']) == 1 and len(s['cycles'][0]) == 16 and s['windings'] == [1]
    assert all(c % 2 for c in s['cycles'][0]), 'cycle not all odd'
    assert all(s['label'][c] == 5 and not s['kids'][c] for c in s['even']), 'evens: +5 leaves'
    assert sorted(set(s['label'].values())) == [5, 8, 12, 42]
    return 'one all-odd 16-cycle (winding 1); the seven even classes are leaves, each reached by +5'


def expect_odd_family(s, k):
    a = 10 + 16 * k
    assert s['P'] == 540 + 736 * k, 'period'
    assert len(s['R']) == 107 + 142 * k, 'occupied'
    assert len(s['even']) == 48 + 66 * k, 'even residues'
    assert len(s['cycles']) == 1 and len(s['cycles'][0]) == 44 + 32 * k and s['windings'] == [1], 'cycle'
    assert all(c % 2 for c in s['cycles'][0]), 'cycle not all odd'
    assert s['depth'] == 39 + 24 * k, 'depth'
    assert s['flips'] == [(529 + 712 * k, 77 + 104 * k, 66 + 80 * k)], 'parity-changing edges'
    return f'V(8,{a},{19 + 24 * k}) matches the conjectured formulas at k = {k}'


if __name__ == '__main__':
    path = sys.argv[1]
    cert = json.load(open(path))
    s = summary(cert)
    parity = ''
    if s['P'] % 2 == 0:
        kinds = ['odd' if all(c % 2 for c in cyc) else 'even' if not any(c % 2 for c in cyc) else 'mixed'
                 for cyc in s['cycles']]
        parity = f", cycle parity {kinds}"
    print(f"{path}: P = {s['P']}, |R| = {len(s['R'])}, cycles {[len(c) for c in s['cycles']]} "
          f"(windings {s['windings']}){parity}, depth {s['depth']}, labels {sorted(set(s['label'].values()))[:12]}")
    if '--expect' in sys.argv:
        what = sys.argv[sys.argv.index('--expect') + 1]
        if what == 'v45':
            print('PASS', expect_v45(s))
        elif what.startswith('odd-family:'):
            print('PASS', expect_odd_family(s, int(what.split(':')[1])))
        else:
            sys.exit(f'unknown expectation {what}')
