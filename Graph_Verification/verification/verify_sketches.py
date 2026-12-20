#!/usr/bin/env python3
"""Exact tests of the balanced two-sided threshold reduction and union lemma."""
from collections import Counter
from fractions import Fraction
import itertools
import json
import random


def add(adj, u, v):
    adj[u] |= 1 << v
    adj[v] |= 1 << u


def build(a, b, matrix, alpha):
    t = a + b + 2
    length = (4 * alpha.denominator + alpha.numerator - 1) // alpha.numerator
    base = 2 + a + b + length * t
    n = 2 * base
    adj = [0] * n
    ah, bh = 0, 1
    left = list(range(2, 2 + a))
    right = list(range(2 + a, 2 + a + b))
    add(adj, ah, bh)
    for x in left:
        add(adj, ah, x)
        add(adj, bh, x)
    for y in right:
        add(adj, bh, y)
    for i, x in enumerate(left):
        for j, y in enumerate(right):
            if matrix >> (i * b + j) & 1:
                add(adj, x, y)
    branches = []
    at = 2 + a + b
    for _ in range(t):
        block = list(range(at, at + length))
        at += length
        u, v = block[:2]
        add(adj, ah, u)
        add(adj, u, v)
        add(adj, v, bh)
        for leaf in block[2:]:
            add(adj, u, leaf)
        branches.append(sum(1 << x for x in block))
    assert at == base
    for leaf in range(base, n):
        add(adj, bh, leaf)
    return adj, left, right, branches, length


def boundary(adj, cell):
    full = (1 << len(adj)) - 1
    complement = full ^ cell
    inside, outside = 0, 0
    for x, neighbors in enumerate(adj):
        if cell >> x & 1:
            if neighbors & complement:
                inside += 1
            outside |= neighbors & complement
    return inside + outside.bit_count()


def eccentricity(adj, cell, root):
    reached = 1 << root
    distance = 0
    while reached != cell:
        next_reached = reached
        for x in range(len(adj)):
            if reached >> x & 1:
                next_reached |= adj[x] & cell
        assert next_reached != reached, 'Disconnected query cell'
        reached = next_reached
        distance += 1
    return distance


def main():
    counts = Counter()
    for alpha in (Fraction(1, 4), Fraction(1, 2), Fraction(3, 4)):
        beta = alpha + Fraction(1, 100)
        a, b = 3, 3
        for matrix in range(1 << (a * b)):
            adj, left, right, branches, length = build(a, b, matrix, alpha)
            full = (1 << len(adj)) - 1
            for selected in range(1 << a):
                cell = 1
                covered = 0
                s = selected.bit_count()
                for i, x in enumerate(left):
                    if selected >> i & 1:
                        cell |= 1 << x
                        for j in range(b):
                            if matrix >> (i * b + j) & 1:
                                covered |= 1 << j
                z = covered.bit_count()
                baseline = a + len(branches) + 2
                for t in range(len(branches) + 1):
                    assert cell.bit_count() == 1 + s + length * t
                    assert 2 * cell.bit_count() <= len(adj)
                    assert boundary(adj, cell) == baseline + z
                    assert boundary(adj, full ^ cell) == baseline + z
                    assert eccentricity(adj, cell, 0) <= 2
                    assert eccentricity(adj, full ^ cell, 1) <= 3
                    if t == 0:
                        assert baseline + z > beta * cell.bit_count()
                    if t == len(branches):
                        assert baseline + z < alpha * cell.bit_count()
                    if t > 0:
                        size = cell.bit_count()
                        prior_size = size - length
                        # Exactly the possibilities for the first YES at t.
                        if baseline + z > alpha * prior_size and baseline + z < beta * size:
                            low = alpha * prior_size - baseline
                            high = beta * size - baseline
                            assert low < z < high
                            assert high - low == (beta - alpha) * size + alpha * length
                            counts['first_yes_calibrations'] += 1
                    counts['gadget_queries'] += 1
                    if t < len(branches):
                        cell |= branches[t]
            counts['gadget_graphs'] += 1
    rng = random.Random(181813)
    for n in range(2, 15):
        for _ in range(60):
            adj = [0] * n
            for u, v in itertools.combinations(range(n), 2):
                if rng.random() < 0.35:
                    add(adj, u, v)
            color_count = rng.randint(2, min(6, n))
            cells = [0] * color_count
            for v in range(n):
                cells[rng.randrange(color_count)] |= 1 << v
            for chosen in range(1 << color_count):
                union = 0
                upper = 0
                for i, cell in enumerate(cells):
                    if chosen >> i & 1:
                        union |= cell
                        upper += boundary(adj, cell)
                assert boundary(adj, union) <= upper
                counts['union_subadditivity_checks'] += 1
    result = {'status': 'all assertions passed', 'counts': dict(counts),
              'scope': 'All 3-by-3 incidence matrices; alpha in {1/4,1/2,3/4}; all left queries and padding positions; seeded partition checks',
              'warning': 'Finite checks of formulas and structural facts, not a proof of the asymptotic information lower bound.'}
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
