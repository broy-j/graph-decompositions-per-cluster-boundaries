#!/usr/bin/env python3
"""Exact small-graph diagnostics for sparse certificates.

Uses all labeled simple graphs through five vertices and seeded graphs on
six through nine vertices. This is a diagnostic, not a proof substitute.
"""
from __future__ import annotations
import json
from collections import Counter
from fractions import Fraction
import itertools
import random



def labels(adj):
    n = len(adj)
    ranks = [0] * n
    remaining = (1 << n) - 1
    out = {}
    order = []
    while remaining:
        x = max((v for v in range(n) if remaining >> v & 1),
                key=lambda v: (ranks[v], -v))
        remaining ^= 1 << x
        order.append(x)
        ys = adj[x] & remaining
        while ys:
            bit = ys & -ys
            ys ^= bit
            y = bit.bit_length() - 1
            ranks[y] += 1
            out[min(x, y), max(x, y)] = ranks[y]
    return out, order


def graph_from_labels(n, edge_labels, k):
    adj = [0] * n
    for (u, v), level in edge_labels.items():
        if level <= k:
            adj[u] |= 1 << v
            adj[v] |= 1 << u
    return adj


def closed_neighborhood(adj, mask):
    ans = mask
    while mask:
        bit = mask & -mask
        mask ^= bit
        ans |= adj[bit.bit_length() - 1]
    return ans


def components(adj, active):
    result = []
    unseen = active
    while unseen:
        part = unseen & -unseen
        while True:
            enlarged = closed_neighborhood(adj, part) & active
            if enlarged == part:
                break
            part = enlarged
        result.append(part)
        unseen &= ~part
    return tuple(result)


def forest(adj):
    n = len(adj)
    edges = sum(x.bit_count() for x in adj) // 2
    return edges == n - len(components(adj, (1 << n) - 1))


def radius_profiles(adj):
    n = len(adj)
    full = (1 << n) - 1
    out = {}
    for cell in range(1, full):
        outside = full ^ cell
        plus_reach, minus_reach = cell, outside
        entries = []
        for radius in range(1, n):
            plus_reach = closed_neighborhood(adj, plus_reach)
            minus_reach = closed_neighborhood(adj, minus_reach)
            entries.append(((plus_reach & outside).bit_count(),
                            (minus_reach & cell).bit_count()))
        out[cell] = entries
    return out


def audit_graph(adj, counts):
    n = len(adj)
    full = (1 << n) - 1
    edge_labels, order = labels(adj)
    counts['graphs'] += 1
    for level in set(edge_labels.values()):
        f = [0] * n
        for (u, v), ell in edge_labels.items():
            if ell == level:
                f[u] |= 1 << v
                f[v] |= 1 << u
        assert forest(f)
        counts['forest_layers'] += 1
    if n < 2:
        return
    pg = radius_profiles(adj)
    for k in range(1, n):
        h = graph_from_labels(n, edge_labels, k)
        assert sum(x.bit_count() for x in h) // 2 <= k * (n - 1)
        for deleted in range(full + 1):
            if deleted.bit_count() < k:
                active = full ^ deleted
                assert components(adj, active) == components(h, active)
                counts['failure_sets'] += 1
        ph = radius_profiles(h)
        for cell in pg:
            for (bg, ig), (bh, ih) in zip(pg[cell], ph[cell]):
                assert min(k, bg) == min(k, bh)
                assert min(k, ig) == min(k, ih)
                assert min(k + 1, bg + ig) == min(k + 1, bh + ih)
                counts['all_radius_boundary_comparisons'] += 1
        counts['certificates'] += 1
    if len(components(adj, full)) == 1:
        noncuts = [v for v in range(n)
                   if len(components(adj, full ^ (1 << v))) <= 1]
        for v in noncuts:
            assert len(noncuts) >= adj[v].bit_count() + 1
            counts['noncut_lemma_vertices'] += 1
        m = sum(a.bit_count() for a in adj) // 2
        for alpha in (Fraction(1, 4), Fraction(1, 2), Fraction(1)):
            good = all(Fraction(sum(pg[cell][0]), 1) > alpha * cell.bit_count()
                       for cell in pg if len(components(adj, cell)) == 1)
            if good:
                d = (alpha.numerator * (n - 1)) // alpha.denominator
                assert 2 * m >= d * (d + 1)
                counts['universal_preserver_bound_checks'] += 1


def main():
    counts = Counter()
    for n in range(6):
        pairs = list(itertools.combinations(range(n), 2))
        for mask in range(1 << len(pairs)):
            adj = [0] * n
            for i, (u, v) in enumerate(pairs):
                if mask >> i & 1:
                    adj[u] |= 1 << v
                    adj[v] |= 1 << u
            audit_graph(adj, counts)
    rng = random.Random(18182026)
    for n in range(6, 10):
        pairs = list(itertools.combinations(range(n), 2))
        for j in range(80):
            density = ((j % 9) + 1) / 10
            adj = [0] * n
            for u, v in pairs:
                if rng.random() < density:
                    adj[u] |= 1 << v
                    adj[v] |= 1 << u
            audit_graph(adj, counts)
    tight = []
    for n in range(3, 25):
        full = (1 << n) - 1
        adj = [full ^ (1 << v) for v in range(n)]
        edge_labels, order = labels(adj)
        for k in range(1, n - 1):
            h = graph_from_labels(n, edge_labels, k)
            v = order[-1]
            cell = 1 << v
            bh = (closed_neighborhood(h, cell) & ~cell).bit_count() + 1
            assert bh == k + 1 and bh < n
            tight.append({'n': n, 'k': k, 'certificate_boundary': bh,
                          'original_boundary': n})
    result = {'status': 'all assertions passed',
              'scope': 'All labeled simple graphs on at most five vertices, plus 320 seeded graphs on six through nine vertices',
              'counts': dict(counts),
              'sharpness_cases': len(tight),
              'sharpness_first_cases': tight[:8],
              'warning': 'Finite diagnostics. See Section 7 for the certificate argument.'}
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
