"""Independent finite diagnostics for Sections 3 and 7. Not a fast data structure.

Runs exact rational checks of the tree root-cell lemma and exhaustive Boolean
matrix gadget checks. The OMv assumption and asymptotic inequalities are
discussed in the manuscript. These experiments cannot establish hardness.
"""
from collections import deque
from fractions import Fraction
from itertools import product
import json
import math
import time
from datetime import datetime, timezone


def adjacency(n, edges):
    adj = [set() for _ in range(n)]
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)
    return adj


def connected(adj, cell):
    if not cell:
        return False
    seen = {next(iter(cell))}
    todo = list(seen)
    while todo:
        x = todo.pop()
        for y in adj[x] & cell:
            if y not in seen:
                seen.add(y)
                todo.append(y)
    return seen == cell


def diameter(adj, cell):
    ans = 0
    for s in cell:
        dist = {s: 0}
        todo = deque([s])
        while todo:
            x = todo.popleft()
            for y in adj[x] & cell:
                if y not in dist:
                    dist[y] = dist[x] + 1
                    todo.append(y)
        assert len(dist) == len(cell)
        ans = max(ans, max(dist.values()))
    return ans


def boundary(adj, cell):
    inside = {u for u in cell if adj[u] - cell}
    outside = set().union(*(adj[u] - cell for u in cell)) if cell else set()
    return inside, outside


def make_tree(n, eps):
    L = max(1, (eps.denominator // (2 * eps.numerator)))
    t = 0
    while 1 + 2 * L * (2 ** (t + 1) - 1) <= n:
        t += 1
    if t == 0:
        return adjacency(n, [(i, i+1) for i in range(n-1)]), L, t, set(), set()
    edges = []
    next_id = 1
    branch = set()
    leaves = set()
    layer = [0]
    for level in range(t):
        new_layer = []
        for parent in layer:
            branch.add(parent)
            for _ in range(2):
                v = parent
                for _ in range(L):
                    edges.append((v, next_id))
                    v = next_id
                    next_id += 1
                new_layer.append(v)
        layer = new_layer
    leaves.update(layer)
    tail = min(leaves)
    while next_id < n:
        edges.append((tail, next_id))
        tail = next_id
        next_id += 1
    assert next_id == n and len(edges) == n-1
    return adjacency(n, edges), L, t, branch, leaves


def check_trees():
    counts = dict(instances=0, root_subsets=0, connected_root_subsets=0,
                  no_original_leaf_cases=0, valid_root_cells=0, path_cases=0)
    eps_values = [Fraction(1), Fraction(3,4), Fraction(1,2), Fraction(1,3),
                  Fraction(1,4), Fraction(1,5), Fraction(1,8),
                  Fraction(1,16), Fraction(1,32)]
    for n in range(3, 17):
        for eps in eps_values:
            adj, L, t, branch, leaves = make_tree(n, eps)
            assert max(map(len, adj)) <= 3
            assert connected(adj, set(range(n)))
            counts['instances'] += 1
            if t == 0:
                counts['path_cases'] += 1
                assert eps * (n-1) < 1
            else:
                assert eps * (2*L-1) <= 1
                assert Fraction(1,4) <= eps * L <= 1
                assert n < 1 + 2*L*(2 ** (t+1) - 1)
                assert t*L + 1e-12 >= math.log1p(float(eps)*n)/(16*math.log(2)*float(eps))
            for mask in range(1 << (n-1)):
                cell = {0} | {j+1 for j in range(n-1) if (mask >> j) & 1}
                counts['root_subsets'] += 1
                if not connected(adj, cell):
                    continue
                counts['connected_root_subsets'] += 1
                _, outside = boundary(adj, cell)
                if t and not (cell & leaves):
                    p = len(cell & branch)
                    assert len(outside) == p+1
                    assert len(cell) <= p*(2*L-1)
                    assert len(outside) > eps*len(cell)
                    counts['no_original_leaf_cases'] += 1
                if len(outside) <= eps*len(cell):
                    counts['valid_root_cells'] += 1
                    if t:
                        assert cell & leaves
                        assert diameter(adj, cell) >= t*L
                    else:
                        assert len(cell) == n
    return counts


def make_omv(p, matrix_bits, padded):
    # a,b; columns; rows; a-leaves; 2p dummies; optional b-leaves.
    a, b = 0, 1
    cols = list(range(2, 2+p))
    rows = list(range(2+p, 2+2*p))
    al = list(range(2+2*p, 2+3*p))
    dummy = list(range(2+3*p, 2+5*p))
    bl = list(range(2+5*p, 2+5*p+(p*p if padded else 0)))
    n = 5*p+2+len(bl)
    edges = {(a,b)}
    edges |= {tuple(sorted((h,c))) for h in [a,b] for c in cols+dummy}
    edges |= {tuple(sorted((b,r))) for r in rows+bl}
    edges |= {tuple(sorted((a,x))) for x in al}
    for i,r in enumerate(rows):
        for j,c in enumerate(cols):
            if matrix_bits >> (i*p+j) & 1:
                edges.add(tuple(sorted((r,c))))
    return adjacency(n, edges), a,b,cols,rows,al,dummy,bl,edges


def check_omv():
    counts = dict(graphs=0, query_states=0, all_vector_transitions=0,
                  intermediate_cuts=0, intermediate_links=0,
                  constant_score_edges=0)
    for p in range(1,4):
        for mb in range(1 << (p*p)):
            for padded in (False,True):
                adj,a,b,cols,rows,al,dummy,bl,edges = make_omv(p,mb,padded)
                counts['graphs'] += 1
                n=len(adj)
                assert n == 5*p+2+(p*p if padded else 0)
                assert len(edges) == mb.bit_count()+8*p+1+(p*p if padded else 0)
                scores=[int(x in (a,b)) for x in range(n)]
                assert all(abs(scores[u]-scores[v]) <= 1 for u,v in edges)
                counts['constant_score_edges'] += len(edges)
                for vm in range(1 << p):
                    active={cols[j] for j in range(p) if vm >> j & 1}
                    cell={a}|set(al)|active
                    other=set(range(n))-cell
                    hits={rows[i] for i in range(p)
                          if any((mb >> (i*p+j) & 1) and (vm >> j & 1) for j in range(p))}
                    inside,outside=boundary(adj,cell)
                    expected={a,b}|set(cols)|set(dummy)|hits
                    assert inside|outside == expected
                    assert inside == {a}|active
                    assert len(inside)+len(outside)==3*p+2+len(hits)
                    assert p+1 <= len(cell) <= 2*p+1
                    assert len(expected)>len(cell)
                    assert 3*p+2 <= len(expected)<=4*p+2 < n
                    assert all(x==a or a in adj[x] for x in cell)
                    assert all(x==b or b in adj[x] for x in other)
                    assert diameter(adj,cell)<=2 and diameter(adj,other)<=2
                    counts['query_states'] += 1
                    for wm in range(1 << p):
                        counts['all_vector_transitions'] += 1
                        parent={x:(a if x in cell else b) for x in range(n) if x not in (a,b)}
                        for j,c in enumerate(cols):
                            if ((vm ^ wm) >> j) & 1:
                                del parent[c]
                                assert scores[c] == 0
                                assert all((h,x) in edges or (x,h) in edges for x,h in parent.items())
                                counts['intermediate_cuts'] += 1
                                new_parent=a if wm >> j & 1 else b
                                parent[c]=new_parent
                                assert scores[new_parent]-1==scores[c]
                                counts['intermediate_links'] += 1
                        target={cols[j] for j in range(p) if wm >> j & 1}
                        assert {c for c in cols if parent[c]==a} == target
    return counts


if __name__=='__main__':
    started=datetime.now(timezone.utc).isoformat()
    wall=time.monotonic()
    results={'scope':'Finite diagnostics, not asymptotic proof or fast implementation',
             'started_utc':started,'tree':check_trees(),'omv':check_omv(),
             'status':'PASS'}
    results['finished_utc']=datetime.now(timezone.utc).isoformat()
    results['elapsed_seconds']=time.monotonic()-wall
    print(json.dumps(results,indent=2))
