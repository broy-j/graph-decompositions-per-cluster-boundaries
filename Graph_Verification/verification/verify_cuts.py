"""Exact finite diagnostics for Section 9. No asymptotic max-flow benchmark."""
from collections import deque
from fractions import Fraction as F
from itertools import combinations, permutations
import json
import random
import time



def graph(n, edges):
    a = [set() for _ in range(n)]
    for u, v in edges:
        a[u].add(v)
        a[v].add(u)
    return a


def cut(a, s):
    return sum(bool((a[v] | {v}) & s) and bool((a[v] | {v}) - s) for v in range(len(a)))


def components(a, s):
    rem = set(s)
    out = []
    while rem:
        seen = {next(iter(rem))}
        q = list(seen)
        for v in q:
            for w in a[v] & rem - seen:
                seen.add(w)
                q.append(w)
        rem -= seen
        out.append(seen)
    return out


def distances(a, starts, allowed):
    d = {v: 0 for v in starts}
    q = deque(starts)
    while q:
        u = q.popleft()
        for v in a[u] & allowed:
            if v not in d:
                d[v] = d[u] + 1
                q.append(v)
    return d


def subsets(s):
    b = list(s)
    for mask in range(1 << len(b)):
        yield {b[i] for i in range(len(b)) if mask >> i & 1}


def closure_checks(rng):
    stats = dict(graphs=0, seeds=0, minimizers=0, deletion_checks=0, donor_checks=0)
    for n in [4, 5, 6, 7]:
        for trial in range(12):
            a = graph(n, [e for e in combinations(range(n), 2) if rng.random() < .35])
            allsets = list(subsets(range(n)))
            f = {frozenset(s): cut(a, s) for s in allsets}
            lam = F(1, 2) if trial % 2 else F(3, 4)
            seeds = [s for s in allsets if s and len(components(a, s)) == 1]
            rng.shuffle(seeds)
            for seed in seeds[:8]:
                candidates = [s for s in allsets if seed <= s]
                best = min(f[frozenset(s)] + lam * len(s) for s in candidates)
                opts = [s for s in candidates if f[frozenset(s)] + lam * len(s) == best]
                stats["seeds"] += 1
                for c in opts:
                    stats["minimizers"] += 1
                    assert len(components(a, c)) == 1
                    rad = max(distances(a, seed, c).values())
                    assert (1 + lam / 2) ** ((rad + 1) // 2) <= 1 + lam * len(c) / 2
                    if f[frozenset(seed)] <= lam * len(seed):
                        assert f[frozenset(c)] <= lam * len(c)
                        assert len(c) <= 2 * len(seed)
                    for d in subsets(c - seed):
                        assert f[frozenset(c - d)] - f[frozenset(c)] >= lam * len(d)
                        assert f[frozenset(d)] >= lam * len(d)
                        stats["deletion_checks"] += 1
                    for donor in allsets:
                        if donor & seed or f[frozenset(donor)] > lam * len(donor):
                            continue
                        assert f[frozenset(donor - c)] <= lam * len(donor - c)
                        if f[frozenset(c)] <= lam * len(c):
                            assert f[frozenset(donor | c)] <= lam * len(donor | c)
                        stats["donor_checks"] += 1
            stats["graphs"] += 1
    return stats


def donor_obstruction():
    edges = list(combinations(range(8), 2)) + list(combinations(range(8, 16), 2))
    edges += [(16, i) for i in [0, 1, 2, 8, 17]] + [(17, 18)]
    a = graph(19, edges)
    seed = set(range(8))
    lam = F(3, 4)
    values = []
    for rest in subsets(set(range(19)) - seed):
        c = seed | rest
        values.append((F(cut(a, c)) + lam * len(c), c))
    best = min(v for v, _ in values)
    opts = [c for v, c in values if v == best]
    c = seed | {16}
    assert opts == [c]
    donor = set(range(8, 16)) | {16, 17}
    remainder = donor - c
    assert cut(a, donor) == 6 and cut(a, remainder) == 4
    assert cut(a, {17}) == 3
    assert cut(a, donor) <= lam * len(donor)
    assert cut(a, remainder) <= lam * len(remainder)
    return dict(n=19, supersets_checked=len(values), unique_optimizer=sorted(c),
                optimum=str(best), donor_cut=6, remainder_cut=4, bad_singleton_cut=3)


def star_obstruction():
    a = graph(8, [(0, i) for i in range(1, 8)])
    y = [F(1, 2)] * 8
    y[1], y[2] = F(1), F(0)
    val = sum(max(y[u] for u in a[v] | {v}) - min(y[u] for u in a[v] | {v}) for v in range(8))
    assert val == 2 and sum(y) == 4
    for c in subsets(range(1, 8)):
        if c:
            assert cut(a, c) == len(c) + 1
    return dict(n=8, fractional_mass="4", lovasz_cut="2", checked_nonhub_sets=127)


def merger_graph(k):
    p = 3 * k
    adj = []
    def new():
        adj.append(set())
        return len(adj) - 1
    def edge(u, v):
        adj[u].add(v)
        adj[v].add(u)
    cores, private, ports, hubs = [], [], [], []
    for i in range(k):
        d = 1 + (i > 0) + (i < k - 1)
        hub = new()
        hubs.append(hub)
        c = {hub}
        pp = []
        for j in range(2 * (p + d) - 1):
            v = new()
            edge(hub, v)
            c.add(v)
            if j < p:
                pp.append(v)
        cores.append(c)
        ports.append(pp)
        center = new()
        dd = {center}
        w = None
        for j in range(2 * (p + 1) - 1):
            v = new()
            edge(center, v)
            dd.add(v)
            if j == 0:
                w = v
        private.append(dd)
        for v in pp:
            edge(w, v)
    connectors = []
    for i in range(k - 1):
        u = new()
        connectors.append(u)
        for v in ports[i] + ports[i + 1]:
            edge(u, v)
    return adj, cores, private, connectors, hubs


def merger_checks(rng):
    output = []
    for k in [2, 3, 4, 6, 10]:
        a, cores, private, us, hubs = merger_graph(k)
        assert len(a) == 12 * k * k + 9 * k - 5
        assert sum(map(len, a)) // 2 == 21 * k * k - 4
        for c in cores + private:
            assert 2 * cut(a, c) == len(c)
        if k <= 4:
            orders = list(permutations(range(k - 1)))
        else:
            orders = [tuple(range(k - 1)), tuple(reversed(range(k - 1)))]
            for _ in range(5):
                order = list(range(k - 1))
                rng.shuffle(order)
                orders.append(tuple(order))
        for order in orders:
            current = [set(c) for c in cores]
            indices = [{i} for i in range(k)]
            for j in order:
                u = us[j]
                touching = [i for i, c in enumerate(current) if a[u] & c]
                assert len(touching) == 2
                for i in touching:
                    c, ids = current[i], indices[i]
                    assert F(len(c), 2) - cut(a, c) == F(5, 2) * (len(ids) - 1)
                    assert cut(a, c | {u}) - cut(a, c) == 3 * k
                    assert 2 * cut(a, c | {u}) > len(c) + 1
                newc = {u} | set.union(*(current[i] for i in touching))
                newids = set.union(*(indices[i] for i in touching))
                assert 2 * cut(a, newc) <= len(newc)
                keep = [i for i in range(len(current)) if i not in touching]
                current = [current[i] for i in keep] + [newc]
                indices = [indices[i] for i in keep] + [newids]
            assert len(current) == 1
            assert distances(a, [hubs[0]], current[0])[hubs[-1]] == 2 * k
        alternative = [cores[i] | private[i] | ({us[i]} if i < k - 1 else set()) for i in range(k)]
        diam = 0
        for c in alternative:
            assert 2 * cut(a, c) <= len(c)
            for v in c:
                d = distances(a, [v], c)
                assert len(d) == len(c)
                diam = max(diam, max(d.values()))
        assert diam <= 5
        output.append(dict(k=k, n=len(a), m=sum(map(len, a)) // 2, orders_checked=len(orders),
                           bad_diameter_lower_bound=2*k, valid_alternative_diameter=diam))
    return output


class Dinic:
    def __init__(self, n):
        self.g = [[] for _ in range(n)]
    def add(self, u, v, cap):
        a = [v, cap, len(self.g[v]), cap]
        b = [u, 0, len(self.g[u]), 0]
        self.g[u].append(a)
        self.g[v].append(b)
        return a
    def flow(self, s, t):
        total = 0
        while True:
            level = [-1] * len(self.g)
            level[s] = 0
            q = deque([s])
            while q:
                u = q.popleft()
                for v, c, _, _ in self.g[u]:
                    if c and level[v] < 0:
                        level[v] = level[u] + 1
                        q.append(v)
            if level[t] < 0:
                return total
            it = [0] * len(self.g)
            def send(u, f):
                if u == t:
                    return f
                while it[u] < len(self.g[u]):
                    e = self.g[u][it[u]]
                    v, c, rev, _ = e
                    if c and level[v] == level[u] + 1:
                        z = send(v, min(f, c))
                        if z:
                            e[1] -= z
                            self.g[v][rev][1] += z
                            return z
                    it[u] += 1
                return 0
            while True:
                z = send(s, 10**18)
                if not z:
                    break
                total += z


def slot_round(weights, x, machines):
    n = len(weights)
    Q = 1
    while Q < 2*n:
        Q *= 2
    frac = []
    for row in x:
        nums = {i: (Q*v.numerator)//v.denominator for i, v in row.items()}
        todo = Q - sum(nums.values())
        for i in sorted(row):
            if todo and Q*row[i] != nums[i]:
                nums[i] += 1
                todo -= 1
        assert todo == 0
        frac.append({i: z for i, z in nums.items() if z})
    edges, slot_owner, slot_fill = [], [], []
    for i in range(machines):
        items = sorted([(j, row[i]) for j, row in enumerate(frac) if i in row],
                       key=lambda z: (-weights[z[0]], z[0]))
        current = None
        for j, amount in items:
            while amount:
                if current is None or slot_fill[current] == Q:
                    current = len(slot_owner)
                    slot_owner.append(i)
                    slot_fill.append(0)
                take = min(amount, Q-slot_fill[current])
                edges.append([j, n+1+current, take])
                slot_fill[current] += take
                amount -= take
    dummy = n
    for r, total in enumerate(slot_fill):
        if total < Q:
            edges.append([dummy, n+1+r, Q-total])
    nv = n+1+len(slot_owner)
    passes = 0
    denom = Q
    while denom > 1:
        adj = [[] for _ in range(nv)]
        for z, (u, v, w) in enumerate(edges):
            if w % 2:
                adj[u].append((v, z))
                adj[v].append((u, z))
        assert all(len(ls) % 2 == 0 for ls in adj)
        used = set()
        for start in range(nv):
            while adj[start]:
                stack, path, tour = [start], [], []
                while stack:
                    v = stack[-1]
                    while adj[v] and adj[v][-1][1] in used:
                        adj[v].pop()
                    if adj[v]:
                        w, e = adj[v].pop()
                        used.add(e)
                        stack.append(w)
                        path.append(e)
                    else:
                        stack.pop()
                        if path:
                            tour.append(path.pop())
                assert len(tour) % 2 == 0
                for z, e in enumerate(tour):
                    edges[e][2] += 1 if z % 2 == 0 else -1
        for edge in edges:
            assert edge[2] >= 0 and edge[2] % 2 == 0
            edge[2] //= 2
        denom //= 2
        passes += 1
    assignment = {}
    loads = [0] * machines
    for u, v, w in edges:
        assert w in (0, 1)
        if w and u != dummy:
            assert u not in assignment
            i = slot_owner[v-(n+1)]
            assignment[u] = i
            loads[i] += weights[u]
    assert len(assignment) == n
    for i in range(machines):
        maximum = max([weights[j] for j in range(n) if x[j].get(i, 0)] + [0])
        before = sum(weights[j] * x[j].get(i, 0) for j in range(n))
        assert loads[i] <= before + F(3,2)*maximum
    return assignment, loads, passes, len(edges)


def rounding_checks(rng):
    results = []
    for n, machines in [(5, 3), (12, 5), (30, 8), (60, 12)]:
        for trial in range(10):
            weights = [rng.randrange(1, 25) for _ in range(n)]
            elig = []
            seedx = []
            for j in range(n):
                es = sorted(rng.sample(range(machines), rng.randrange(1, machines+1)))
                elig.append(es)
                seedx.append({i: F(1, len(es)) for i in es})
            W = [max([weights[j] for j in range(n) if i in elig[j]] + [0]) for i in range(machines)]
            raw = [sum(weights[j]*seedx[j].get(i, 0) for j in range(n)) for i in range(machines)]
            beta = [(z.numerator+z.denominator-1)//z.denominator for z in raw]
            budgets = [beta[i]+2*W[i] for i in range(machines)]
            s, t = n+machines, n+machines+1
            flow = Dinic(t+1)
            refs = {}
            for j, w in enumerate(weights):
                flow.add(s, j, w)
                for i in elig[j]:
                    refs[j,i] = flow.add(j, n+i, sum(weights)+1)
            for i, b in enumerate(beta):
                flow.add(n+i, t, b)
            assert flow.flow(s,t) == sum(weights)
            x = [{i: F(refs[j,i][3]-refs[j,i][1], weights[j]) for i in elig[j]
                  if refs[j,i][3] != refs[j,i][1]} for j in range(n)]
            assignment, loads, passes, edges = slot_round(weights, x, machines)
            assert all(loads[i] <= budgets[i] for i in range(machines))
            assert all(assignment[j] in elig[j] for j in range(n))
            results.append(dict(jobs=n, cores=machines, euler_passes=passes, slot_edges=edges))
    return dict(instances=len(results), jobs_rounded=sum(z["jobs"] for z in results),
                maximum_euler_passes=max(z["euler_passes"] for z in results),
                total_slot_edges=sum(z["slot_edges"] for z in results))


def main():
    start = time.time()
    rng = random.Random(33071)
    out = dict(seed=33071, closure=closure_checks(rng), donor=donor_obstruction(),
               fractional_star=star_obstruction(), merger=merger_checks(rng),
               rounding=rounding_checks(rng))
    out["status"] = "all assertions passed"
    out["wall_seconds"] = round(time.time()-start, 3)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
