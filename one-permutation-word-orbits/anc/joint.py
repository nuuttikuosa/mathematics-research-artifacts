"""Corollary 6. Run from the article directory with python -B anc/joint.py.
Only the small cases enumerate permutations. The interpolation test counts
allowed CRT residues by an exact recursion on the subdivided graph.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from math import isqrt, lcm, prod


def direct(lengths):
    """Count cycles and fixed positions on the explicit wiring after each turn."""
    out = Counter()
    for a in range(lcm(*lengths)):
        image = []
        for length in lengths:
            start = len(image)
            image.extend(start + (i + a) % length for i in range(length))
        seen = set()
        cycles = 0
        for i in range(len(image)):
            if i in seen:
                continue
            cycles += 1
            while i not in seen:
                seen.add(i)
                i = image[i]
        out[cycles, sum(i == j for i, j in enumerate(image))] += 1
    return out


def multiply(x, y):
    result = Counter()
    for (a, b), c in x.items():
        for (i, j), d in y.items():
            result[a + i, b + j] += c * d
    return result


def joint(labels, edges):
    """Binary variable elimination, with sparse bivariate polynomials."""
    factors = []
    for i, p in enumerate(labels):
        factors.append(((i,), {(0,): Counter({(0, 0): p - 1}),
                               (1,): Counter({(0, 0): 1})}))
    for i, j in edges:
        p, q = labels[i], labels[j]
        table = {}
        for a, b in product((0, 1), repeat=2):
            table[a, b] = Counter({(p**a * q**b, a * b * p * q): 1})
        factors.append(((i, j), table))
    for v in range(len(labels)):
        use = [f for f in factors if v in f[0]]
        factors = [f for f in factors if v not in f[0]]
        scope = sorted({i for s, _ in use for i in s} - {v})
        table = {}
        for key in product((0, 1), repeat=len(scope)):
            values = dict(zip(scope, key))
            table[key] = Counter()
            for a in (0, 1):
                values[v] = a
                term = Counter({(0, 0): 1})
                for s, f in use:
                    term = multiply(term, f[tuple(values[i] for i in s)])
                table[key].update(term)
        factors.append((tuple(scope), table))
    result = Counter({(0, 0): 1})
    for s, f in factors:
        assert not s
        result = multiply(result, f[()])
    return result


def residue_count(labels, edges):
    """Count CRT assignments in which no edge has both residues zero."""
    neighbours = [0] * len(labels)
    for i, j in edges:
        neighbours[i] |= 1 << j
        neighbours[j] |= 1 << i

    @lru_cache(None)
    def count(mask):
        if not mask:
            return 1
        bit = mask & -mask
        v = bit.bit_length() - 1
        rest = mask ^ bit
        forced = rest & neighbours[v]
        ways = prod(labels[j] - 1 for j in range(len(labels)) if forced >> j & 1)
        return (labels[v] - 1) * count(rest) + ways * count(rest ^ forced)

    total = count((1 << len(labels)) - 1)
    count.cache_clear()
    return total


def all_small():
    graphs = turns = 0
    for nv in range(2, 5):
        labels = (3, 5, 7, 11)[:nv]
        all_edges = list(combinations(range(nv), 2))
        for mask in range(1 << len(all_edges)):
            edges = [e for k, e in enumerate(all_edges) if mask >> k & 1]
            if len({v for e in edges for v in e}) != nv:
                continue
            lengths = [labels[i] * labels[j] for i, j in edges]
            G = direct(lengths)
            assert G == joint(labels, edges)
            assert sum(G.values()) == prod(labels)
            free = sum(c for (j, k), c in G.items() if not k)
            assert free == residue_count(labels, edges)
            if set(lengths) == {15, 21, 35}:
                assert free == 92
            graphs += 1
            turns += sum(G.values())
    print("graphs without isolates", graphs, "turns", turns,
          "joint coefficients and fixed-point-free counts agree")
    print("triangle, fixed-point-free powers 92 of 105")


def lagrange(grid, x, r):
    return [prod((x - b) * pow(a - b, -1, r) % r for b in grid if b != a) % r
            for a in grid]


def signed_grid():
    # A K4 core with one 16-edge path and five 4-edge paths.
    # Give the first new vertex at distance four its own type.
    edges = []
    nv = 4
    for idx, (v, w) in enumerate(combinations(range(4), 2)):
        length = 16 if idx == 0 else 4
        path = [v, *range(nv, nv + length - 1), w]
        edges.extend(zip(path, path[1:]))
        nv += length - 1
    groups = [list(range(4)), [7], [v for v in range(4, nv) if v != 7]]
    assert (nv, len(edges)) == (34, 36)
    # Use small labels for finite tests. Computations at -1 occur only
    # after interpolation, never as the residue of an actual label.
    r = 101
    primes = [p for p in range(5003, 100000, 2)
              if all(p % i for i in range(3, isqrt(p) + 1, 2))]
    pools = {}
    for p in primes:
        if p % r != 1:
            pools.setdefault(pow(p - 1, -1, r), []).append(p)
    choices = iter(a for a, ps in sorted(pools.items()) if len(ps) >= nv)
    grids = [[next(choices) for _ in range(len(g) + 1)] for g in groups]
    assert all(r - 1 not in grid for grid in grids)
    weights = [lagrange(grid, target, r) for grid, target in zip(grids, (1, -1, -1))]
    total = calls = 0
    for index in product(*(range(len(g)) for g in grids)):
        labels = [0] * nv
        for group, grid, i in zip(groups, grids, index):
            for v, p in zip(group, pools[grid[i]]):
                labels[v] = p
        assert min(labels) > 0 and len(set(labels)) == nv
        answer = residue_count(labels, edges)
        normalized = answer * pow(prod(p - 1 for p in labels), -1, r) % r
        total += normalized * prod(w[i] for w, i in zip(weights, index))
        calls += 1
    expected = sum(all(not (bits[i] and bits[j]) for i, j in combinations(range(4), 2))
                   for bits in product((0, 1), repeat=4))
    recovered = ((-1)**6 * total) % r
    assert r > 2**4 and recovered == expected == 5 and calls == 300
    print("K4, 34 vertices, 36 rings, grid", calls, "modulus", r,
          "independent sets recovered", recovered)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable the checks.")
    all_small()
    signed_grid()
