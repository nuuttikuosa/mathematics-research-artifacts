"""Exact arithmetic checks on threshold rank and the extremal family.

Run python -B test_rank.py (standard library, Python >= 3.9).
The random checks are abstract subspaces of mass variations, not claims
that these are all realized by permutations.  The family uses genuine
permutation instances and reports their full expanded state counts.
"""
import json
from collections import Counter
from itertools import combinations, product
from math import comb, gcd, lcm, prod
from random import Random


def subsets(seq, limit):
    for r in range(min(limit, len(seq)) + 1):
        yield from combinations(seq, r)


def table(periods):
    a = []
    for t in periods:
        start = len(a)
        a.extend(range(start+1, start+t))
        a.append(start)
    return a


def explicit_product(a, x):
    aa, xx = table(a), table(x)
    b = [i*len(xx)+j for i in aa for j in xx]
    c, seen = Counter(), set()
    for i in range(len(b)):
        if i not in seen:
            j, t = i, 0
            while j not in seen:
                seen.add(j)
                t += 1
                j = b[j]
            assert j == i
            c[t] += 1
    return c


def family(k, s, cap):
    primes = [2, 3, 5, 7, 11, 13, 17, 19][:k]
    m = prod(primes)
    small = [prod(j) for j in subsets(primes, s)]
    masks = [prod(i) for i in combinations(primes, s)]
    anchors = [m//i for i in masks]
    x = small * (cap+1)
    n = sum(x)
    N = sum(anchors)*(1+n)
    rank = sum(comb(k, j) for j in range(s+1))
    assert len(small) == rank
    assert m <= N <= m*comb(k, s)*(1+(cap+1)*rank*primes[-1]**s)
    assert all(a == b or a % b for a in anchors for b in anchors)
    target = Counter()
    proj = {}
    for a in anchors:
        row = Counter()
        for t in x:
            row[lcm(a, t)] += gcd(a, t)
        assert len(row) == 2**s and min(row.values()) > cap
        proj[a] = row
        target.update(row)
    assert sum(t*v for t, v in target.items()) + sum(anchors) == N
    direct = N <= 150000
    if direct:
        assert explicit_product(anchors, x) == target
    # Every possible period divides an output of a fixed anchor, hence m.
    divisors = [prod(j) for j in subsets(primes, k)]
    T = [t for t in divisors if t <= n and all(
        gcd(a, t) <= proj[a][lcm(a, t)] for a in anchors)]
    assert set(small) <= set(T)
    # Divide each column by its nonzero weight t.  The monomials restricted
    # to the planted columns give an upper triangular zeta matrix with
    # diagonal 1.  They are row combinations at witnesses containing J.
    for i, d in enumerate(small):
        assert all(t % d for t in small[:i])
        a = next(a for a in anchors if gcd(a, d) == 1)
        assert all((t % d == 0) == (lcm(a, t) % d == 0) for t in T)
    # Independent GF(2) pivot computation on all normalized projection rows.
    # Over Q an upper bound is certified by checking exact inclusion-exclusion
    # for each normalized row on *all* retained columns, including extras.
    pivot = {}
    for a in anchors:
        for r in proj[a]:
            yes = r//a
            extra = [p for p in primes if r % p]
            expansion = [(yes*prod(j), (-1)**len(j)) for j in subsets(extra, s)]
            assert all(d in small for d, _ in expansion)
            rowbits = 0
            for i, t in enumerate(T):
                entry = int(lcm(a, t) == r)
                assert entry == sum(c for d, c in expansion if t % d == 0)
                rowbits |= entry << i
            while rowbits:
                j = rowbits.bit_length()-1
                if j not in pivot:
                    pivot[j] = rowbits
                    break
                rowbits ^= pivot[j]
    assert len(pivot) == rank
    return dict(k=k, s=s, cap=cap, N=N, h=2**s, rank=rank, retained=len(T),
                explicit_product_checked=direct)


def insert(basis, vector):
    """Fraction-free incremental elimination over Q."""
    for i, b in sorted(basis.items()):
        if vector[i]:
            vector = tuple(b[i]*u-vector[i]*v for u, v in zip(vector, b))
            scale = gcd(*vector)
            if scale > 1:
                vector = tuple(v//scale for v in vector)
    if not any(vector):
        return False
    basis[next(i for i, v in enumerate(vector) if v)] = vector
    return True


def tokens(t):
    result = set()
    for p in (2, 3, 5, 7, 11):
        power = 1
        while t % p == 0:
            t //= p
            power *= p
            result.add((p, power))
    assert t == 1
    return result


def set_pairs(selected, h, R):
    if not selected:
        return
    s = h.bit_length()-1
    assert len(selected) <= comb(R+h-1+s, s)
    # Implement the padding and extension used in the ordinary set-pairs proof.
    padded = [set(d) | {(-i-1, j) for j in range(s-len(d))}
              for i, (d, _) in enumerate(selected)]
    for i, (_, b) in enumerate(selected):
        new = set(b)
        missed = [j for j, a in enumerate(padded) if not b & a]
        assert i in missed and len(missed) <= h
        for j in missed:
            if i != j:
                new.add(min(padded[j]-padded[i]))
        assert len(new) <= R+h-1
        assert all(bool(a & new) == (j != i) for j, a in enumerate(padded))
    # Stress the skew extraction for every prime, including repeated powers.
    for p in {p for d, _ in selected for p, _ in d}:
        ordered = sorted((dict(d)[p], i) for i, (d, _) in enumerate(selected) if p in dict(d))
        kept = []
        initial = len(ordered)
        while ordered:
            _, i = ordered.pop(0)
            b = {token for token in selected[i][1] if token[0] != p}
            old = len(ordered)
            ordered = [(e, j) for e, j in ordered if selected[j][0] & b]
            assert old-len(ordered) <= h-1
            assert all(prev & selected[i][0] for prev in kept)
            kept.append(b)
        assert initial <= h*len(kept) and len(kept) <= comb(R+s-1, s-1)


def stress(rng, trial):
    universe = [prod(j) for j in product(
        (1, 2, 4, 8, 16), (1, 3, 9), (1, 5), (1, 7), (1, 11))]
    T = rng.sample(universe, rng.randint(2, 21))
    anchors = rng.sample(universe, rng.randint(1, 10))
    # y[t] is the vector of t-weighted multiplicity changes on the generators.
    dim = rng.randint(1, 12)
    y = {t: [0]*dim for t in T}
    for j in range(dim):
        t, u = rng.sample(T, 2)
        y[t][j] = rng.randint(1, 5)
        if trial % 3 or rng.randrange(2):
            y[u][j] = -y[t][j]
    def total(ts):
        return tuple(sum(v) for v in zip(*(y[t] for t in ts))) or (0,)*dim
    rows = {}
    ordinary, mono, selected = {}, {}, []
    zero = cancelled = 0
    for a in anchors:
        rows[a] = {}
        for r in {lcm(a, t) for t in T}:
            ts = [t for t in T if lcm(a, t) == r]
            v = total(ts)
            if any(v):
                rows[a][r] = v
                insert(ordinary, v)
            else:
                zero += 1
                cancelled += int(any(any(y[t]) for t in ts))
    h = max(map(len, rows.values()))
    if h == 0:
        assert not ordinary
        return 0, 0, zero, cancelled, 0
    for a, rr in rows.items():
        b = tokens(a)
        visible = sorted(set().union(*(tokens(r) for r in rr)) - b)
        local = {}
        for d in subsets(visible, h.bit_length()-1):
            if len(set(p for p, _ in d)) < len(d):
                continue
            power = prod(q for _, q in d)
            v = total(t for t in T if t % power == 0)
            assert v == tuple(sum(u[j] for r, u in rr.items() if r % power == 0)
                              for j in range(dim))
            insert(local, v)
            if insert(mono, v):
                selected.append((set(d), b))
        assert all(not insert(local, u) for u in rr.values())
    assert len(ordinary) == len(mono) == len(selected)
    for a in anchors:
        assert sum(not d & tokens(a) for d, _ in selected) <= len(rows[a])
    R = max(anchors).bit_length()-1
    set_pairs(selected, h, R)
    return h, len(selected), zero, cancelled, max((len(d) for d, _ in selected), default=0)


if __name__ == "__main__":
    families = [family(k, s, c) for k in range(2, 9)
                for s in range(1, min(k, 5)) for c in (0, 3)]
    seed = 12122026
    rng = Random(seed)
    checks = [stress(rng, i) for i in range(1000)]
    hh, rr, zz, cc, dd = zip(*checks)
    print(json.dumps(dict(families=families, explicit=sum(r["explicit_product_checked"] for r in families),
                          random=dict(seed=seed, trials=len(checks), max_h=max(hh), max_rank=max(rr),
                                      zero_rows=sum(zz), genuine_cancellations=sum(cc),
                                      selected_degree_histogram=dict(Counter(dd)))), indent=2))
