"""Theorem 7. Grouped coefficient extraction and exact-integer checks.
Python 3.12. Run without -O. A permutation is given here by its cycle lengths.
Runtime claims in the paper charge the full sum of these lengths as input size.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product
from math import gcd, lcm, prod
from random import Random


@lru_cache(None)
def factor(n):
    f = {}
    p = 2
    while p*p <= n:
        while n % p == 0:
            f[p] = f.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        f[n] = 1
    return f


def phi(p, j):
    return 1 if j == 0 else (p-1)*p**(j-1)


def profile(d, g):
    return (d-g, d if g < d else 0)


def cubert_up(x):
    y = 1
    while y**3 < x:
        y += 1
    return y


def marked_subsets(ps, budget, i=0, prefix=()):
    yield prefix
    for j in range(i, len(ps)):
        p = ps[j]
        if p > budget:
            break
        yield from marked_subsets(ps, budget-p, j+1, prefix+(p,))


def histogram(cycles, L, audit=None):
    """Count all (cycle loss, moved positions) pairs with loss <= L."""
    assert L >= 1
    R = cubert_up(2*L*(2*L+1).bit_length())
    assert R**3 > 2*L
    exps, lower = Counter(), Counter()
    pairs, local = [], defaultdict(list)
    for d in cycles:
        f = factor(d)
        exps |= Counter(f)
        if d > 2*L:
            lower |= Counter(f)
            continue
        large = [p for p in f if p > R]
        if len(large) == 1:
            local[large[0]].append(d)
        else:
            assert len(large) <= 2
            assert all(f[p] == 1 for p in large)
            pairs.append(d)  # includes rings without a large prime
    vertices = {p for d in pairs for p in factor(d) if p > R}
    possible = sorted(p for p in vertices if lower[p] == 0)
    small = sorted(p for p in exps if p <= R)
    big = sorted(set(exps)-set(small))
    if audit is not None:
        audit['two_large'] += bool(vertices)
        audit['forced_by_long'] += any(lower[p] for p in vertices)
        audit['higher_power_at_endpoint'] += any(exps[p] > 1 for p in vertices)
        audit['independent_large'] += bool(set(big)-vertices)
    ans = Counter()
    for marks in marked_subsets(possible, 4*L//R):
        for xs in product(*(range(lower[p], exps[p]+1) for p in small)):
            a0 = prod(p**x for p, x in zip(small, xs))
            w = prod(phi(p, exps[p]-x) for p, x in zip(small, xs))
            a1 = a0*prod(p for p in vertices if p not in marks)
            loss = moved = 0
            for d in pairs:
                h, m = profile(d, gcd(d, a1))
                loss += h
                moved += m
            if loss > L:
                continue
            dp = {(loss, moved): w}
            for p in big:
                if p in marks:
                    values = (0,)
                else:
                    values = range(max(lower[p], int(p in vertices)), exps[p]+1)
                block = Counter()
                for x in values:
                    loss = moved = 0
                    a = a0*p**x
                    for d in local[p]:
                        h, m = profile(d, gcd(d, a))
                        loss += h
                        moved += m
                    block[loss, moved] += phi(p, exps[p]-x)
                new = Counter()
                for (i,j), u in dp.items():
                    for (h,m), v in block.items():
                        if i+h <= L:
                            new[i+h,j+m] += u*v
                dp = new
            ans.update(dp)
    return ans


def full_by_orders(cycles):
    """Independent enumeration, no classification by small and large primes."""
    M = lcm(*cycles)
    a = {1: 1}
    for d in set(cycles):
        for p, e in factor(d).items():
            if any(t % p == 0 for t in a):
                continue
            E = e
            while M % (p**(E+1)) == 0:
                E += 1
            a = {t*p**j: val*phi(p,j) for t,val in a.items() for j in range(E+1)}
    assert sum(a.values()) == M
    counts = Counter()
    rows = []
    for t, multiplicity in a.items():
        h = sum(d-gcd(d,M//t) for d in cycles)
        m = sum(d for d in cycles if (M//t) % d)
        c = sum(p**e-1 for p,e in factor(t).items())
        assert c <= h <= m
        counts[h,m] += multiplicity
        rows.append((t,multiplicity,h,c))
    return counts, rows


def brute(cycles):
    # Apply successive powers pointwise, then count actual cycles by traversal.
    pi = []
    for d in cycles:
        start = len(pi)
        pi.extend(range(start+1, start+d))
        pi.append(start)
    a = list(range(len(pi)))
    res = Counter()
    while True:
        unseen = set(a)
        D = 0
        while unseen:
            x = next(iter(unseen))
            while x in unseen:
                unseen.remove(x)
                x = a[x]
            D += 1
        res[len(pi)-D,sum(i != j for i,j in enumerate(a))] += 1
        a = [pi[x] for x in a]
        if a == list(range(len(pi))):
            return res


def parts(n, start=1):
    if n == 0:
        yield ()
    for k in range(start, n+1):
        for rest in parts(n-k,k):
            yield (k,)+rest


def run():
    num = turns = caps = 0
    for n in range(1,21):
        for rings in parts(n):
            num += 1
            expected = brute(rings)
            turns += sum(expected.values())
            byorder, _ = full_by_orders(rings)
            assert expected == byorder
            for L in sorted({1, 2, max(1,n//3), max(1,n//2), n}):
                assert histogram(rings,L) == {k:v for k,v in expected.items() if k[0]<=L}
                caps += 1
    print("Explicit permutation traversal:",num,"cycle types,",turns,"powers,",caps,"budgets")
    rng = Random(829315)
    audit = Counter()
    # At L=10000, R=67, so 71 and 73 are paired. 71^2 also occurs.
    special = [
        ((71*73,71**2,71,73,3,1),10000),
        ((71*73,71**2,71*401,73),10000),
        ((71*73,71**2,73**2),10500),
        ((2*71*73,71,73,3),10000),
        ((71*73,71*73,71**2,71**2),10000),
        ((71*73,73*79,79*83,83*71),10000),
        ((71*73,71*401,71**2,73**2,73*89),10000),
        ((2,4,8,16,32,64,3,6,9,27,125,625),200),
        ((13,17,19,23,29,31,37,41,43,47,53,59,61,67),150),
        ((2,3,5,7,11,13,17,19,23,29,31,37,41,43,47),150)]
    labels = [71,73,79,83,89,97]
    for _ in range(160):
        rings = [rng.choice([1, 2, 3, 5, 6, 8, 15, 25])]
        for j in range(rng.randint(1,7)):
            p,q = rng.sample(labels,2)
            rings.append(rng.choice([p*q, p*q, p*p, p, 2*p*q, 3*p, p*401]))
        special.append((tuple(rings),rng.randint(8200,14000)))
    for rings,L in special:
        expected,_ = full_by_orders(rings)
        assert histogram(rings,L,audit) == {k:v for k,v in expected.items() if k[0]<=L}, (rings,L)
    print("Mixed and stress tests:",len(special),dict(audit))
    assert min(audit.values()) > 0
    compares = original_nonzero = new_nonzero = 0
    cases = [(1,), (2,3,5,7,11,13,17,19,23), (16,25,27,49,11,13),
             (6,10,14,22,26,34,38), (8,12,16,18,24,36), (77,91,143,169),
             (15,35,21), (31,31), (11*13,13*17,17*19,19*23), (128,243,625),
             (2,3,4,8,9,16,18,25,27,32,49,81,121,125)]
    for rings in cases:
        _, rows = full_by_orders(rings)
        n = sum(rings)
        total = sum(v<<(n-h) for t,v,h,c in rows)
        assert total%lcm(*rings) == 0
        for nume,den in [(1,2),(1,3),(3,4),(1,16),(1,33),(5,1000),(1,2**41),(1,2**200)]:
            b = ((den-1)//nume).bit_length()
            assert nume*2**(b-1) < den <= nume*2**b
            L = 24+2*b
            old = sum(v<<(n-h) for t,v,h,c in rows if c<=L)
            new = sum(v<<(n-h) for (h,_),v in histogram(rings,L).items())
            assert new == sum(v<<(n-h) for t,v,h,c in rows if h<=L)
            assert 0<=new<=old<=total and (total-new)*den <= nume*total
            compares += 1
            original_nonzero += old < total
            new_nonzero += new < total
        # The stationary inequality, checked without floating-point arithmetic.
        primes = {}
        for d in rings:
            for p,e in factor(d).items():
                primes[p] = max(p**e,primes.get(p,1))
        M = lcm(*rings)
        for q in primes.values():
            fail = sum(v<<(n-h) for t,v,h,c in rows if (M//t)%q)
            assert fail**2 << q <= (q*total)**2
    print("Relative errors:",compares,"checks. Nonzero tails (old, grouped):",
          original_nonzero,new_nonzero)
    print("All checks passed.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    run()
