"""Reproduce the lcm-restricted family in Corollary 14 and the star control.

Use the anchor projection identity: AX = AY fixes C_a X = C_a Y for
each cycle length a of A. Enumerate preimages of the C_15 projection
directly, without the row and column parameters of Lemma 11. Check every
combined quotient again by multiplying by the whole divisor.
"""
from collections import Counter
from itertools import product
from math import gcd, lcm, prod


def multiply(a, x):
    result = Counter()
    for d, n in a.items():
        for t, k in x.items():
            result[lcm(d, t)] += gcd(d, t) * n * k
    return +result


def mass(x):
    return sum(t * c for t, c in x.items())


def sum_hist(xs):
    ans = Counter()
    for x in xs:
        ans.update(x)
    return ans


def local(t):
    # The C_15 row at 15*t has multiplicity 30. Since t is prime > 5,
    # its preimages have lengths t, 3*t, 5*t and 15*t.
    for u in range(11):
        for v in range(7):
            for w in range(3):
                r = 30 - 3*u - 5*v - 15*w
                if r >= 0:
                    yield +Counter({t: r, 3*t: u, 5*t: v, 15*t: w})


def check(leaves, h):
    # The first h leaves attach to 3, all others to 5.
    a = {15: 1}
    for i, t in enumerate(leaves):
        a[t * (3 if i < h else 5)] = 1
    ref = {t: {5*t: 3, 3*t: 5} for t in leaves}
    base = sum_hist(ref.values())
    b = multiply(a, base)
    d = lcm(*a)
    assert all(d % k == 0 for k in b)
    assert multiply({15: 1}, base) == {15*t: 30 for t in leaves}

    # For each anchor separately, check that no row mixes two leaves.
    for anchor in a:
        seen = set()
        for t in leaves:
            rows = {lcm(anchor, t*k) for k in (1, 3, 5, 15)}
            assert rows.isdisjoint(seen)
            seen.update(rows)

    options = []
    for t in leaves:
        target = [multiply({anchor: 1}, ref[t]) for anchor in a]
        feasible = [x for x in local(t)
                    if [multiply({anchor: 1}, x) for anchor in a] == target]
        options.append(feasible)

    answers = set()
    for xs in product(*options):
        x = sum_hist(xs)
        assert multiply(a, x) == b
        answers.add(tuple(sorted(x.items())))
    assert len(answers) == prod(map(len, options))
    return mass(a) + mass(b), len(answers)


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    primes = [7, 11, 13, 17, 19, 23, 29]
    for m in range(2, len(primes) + 1):
        for h in range(1, m):
            size, count = check(primes[:m], h)
            assert count == 2**m
            print(f"leaves={m} split={h}/{m-h} states={size} quotients={count}")
    size, count = check([7, 11], 2)
    assert count == 144
    print(f"star centre=3 leaves=7,11 states={size} quotients={count}")


if __name__ == "__main__":
    main()
