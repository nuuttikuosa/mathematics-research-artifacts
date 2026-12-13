"""Independent finite tests for the two approximation arguments. Python 3.12.

Run python -B verify_approx.py without -O. All comparisons use integers.
The order-grouped orbit calculation is compared to direct enumeration of
turns on all small cycle types, and separately to a full divisor sum.
"""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, lcm, prod


def partitions(n, lo=1):
    if n == 0:
        yield ()
    for j in range(lo, n + 1):
        for rest in partitions(n - j, j):
            yield (j,) + rest


def powers(m):
    p = 2
    while p * p <= m:
        if m % p == 0:
            q = 1
            while m % p == 0:
                q *= p
                m //= p
            yield p, q
        p += 1
    if m > 1:
        yield m, m


def choices(m):
    out = []
    for p, q in powers(m):
        options = [(1, 0, 1)]
        x = p
        while x <= q:
            options.append((x, x - 1, x - x // p))
            x *= p
        out.append(options)
    return out


def orders(m, budget):
    # Enumerate distinct prime powers, one per base, with pruning.
    options = choices(m)

    def visit(i, t, cost, phi):
        if i == len(options):
            yield t, cost, phi
            return
        for q, c, f in options[i]:
            if cost + c <= budget:
                yield from visit(i + 1, t * q, cost + c, phi * f)
    yield from visit(0, 1, 0, 1)


def stats(cycles, turn):
    return (sum(gcd(d, turn) for d in cycles),
            sum(d for d in cycles if turn % d == 0))


def grouped(cycles, budget):
    n, m = sum(cycles), lcm(*cycles)
    table = Counter()
    for t, cost, phi in orders(m, budget):
        D, fixed = stats(cycles, m // t)
        assert cost <= n - D <= n - fixed
        table[D, fixed] += phi
    return table


def numerator(table):
    return sum(c << d for (d, _), c in table.items())


def predicted(n):
    if n == 3:
        return Fraction(2, 3)
    primes = []
    for p in range(2, n + 1):
        if all(p % q for q in primes):
            if sum(primes) + p > n:
                break
            primes.append(p)
    if n - sum(primes) == 1:
        primes.pop()
    return prod(Fraction(p - 1, p) for p in primes)


def small():
    types = turns = 0
    for n in range(1, 26):
        best = Fraction(1)
        for cycles in partitions(n):
            m = lcm(*cycles)
            types += 1
            turns += m
            brute = Counter(stats(cycles, a) for a in range(m))
            assert brute == grouped(cycles, n)
            assert numerator(brute) % m == 0
            fpf = sum(c for (_, fixed), c in brute.items() if not fixed)
            if cycles[0] == 1:
                assert not fpf
            else:
                best = min(best, Fraction(fpf, m))
            # Compare the bivariate polynomial with the CRT product formula
            # at a positive point and on the fixed-point-free boundary.
            for x, y, b in [(1, 1, 2), (1, 0, 1)]:
                # z=x/b, u=y/b. Multiply through by b^(2n).
                direct = sum(c*x**D*y**f*b**(2*n-D-f)
                             for (D, f), c in brute.items())
                crt = 0
                for values in product(*choices(m)):
                    # q denotes the local order, so gcd(a,M)=M/product(q).
                    g = m // prod(q for q, _, _ in values)
                    mult = prod(v for _, _, v in values)
                    crt += mult * prod(x**gcd(g,d) * y**(d if g % d == 0 else 0)
                                        * b**(2*d-gcd(g,d)-(d if g % d == 0 else 0))
                                        for d in cycles)
                assert direct == crt
        if n > 1:
            assert best == predicted(n), (n, best, predicted(n))
    print("All cycle types, n=1..25:", types, "types and", turns, "turns")
    print("All joint coefficients, two CRT evaluations and exact density minima agree.")


def tails():
    tests = active = 0
    for cycles in [(2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31),
                   (8, 9, 25, 7, 11, 13, 17, 19),
                   (6, 10, 15, 21, 33, 55, 77, 91, 143, 221),
                   (1, 4, 8, 16, 25, 27, 35, 49, 121),
                   (15, 21, 35), (1,), (2, 2), (29,), (31, 31)]:
        n = sum(cycles)
        full = grouped(cycles, n)
        assert sum(full.values()) == lcm(*cycles)
        true = numerator(full)
        for b in (1, 2, 4, 8, 16, 24, 40):
            kept = grouped(cycles, 24 + 2*b)
            diff = true - numerator(kept)
            assert 0 <= (diff << b) <= true
            active += diff > 0
            tests += 1
    assert active > 0
    print("Order truncation:", tests, "bounds verified,", active, "positive tails.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    small()
    tails()
