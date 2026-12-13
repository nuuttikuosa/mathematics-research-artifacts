"""Finite checks for Corollary 10 and the opening polynomial.

Run with Python 3.12 without -O. No third-party packages are used.
The small cases maximize the one-sided movement by inspecting every subset.
The 71-position example computes powers directly and also groups them by primes.
"""
from collections import Counter
from itertools import combinations
from math import lcm, prod


def partitions(n, lo=1):
    if n == 0:
        yield ()
    for k in range(lo, n + 1):
        for rest in partitions(n - k, k):
            yield (k,) + rest


def rotation(lengths, a):
    p = []
    for length in lengths:
        start = len(p)
        p.extend(start + (i + a) % length for i in range(length))
    return p


def cycle_lengths(p):
    seen = set()
    for i in range(len(p)):
        if i not in seen:
            v, length = i, 0
            while v not in seen:
                seen.add(v)
                length += 1
                v = p[v]
            assert v == i
            yield length


def direct_movement(p):
    """Enumerate A, form g(A) from singletons, and count exits from A."""
    images = [0] * (1 << len(p))
    maximum = 0
    for A in range(1, len(images)):
        bit = A & -A
        images[A] = images[A ^ bit] | (1 << p[bit.bit_length() - 1])
        maximum = max(maximum, (images[A] & ~A).bit_count())
    return maximum


def small_orders():
    count = odd = even = 0
    for n in range(1, 13):
        for lengths in partitions(n):
            for a in range(lcm(*lengths)):
                p = rotation(lengths, a)
                pieces = tuple(cycle_lengths(p))
                val = direct_movement(p)
                assert val == sum(t // 2 for t in pieces)
                assert 2 * val == n - sum(t % 2 for t in pieces)
                if all(t % 2 for t in pieces):
                    assert 2 * val == n - len(pieces)
                    odd += 1
                else:
                    assert 2 * val > n - len(pieces)
                    even += 1
                count += 1
    print("cycle types through 12 positions, powers checked", count,
          "odd-cycle powers", odd, "even-cycle controls", even)


def one_ring():
    attainable = set()
    for a in range(15):
        p = rotation([15], a)
        val = direct_movement(p)
        assert 2 * val == 15 - len(list(cycle_lengths(p)))
        attainable.add(val)
    assert attainable == {0, 5, 6, 7}
    print("15-cycle, attainable movements", sorted(attainable))


def triangle():
    lengths = (15, 35, 21)
    n = sum(lengths)
    M = lcm(*lengths)
    G = Counter()
    for a in range(M):
        p = rotation(lengths, a)
        D = len(list(cycle_lengths(p)))
        f = sum(v == i for i, v in enumerate(p))
        if a == 15:
            assert (D, f, n - D, n - f) == (23, 15, 48, 56)
        G[D, f] += 1
    primes = (3, 5, 7)
    by_primes, unweighted = Counter(), Counter()
    for r in range(len(primes) + 1):
        for S in combinations(primes, r):
            D = sum(prod(v for v in S if length % v == 0) for length in lengths)
            f = sum(length for length in lengths if prod(S) % length == 0)
            by_primes[D, f] += prod(v - 1 for v in primes if v not in S)
            unweighted[f] += 1
    assert G == by_primes
    assert {f for _, f in G} == set(unweighted)
    assert sum(unweighted.values()) == 8 < sum(G.values()) == M
    avg, remainder = divmod(sum((1 << d) * v for (d, _), v in G.items()), M)
    assert not remainder
    cycles = {d for d, _ in G}
    movements = {(n - d) // 2 for d in cycles}
    for j in range(-1, n + 2):
        t = (n - j) // 2 if 0 <= j <= n and (n - j) % 2 == 0 else 1
        assert (j in cycles) == (t in movements)
    print("triangle, turns", M, "positions", n, "word orbits", avg)
    print("15 steps, cycles 23, fixed 15, Cayley 48, Hamming 56, movement 24")
    print("triangle, cycle targets tested", n + 3, "including invalid endpoints")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable the checks.")
    small_orders()
    one_ring()
    triangle()
