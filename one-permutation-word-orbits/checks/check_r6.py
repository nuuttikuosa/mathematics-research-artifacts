"""Supplementary checks for Lemmas 3 and 4 and Theorem 9 (R6). Python 3.10+ and the standard library, no arguments.

For every odd partition up to 11 bits, use a representative wiring and try
every output flip on every word. Add a nonconsecutive labelling of a 15-cycle.
Check the odd-cycle argument, not the hardness reductions. Check the initial
matching interval and two finite arithmetic examples separately.
"""
from collections import Counter
from itertools import product
from math import factorial, isqrt

if not __debug__:
    raise SystemExit("Run without -O.")


def odd_parts(n, lower=1):
    if n == 0:
        yield ()
    for first in range(lower, n + 1, 2):
        for rest in odd_parts(n - first, first):
            yield (first,) + rest


def cycles(mapping, domain):
    seen = set()
    counts = Counter()
    for start in domain:
        if start in seen:
            continue
        x, length = start, 0
        while x not in seen:
            seen.add(x)
            length += 1
            x = mapping[x]
        assert x == start
        counts[length] += 1
    assert seen == set(domain)
    return counts


def parity(word):
    return word.bit_count() & 1


def check_wiring(parts, labels):
    n = sum(parts)
    assert sorted(labels) == list(range(n))
    successor = [None] * n
    offset = 0
    for length in parts:
        ring = labels[offset:offset + length]
        for x, y in zip(ring, ring[1:] + ring[:1]):
            successor[x] = y
        offset += length

    words = range(1 << n)
    even = [x for x in words if not parity(x)]
    W = [sum(1 << successor[i] for i in range(n) if (x >> i) & 1)
         for x in words]
    X = cycles(W, even)
    assert all(d % 2 for d in X)
    assert cycles(W, words) == Counter({d: 2 * a for d, a in X.items()})
    tested = 0
    for i0 in range(n):
        B = [x ^ (1 << i0) for x in W]
        u = v = 0
        pos = i0
        k = 0
        while True:
            u |= 1 << pos
            v |= (k % 2) << pos
            k += 1
            pos = successor[pos]
            if pos == i0:
                break
        assert W[u] == u and parity(u) == 1
        assert (v ^ W[v]) == (u ^ (1 << i0))
        image = set()
        for t, y in product((0, 1), even):
            z = y ^ (t * u)
            assert W[z] == (W[y] ^ (t * u))
            phi = v ^ z
            assert parity(phi) == (parity(v) ^ t)
            assert B[phi] == (v ^ W[y] ^ ((1 - t) * u))
            assert B[B[phi]] == (v ^ W[W[y]] ^ (t * u))
            image.add(phi)
            tested += 1
        assert len(image) == len(words)
        assert cycles(B, words) == Counter({2 * d: a for d, a in X.items()})

        # Construct the actual n-1 bit quotient circuit without using u or v.
        low = range(1 << (n - 1))
        quotient = []
        for bits in low:
            y = bits | (parity(bits) << (n - 1))
            output = B[B[y]]
            assert not parity(output)
            quotient.append(output & ((1 << (n - 1)) - 1))
        assert cycles(quotient, low) == X
    return tested


def matching():
    rows = [(223, 269, 239, 251), (227, 389, 233, 379),
            (257, 349, 271, 331), (283, 397, 313, 359),
            (281, 307, 211, 409), (293, 461, 337, 401)]
    primes = [x for row in rows for x in row] + [3, 11]
    assert len(set(primes)) == 26
    assert all(all(x % i for i in range(2, isqrt(x) + 1)) for x in primes)
    weights = [(a * b, c * d) for a, b, c, d in rows]
    assert [y - x for x, y in weights] == [2, 4, 8, 16, 32, 64]
    assert sum(x for x, _ in weights) == 571674
    assert sum(y for _, y in weights) == 571800
    total = sum(x + y for x, y in weights) + 33
    b0 = 571706
    sums = {sum(row) for row in product(*weights, (0, 33))}
    assert total == 1143507 and total - b0 == 571801
    interval = range(b0, total - b0 + 1)
    assert len(interval) == 96 and set(interval) <= sums
    print("Matching: 26 distinct primes. All 96 initial sums covered.")


def arithmetic():
    # The odd part alone must be inverted. Test in finite rings, not just over Z.
    tests = 0
    for vals in ((0, 1, 3, 9), (3, 4, 7, 9, 15, 21, 33, 48)):
        for q, h in product(range(1, 17), range(1, 6)):
            modulus = 1 << q
            jmax = (q - 1) // h
            direct = 1
            for y in vals:
                direct = direct * (1 + (y << h)) % modulus
            F = [1]
            total = 1
            for j in range(1, jmax + 1):
                fj = sum((-1)**(i-1) * (factorial(j-1) // factorial(j-i))
                         * sum(pow(y, i, modulus) for y in vals) * F[j-i]
                         for i in range(1, j + 1))
                F.append(fj % modulus)
                odd = factorial(j)
                nu = 0
                while odd % 2 == 0:
                    nu += 1
                    odd //= 2
                assert h * j >= nu
                total += (F[j] << (h * j - nu)) * pow(odd, -1, modulus)
            assert total % modulus == direct
            tests += 1
    keys = ["01", "10"]
    projected = [x[1] for x in keys]
    assert projected != sorted(projected) == ["0", "1"]
    print(f"Newton: {tests} finite modular comparisons. Projection order tested.")


if __name__ == "__main__":
    types = flips = tests = 0
    for n in range(1, 12):
        for parts in odd_parts(n):
            types += 1
            flips += n
            tests += check_wiring(parts, list(range(n)))
    assert (types, flips, tests) == (54, 443, 428570)
    print(f"Odd cycle types through 11 bits: {types} types, {flips} flips, {tests} cases.")
    # Multiplication by 7 permutes the labels modulo 15.
    extra = check_wiring((15,), [(7 * i + 2) % 15 for i in range(15)])
    assert extra == 491520
    print(f"15-cycle: 15 flips, {extra} cases. Total: {tests + extra}.")
    arithmetic()
    matching()
