"""Appendix C. Enumerate the deterministic coset construction on small inputs.

The basis is chosen so that V and W are prefixes of dimensions k-ell and r.
Model sets are encoded as triples of inner words. This tests the coset
decomposition and its term count, not the size of the shared literal tables.
"""

from fractions import Fraction
from itertools import combinations, product


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def encode(x, k):
    bits = [(x >> j) & 1 for j in range(k)]
    bits.extend([a ^ b for a, b in combinations(bits, 2)])
    return sum(bit << j for j, bit in enumerate(bits))


def check(k):
    size = 1 << k
    words = range(size)
    table = [encode(x, k) for x in words]
    require(len(set(table)) == size, "injectivity")
    require(all(table[x ^ y] == table[x] ^ table[y] for x, y in product(words, repeat=2)),
            "inner linearity")
    require(all(a & b for a, b in combinations(table[1:], 2)), "intersecting supports")
    target = {(table[x], table[y], table[x ^ y]) for x, y in product(words, repeat=2)}
    m = len(target)
    require(m == size**2, "target cardinality")
    require(all(sum(bool(group) for group in w) >= 2 for w in target if any(w)),
            "a word lies in only one group")
    cases = terms = accepted = strong = 0
    for ell in range(k + 1):
        for r in range((k - ell) // 2 + 1):
            v, w = size >> ell, 1 << r
            direct = {(table[x], table[y], table[x ^ y ^ z])
                      for x, y, z in product(range(v), words, range(w))}
            # A coset is named by the bits above the low r coordinates.
            groups = [table[i:i + w] for i in range(0, size, w)]
            models = set()
            count = 0
            for b, d in product(range(v // w), range(size // w)):
                cube = set(product(groups[b], groups[d], groups[b ^ d]))
                require(models.isdisjoint(cube), "overlapping OR alternatives")
                models.update(cube)
                count += 1
            require(models == direct, "coset representation")
            l, a = len(target & models), len(models)
            p, theta = Fraction(l, m), Fraction(l, a)
            require(p == Fraction(1, 1 << ell) and theta == Fraction(1, w), "overlap")
            require(count == m * p * theta**2 and count >= size, "term count")
            error = Fraction(len(target ^ models), m)
            require(error == 1 + p * (w - 2) and (error < 1) == (r == 0), "error")
            cases += 1
            terms += count
            accepted += a
            strong += error < 1
    print(f"k={k}: |C|={m}, (ell,r) choices={cases}, error below one={strong}, "
          f"terms={terms}, accepted triples={accepted}")


if __name__ == "__main__":
    for length in range(3, 7):
        check(length)
