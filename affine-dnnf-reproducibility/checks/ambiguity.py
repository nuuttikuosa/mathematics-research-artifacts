"""Finite checks for Appendix D, The cost of false-positive multiplicity.

The field test counts fibres on statistics. The smaller binary examples
enumerate actual triples, with a reduced number of outside symbols.
Injectivity permits counting before encoding. Neither test checks the
circuit size or establishes the asymptotic lower bound.
"""

from collections import Counter
from fractions import Fraction
from itertools import product


def check(condition, name):
    if not condition:
        raise ArithmeticError(name)


def power_below(x):
    """Largest power of two at most x, for x >= 1."""
    check(x >= 1, "dyadic input")
    return 1 << (int(x).bit_length() - 1)


def parameters():
    """Test both branches, including the boundary B*eps = 8."""
    caps = set(range(129))
    for k in (8, 12, 16, 32, 64):
        caps.update((1 << k) + j for j in (-1, 0, 1))
    small = large = 0
    for cap in sorted(caps):
        errors = {Fraction(j, 64) for j in range(64)}
        errors.add(1 - Fraction(1, 2**80))
        if cap > 8:
            errors.update(Fraction(j, 2 * cap) for j in (15, 16, 17))
        for eps in sorted(errors):
            delta = 1 - eps
            if cap * eps <= 8:
                small += 1
                q = 1  # Normalization for the inner-approximation branch.
                false_ratio = Fraction(0)
            else:
                large += 1
                b = power_below(cap)
                limit = min(b // 2, 1 + eps * b)
                q = power_below(limit)
                check(b <= cap < 2 * b and 2 <= q <= limit < 2 * q, "dyadic q")
                check(8 * q > 1 + cap * eps, "q lower bound")
                false_ratio = Fraction(q - 1, b)
            threshold = delta / (1 - false_ratio)
            p = Fraction(1, power_below(1 / threshold))
            check(p / 2 < threshold <= p <= 1, "smallest dyadic p")
            check(p <= 4 * delta and 1 - p + p * false_ratio <= eps, "strong error")
            # Compare the algebraic factors before implicit circuit constants.
            check(256 * delta * q**2 / p >= (1 + cap * eps)**2, "ratio scale")
    print(f"Dyadic parameter cases: {small} inner, {large} cylinder")


def multiply(x, y, modulus):
    """Binary polynomials with bit j encoding the coefficient of X^j."""
    q = 1 << (modulus.bit_length() - 1)
    result = 0
    while y:
        if y & 1:
            result ^= x
        x <<= 1
        if x >= q:
            x ^= modulus
        y >>= 1
    return result


def field_fibres(q, modulus, t):
    """Count c -> c + s*c^2 for all slacks s and all vector statistics c."""
    table = [[multiply(x, y, modulus) for y in range(q)] for x in range(q)]
    squares = [table[x][x] for x in range(q)]
    check(sorted(squares) == list(range(q)), "squaring permutation")
    for s in range(q):
        lookup = [x ^ table[s][squares[x]] for x in range(q)]
        if s:
            check(sorted(table[s]) == list(range(q)), "nonzero multiplier")
            inverse = table[s].index(1)
            check([x for x in range(q) if not lookup[x]] == [0, inverse], "kernel")
        counts = Counter(tuple(lookup[x] for x in c)
                         for c in product(range(q), repeat=t))
        multiplicity = 2**t if s else 1
        check(len(counts) * multiplicity == q**t, "image size")
        check(set(counts.values()) == {multiplicity}, "nonempty fibre sizes")
    print(f"GF({q})^{{{t}}}: {q**(t + 1)} pairs (s,c), false multiplicity {2**t}")


def binary_cylinders(t):
    """Exhaust GF(2) triples at every position with one outside symbol.

    One extra bit is free in the target and fixed to zero in the union.
    Its factor of two is accounted for in M. The outside symbol contributes
    to the total slack, but never to the position statistic.
    """
    positions = 2**t
    m = 3 * positions + 1
    cylinders = Counter()
    centres = set()
    for word in range(1 << m):
        if word.bit_count() % 2:
            continue
        centres.add(word)
        c = 0
        for i in range(positions):
            triple = (word >> (3 * i)) & 7
            if triple.bit_count() % 2:
                c ^= i
        # Coordinatewise squaring on a binary vector is the identity.
        exterior = word & ~(7 << (3 * c))
        cylinders[c, exterior] += 1
    check(set(cylinders.values()) == {4}, "centres per cylinder")
    check(len(cylinders) == 2**(m - 3), "distinct cylinders")

    hits = Counter()
    for i, exterior in cylinders:
        for triple in range(8):
            hits[exterior | (triple << (3 * i))] += 1
    check(all(hits[x] == 1 for x in centres), "unique true incidence")
    false = set(hits) - centres
    check({hits[x] for x in false} == {2**t}, "false incidence multiplicity")
    target = 2 * len(centres)
    check(len(centres) == 4 * len(cylinders) == target // 2, "true count")
    check(2**t * len(false) == len(centres), "false incidence count")
    print(f"Reduced triples t={t}: M={target}, N={len(cylinders)}, "
          f"L={len(centres)}, F={len(false)}, F_*={2**t * len(false)}")


def main():
    parameters()
    for q, modulus, t in ((2, 0b11, 4), (4, 0b111, 3), (8, 0b1011, 4)):
        field_fibres(q, modulus, t)
    for t in (1, 2):
        binary_cylinders(t)


if __name__ == "__main__":
    main()
