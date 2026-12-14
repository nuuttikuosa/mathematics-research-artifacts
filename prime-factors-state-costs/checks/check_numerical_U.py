"""Check numerical minimal hits in Section 6.4, Python standard library.

Run from checks/ with python -B check_numerical_U.py. No floating point.
Independently recover the free coordinates by multiplying signed
inverse-basis histograms. Enumerate retaining sets on the small cases.
"""
from functools import lru_cache
from itertools import combinations
from math import gcd, prod

from compile_blocks import split_basis

assert __debug__, "Keep assertions enabled"


@lru_cache(None)
def prime_bases(n):
    return tuple(p for p in range(2, n+1)
                 if n % p == 0 and all(p % q for q in range(2, p)))


def parts(s):
    # Repeated division here avoids using the producer's prime-power routine.
    for p in prime_bases(s):
        r = s
        while r % p == 0:
            r //= p
        yield p, r


@lru_cache(None)
def inverse(s):
    # Construct the unit vector z_s by descending triangular substitution.
    x = {}
    for d in range(s, 0, -1):
        v = int(d == s) - sum((j // d)*m for j, m in x.items() if j % d == 0)
        if v:
            x[d] = v
    return tuple(x.items())


def invisible(anchors, s):
    image = {}
    for a in anchors:
        for d, m in inverse(s):
            g = gcd(a, d)
            t = a * d // g
            image[t] = image.get(t, 0) + m * g
    return not any(image.values())


def retain(s, U):
    return prod(s // r for p, r in parts(s) if p in U)


def subsets(items):
    for k in range(len(items)+1):
        for x in combinations(items, k):
            yield set(x)


def main():
    anchors = (1, 2, 3, 4, 6, 8, 9, 10, 12, 15, 18, 30)
    families = [a for k in range(1, 4) for a in combinations(anchors, k)]
    families += [(2, 2, 9), (4, 8, 9, 25), (75, 12, 20, 45),
                 (3*25*49, 9, 9*5*7), (2*3*5*7*11*13*17*19,)]
    cases = free_tests = set_tests = 0
    for A in families:
        max_b = 60
        oracle = {s for s in range(1, max_b+1) if invisible(A, s)}
        free_tests += max_b
        for b in (1, 2, 6, 12, 30, 45, 60):
            free = {s for s in oracle if s <= b}
            U, marked = split_basis(A, b)
            assert marked == free, (A, b, free, marked)
            # If deleting p alone ever loses freedom then every retaining
            # set must contain p. Check this alternate description as well.
            required = {p for s in free for p, r in parts(s) if r not in free}
            assert U == required, (A, b, U, required)
            # Only primes in the anchors need be considered.
            bases = sorted({p for a in A for p in prime_bases_bounded(a, b)})
            for V in subsets(bases):
                ok = all((retain(s, V) in free) == (s in free)
                         for s in range(1, b+1))
                assert ok == (U <= V), (A, b, U, V)
                set_tests += 1
            if all(len(prime_bases_bounded(a, b)) <= 1 for a in A) and free:
                assert prod(bases) <= b
            cases += 1
    assert split_basis((2,), 4)[1] == {2}
    example = split_basis((3*25*49, 9, 9*5*7), 45)[1]
    assert 45 in example and 9 not in example
    assert split_basis((4, 8, 9, 25), 30)[0] == {2, 3, 5}
    print("families", len(families), "cutoff_cases", cases)
    print("signed_basis_products", free_tests, "retaining_set_tests", set_tests)
    print("PASS")


@lru_cache(None)
def prime_bases_bounded(n, b):
    return tuple(p for p in range(2, b+1)
                 if n % p == 0 and all(p % q for q in range(2, p)))


if __name__ == "__main__":
    main()
