"""Independent oracles for the grouped histogram in audit_orbits.py.

Run with Python 3.12 without -O. Uses only the standard library.
The candidate comes from audit_orbits.py. The oracles never call that file.
"""
from collections import Counter
from itertools import combinations
from math import isqrt, lcm, prod
from pathlib import Path
import runpy

candidate = runpy.run_path(str(Path(__file__).with_name("audit_orbits.py")))["histogram"]


def cycle_types(total, largest=None):
    if not total:
        yield ()
        return
    for d in range(min(total, largest or total), 0, -1):
        for rest in cycle_types(total - d, d):
            yield (d,) + rest


def direct_orbits(lengths):
    """Count components by walking the actual action on all binary words."""
    image = []
    for d in lengths:
        start = len(image)
        image.extend(1 << (start + (i + 1) % d) for i in range(d))
    seen = bytearray(1 << len(image))
    count = 0
    for word in range(len(seen)):
        if seen[word]:
            continue
        count += 1
        x = word
        while not seen[x]:
            seen[x] = 1
            x = sum(bit for i, bit in enumerate(image) if x & (1 << i))
        assert x == word
    return count


def numerator(ds, cap):
    return sum(c << (sum(ds) - loss) for (loss, _), c in candidate(ds,cap).items())


def check_words():
    types = words = orbits = 0
    for n in range(1, 13):
        for ds in cycle_types(n):
            expected = direct_orbits(ds)
            assert numerator(ds,n) == lcm(*ds)*expected, ds
            types += 1
            words += 1 << n
            orbits += expected
    print("Explicit action:", types, "cycle types,", words, "words,", orbits, "orbits")


def check_necklaces():
    # A shift on a prime number p of bits has two constant words.
    # All other words have orbit size p. There is no valuation sum in this oracle.
    tails = 0
    for p in (29, 31, 47, 59, 97, 101, 251):
        exact = 2 + ((1 << p)-2)//p
        for b in (1, 2, 8, 24, 45, 80, 120):
            L = min(p, 24 + 2*b)
            got = numerator((p,),L)
            assert 0 <= (p*exact-got) << b <= p*exact
            if got < p*exact:
                assert p*exact-got == 2*(p-1)
                tails += 1
    assert tails > 0
    print("Prime necklaces: 49 checks,", tails, "strict underestimates")


def check_boundaries():
    # On a single 2L-cycle only residue 0 and the half-turn have loss <=L.
    # On a (2L+1)-cycle only the identity qualifies.
    for L in range(1,101):
        assert candidate((2*L,),L) == {(0,0):1, (L,2*L):1}
        assert candidate((2*L+1,),L) == {(0,0):1}
    ds = (71**2, 71*73, 73**2)
    assert candidate(ds,10_000) == {(0,0):1,(4970,5041):70,(5256,5329):72}
    # The long ring forces 71 | a but not 71^2 | a.
    assert candidate(ds+(71*401,),10_000) == {(0,0):1,(4970,5041):70,(5256,5329):72}
    print("Freeze boundary: 200 checks. Square-power examples: 2 checks.")


def is_prime(k):
    return k >= 2 and all(k % i for i in range(2, isqrt(k)+1))


def check_paths():
    # n may far exceed L. Distinct primes lie in [2 sqrt(L)/3,7 sqrt(L)/10].
    # Each nonfixed ring costs > L/3 and <= L/2. Every singleton mark fits.
    # An admissible set touches at most two edges, hence has at most 4 vertices.
    # Independent reference: sum only subsets of size <=4 by direct edge losses.
    total = 0
    for s in (300, 450, 600, 750, 900, 1200, 1600):
        L = s*s
        ps = [i for i in range((2*s+2)//3, 7*s//10+1) if is_prime(i)]
        if len(ps)<3:
            continue
        assert (ps[0]-1)**3 >= 2*L*(2*L+1).bit_length()
        edges = list(zip(ps,ps[1:]))
        ds = tuple(p*q for p,q in edges)
        assert all(3*(p*q-q)>L and 2*p*q<=L for p,q in edges)
        ref = Counter()
        for k in range(min(4,len(ps))+1):
            for selected in combinations(ps,k):
                moving = [(p,q) for p,q in edges if p in selected or q in selected]
                if k == 1:
                    assert len(moving) <= 2
                if len(moving) > 2:
                    continue
                moved = sum(p*q for p,q in moving)
                h = moved - sum((1 if p in selected else p)*(1 if q in selected else q)
                                for p,q in moving)
                assert h <= L
                ref[h,moved] += prod(p-1 for p in selected)
        assert candidate(ds,L) == ref
        total += 1
        print("Path: L =", L, "vertices =", len(ps), "nonzero coefficients =",len(ref))
    assert total >= 3


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O.")
    check_words()
    check_necklaces()
    check_boundaries()
    check_paths()
    print("All checks passed.")
