"""Relative-error guarantee of the truncation, a direct form of the prime-power estimate, and a diagnostic
counting only the large pair endpoints for a loss threshold L."""
import sys, math, random, itertools
from fractions import Fraction
from collections import Counter
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from adversarial import oracle_vectors, factorize, primes_between
from audit_orbits import cubert_up

random.seed(7)
worst = {}; checks = 0; q_count = 0; odd_count = 0
for trial in range(250):
    k = random.randint(1, 6)
    cyc = [random.choice([1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 14, 15, 16, 18, 20, 21, 25, 27, 30, 35, 49, 64])
           for _ in range(k)]
    if random.random() < 0.3: cyc += [cyc[0]] * random.randint(1, 3)
    H = oracle_vectors(cyc)
    S = sum(Fraction(w, 2**h) for (h, m), w in H.items())          # S = M C / 2^n
    for b in range(1, 9):
        L0 = 24 + 2*b
        St = sum(Fraction(w, 2**h) for (h, m), w in H.items() if h <= L0)
        rel = (S - St) / S
        assert 0 <= rel <= Fraction(1, 2**b), (cyc, b)
        worst[b] = max(worst.get(b, 0), rel); checks += 1
    # direct prime-power estimate: mu{q does not divide a} <= (q-1) 2^{-q/2} for each maximal prime power q
    M = 1
    for d in cyc: M = M * d // math.gcd(M, d)
    E = Counter()
    for d in cyc:
        for p, e in factorize(d).items(): E[p] = max(E[p], e)
    for p, e in E.items():
        q = p**e
        num = sum(Fraction(1, 2**(sum(d - math.gcd(a, d) for d in cyc))) for a in range(M) if a % q)
        den = sum(Fraction(1, 2**(sum(d - math.gcd(a, d) for d in cyc))) for a in range(M))
        q_count += 1
        odd_count += q % 2
        assert num**2 * (1 << q) <= den**2 * (q-1)**2, (cyc, q)
print(f"relative error <= 2^-b in all {checks} checks; worst observed by b:",
      {b: f"{float(v):.1e}" for b, v in worst.items()})
print("direct estimate mu{q does not divide a} <= (q-1) 2^(-q/2) held for every maximal prime power in 250 inputs")

# Illustrative family using all eligible pairs. Only large endpoints are counted.
for L in (1000, 4000, 16000):
    R = cubert_up(2*L*(2*L+1).bit_length())
    big = primes_between(R + 1, 2*L // (R + 1))
    pairs = [(p, q) for p, q in itertools.combinations(big, 2) if p*q <= 2*L]
    total = sum(p*q for p, q in pairs)
    endpoints = sorted({x for e in pairs for x in e})
    logr = sum(math.log(p) for p in endpoints)
    print(f"L={L}: R={R}, pair cycles={len(pairs)}, their total length={total} (= {total/L:.0f} L), "
          f"pair primes={len(endpoints)}, log of their product={logr:.0f} vs F(L)={(L/math.log(2+L)**2)**(1/3):.1f}")

assert checks == 2000
print("Exact prime-power comparisons:",q_count,"including odd:",odd_count)
