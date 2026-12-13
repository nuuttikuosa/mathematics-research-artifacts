"""Independent oracle for G_pi truncated at cycle loss <= L, and adversarial comparison with histogram()."""
import sys, math, random, itertools
from collections import Counter, defaultdict
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from audit_orbits import histogram, cubert_up

def factorize(n):
    f = {}; d = 2
    while d * d <= n:
        while n % d == 0: f[d] = f.get(d, 0) + 1; n //= d
        d += 1
    if n > 1: f[n] = f.get(n, 0) + 1
    return f

def phi_pp(p, k):            # phi(p^k)
    return 1 if k == 0 else p**k - p**(k-1)

def oracle_vectors(cycles):
    """Exact (loss, moved) histogram by summing over valuation vectors x_p in [0, e_p] (CRT weights)."""
    E = Counter()
    facs = [factorize(d) for d in cycles]
    for f in facs:
        for p, k in f.items(): E[p] = max(E[p], k)
    primes = sorted(E)
    H = Counter()
    for xs in itertools.product(*[range(E[p] + 1) for p in primes]):
        x = dict(zip(primes, xs))
        w = 1
        for p in primes: w *= phi_pp(p, E[p] - x[p])
        loss = moved = 0
        for d, f in zip(cycles, facs):
            g = 1
            for p, k in f.items(): g *= p ** min(k, x[p])
            loss += d - g; moved += d if g < d else 0
        H[(loss, moved)] += w
    return H

def oracle_brute(cycles):
    M = 1
    for d in cycles: M = M * d // math.gcd(M, d)
    H = Counter()
    for a in range(M):
        loss = moved = 0
        for d in cycles:
            g = math.gcd(a, d); loss += d - g; moved += d if g < d else 0
        H[(loss, moved)] += 1
    return H

def as_counter(h):
    if isinstance(h, dict): return Counter({k: v for k, v in h.items() if v})
    return Counter(dict(h))

def compare(cycles, L, tag, stats):
    ref = oracle_vectors(cycles)
    want = Counter({k: v for k, v in ref.items() if k[0] <= L})
    got = as_counter(histogram(cycles, L))
    ok = (got == want)
    stats[tag] = stats.get(tag, [0, 0]); stats[tag][0] += 1; stats[tag][1] += (not ok)
    if not ok:
        print("MISMATCH", tag, "L=", L, "cycles=", cycles)
        diff = {k: (got.get(k, 0), want.get(k, 0)) for k in set(got) | set(want) if got.get(k, 0) != want.get(k, 0)}
        print("  first differences (got, want):", list(diff.items())[:5])
    return ok

def primes_between(a, b):
    return [p for p in range(max(2, a), b + 1) if all(p % q for q in range(2, math.isqrt(p) + 1))]

if not __debug__: raise SystemExit('Run without -O')
random.seed(20261213)
stats = {}
# sanity: the vector oracle agrees with direct enumeration of all turns on small inputs
for _ in range(150):
    cyc = [random.choice([1, 2, 3, 4, 5, 6, 8, 9, 10, 12, 15, 18, 20, 21, 25, 27, 30]) for _ in range(random.randint(1, 5))]
    assert oracle_vectors(cyc) == oracle_brute(cyc), cyc
print("vector oracle == direct enumeration on 150 small inputs")

# the paper's example
for L in (4969, 4970, 5256, 10000, 10225, 10226, 20000):
    compare([71**2, 71*73, 73**2], L, "71^2,71*73,73^2", stats)

for L in (200, 300, 500, 1000, 2000):
    R = cubert_up(2*L*(2*L+1).bit_length())
    big = primes_between(R + 1, 2*L // (R + 1))
    pairs = [(p, q) for p, q in itertools.combinations(big, 2) if p*q <= 2*L]
    squares = [p*p for p in big if p*p <= 2*L]
    smallpp = [d for d in range(2, 2*L + 1) if len(factorize(d)) == 1 and max(factorize(d)) <= R]
    for trial in range(60):
        cyc = []
        cyc += [p*q for p, q in random.sample(pairs, min(len(pairs), random.randint(1, 4)))] if pairs else []
        cyc += random.sample(squares, min(len(squares), random.randint(0, 2))) if squares else []
        # large prime times small factor, and squares times small factor (if they fit)
        for p in random.sample(big, min(len(big), random.randint(0, 2))):
            s = random.choice([1, 2, 3, 4, 6])
            if p*s <= 2*L: cyc.append(p*s)
            if p*p*s <= 2*L and random.random() < 0.5: cyc.append(p*p*s)
        cyc += random.sample(smallpp, random.randint(0, 3))
        # boundary and long cycles, repeated lengths, fixed points
        r = random.random()
        if r < 0.25: cyc.append(2*L)
        elif r < 0.5: cyc.append(2*L + 1)
        elif r < 0.7 and pairs:
            p, q = random.choice(pairs); cyc.append(p * q * random.choice([3, 5, 7]))   # long cycle forcing a pair
        if random.random() < 0.4 and cyc: cyc.append(random.choice(cyc))
        if random.random() < 0.3: cyc += [1] * random.randint(1, 3)
        if not cyc: cyc = [1]
        nprimes = len(set().union(*[set(factorize(d)) for d in cyc if d > 1])) if any(d > 1 for d in cyc) else 0
        if nprimes > 14: continue
        for Lq in sorted({L, max(1, L // 2), max(1, L // 7)}):
            compare(cyc, Lq, f"L={L} family", stats)

# exponent differing between a short and a long cycle of the same prime; d = 2L and 2L + 1
for L in (8, 9, 12, 16, 18, 24, 27, 32):
    for extra in ([2*L], [2*L + 1], [2*L, 2*L + 1], [9, 27, 2*L + 1], [4, 8, 16, 3*(2*L + 1)], [25, 5, 2*L]):
        cyc = [d for d in extra if d >= 1] + [3, 9, 6, 1, 1]
        compare(cyc, L, "boundary/exponents", stats)
        assert oracle_vectors(cyc) == oracle_brute(cyc), (L,cyc)

total = sum(v[0] for v in stats.values()); bad = sum(v[1] for v in stats.values())
for k, (n, b) in stats.items(): print(f"{k}: {n} comparisons, {b} mismatches")
print(f"TOTAL: {total} comparisons, {bad} mismatches")

assert total == 955 and bad == 0, (total, bad)
assert stats['boundary/exponents'] == [48, 0]
print('Strict check: 48 boundary oracle comparisons passed.')
