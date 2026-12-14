"""Reproduce the diameter-three audit with the Python standard library.

The kernel check uses the actual product with the *sum* of cycles. Its
second matrix is built from the proposed parameterization independently.
We compare their row spaces exactly over Q, without floating-point ranks.
"""
from itertools import product
from math import gcd, lcm, prod


def divisors(primes):
    a = {1: 1}
    for r in primes:
        a = {**{t: -r * c for t, c in a.items()},
             **{t * r: c for t, c in a.items()}}
    return a


def linear_combination(a, b, x, y):
    c = {i: x * a.get(i, 0) + y * b.get(i, 0) for i in a.keys() | b.keys()}
    return {i: n for i, n in c.items() if n}


def rank(rows):
    basis = {}
    for row in rows:
        while row:
            i = min(row)
            if i not in basis:
                basis[i] = row
                break
            pivot = basis[i]
            row = linear_combination(row, pivot, pivot[i], -row[i])
            if row:
                g = gcd(*row.values())
                row = {k: v // g for k, v in row.items()}
    return len(basis)


def check_kernel(left, right, central, shared=()):
    p, q = 3, 5
    anchors = [p*t for t in [*left, *shared]] + [q*t for t in [*right, *shared]]
    anchors += [p*q] * central
    primes = [p, q, *left, *right, *shared]
    tests = 0
    for removed in divisors(primes):
        tag = 2 * removed ** 2   # outside prime plus arbitrary stripped set
        alpha = divisors([t for t in left if tag % t])
        beta = divisors([t for t in right if tag % t])
        gamma = divisors([t for t in shared if tag % t])
        L, R, S = max(alpha), max(beta), max(gamma)
        stripped = {c // gcd(c, tag) for c in anchors}
        for cutoff in sorted(divisors([t for t in primes if tag % t])):
            period = [u*v*w*c for u, v, w in product(alpha, beta, gamma)
                      for c in [1, p, q, p*q]]
            index = {t: i for i, t in enumerate(period)}
            zero, image = [], {}
            for i, t in enumerate(period):
                if gcd(t, tag) != 1 or t > cutoff:
                    zero.append({i: 1})
                    continue
                for c in anchors:
                    r = lcm(c, tag*t)
                    row = image.setdefault(r, {})
                    row[i] = row.get(i, 0) + gcd(c, tag*t)
            actual = zero + list(image.values())
            expected = zero.copy()

            def M(j):
                return {index[c*j]: c for c in [1, p, q, p*q]}

            def a(j):
                return {index[q*j]: 1, index[p*q*j]: p}

            def b(j):
                return {index[p*j]: 1, index[p*q*j]: q}

            if 1 in stripped:
                expected += [{i: 1} for i in range(len(period))]
            else:
                for u, v, w in product(alpha, beta, gamma):
                    if central or p in stripped or q in stripped:
                        expected.append(M(u*v*w))
                    else:
                        expected.append(linear_combination(
                            M(u*v*w), M(L*R*S), 1, -alpha[u]*beta[v]*gamma[w]))
                    expected.append(a(u*v*w) if p in stripped else
                                    linear_combination(a(u*v*w), a(L*v*S),
                                                       1, -alpha[u]*gamma[w]))
                    expected.append(b(u*v*w) if q in stripped else
                                    linear_combination(b(u*v*w), b(u*R*S),
                                                       1, -beta[v]*gamma[w]))
            ranks = rank(actual), rank(expected), rank(actual + expected)
            assert len(set(ranks)) == 1, (anchors, tag, cutoff, ranks)
            tests += 1
    return tests


def check_cells():
    p, q = 3, 5
    tests = 0
    for beta in range(-50, 51):
        if beta % q == 0:
            continue
        for sign, h in product([-1, 1], [1, 2]):
            D = 7 * abs(beta)
            alpha = sign*D
            for j in [None, *range(h+1)]:
                b0 = h * max(0, -beta)
                if j is not None:
                    b0 += (q-1-b0-beta*j) % q
                M = q*D + p*(q-1-(j is not None))
                for X, Y in product([0, 1], range(h+1)):
                    a = max(0, -alpha) + alpha*X
                    b = b0 + beta*Y
                    lifts = [(M-q*a-p*b+p*q*w, b-q*w, a-p*w, w)
                             for w in range(M//(p*q)+1)]
                    lifts = [x for x in lifts if min(x) >= 0]
                    assert len(lifts) == int(not (X == int(sign > 0) and Y == j))
                    tests += 1
    return tests


def check_gadgets():
    for first, second in product([0, 1], repeat=2):
        extensions = [(x, y) for x, y in product([0, 1], repeat=2)
                      if all(not ((z == 0 and first == bad) or
                                  (z == 1 and second == bad))
                             for bad, z in enumerate([x, y]))]
        assert len(extensions) == int(first != second)
    for literals in product([0, 1], repeat=3):
        forbidden = [(j, 1-literals[j]) for j in range(3)]
        forbidden += [(j, literals[i]) for j in range(3) for i in range(j)]
        possible = [j for j in range(3) if (j, 1) not in forbidden]
        assert possible == ([literals.index(1)] if any(literals) else [])
    return 12


if __name__ == "__main__":
    print("Gadget truth assignments", check_gadgets())
    print("Local active cells", check_cells())
    for central in [False, True]:
        print("Central edge", central, "tag/cutoff cases",
              sum(check_kernel([7, 11][:i], [13, 17][:j], central)
                  for i, j in product([1, 2], repeat=2)))
        print("Additional shared leaves, central edge", central, "tag/cutoff cases",
              sum(check_kernel([7][:i], [13][:j], central, [19, 23][:k])
                  for i, j, k in product([0, 1], [0, 1], [1, 2])))
