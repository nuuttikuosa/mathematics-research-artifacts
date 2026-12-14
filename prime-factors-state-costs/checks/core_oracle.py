"""Independent histogram oracle and exact linear inverse for star forests and connected trees. Python >= 3.10."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import gcd, lcm, prod


def canon(v):
    return tuple(sorted((t, m) for t, m in v.items() if m))


def mult(A, v):
    out = Counter()
    for a in A:
        for t, m in v.items():
            out[lcm(a, t)] += gcd(a, t) * m
    return dict(canon(out))


def parts(n, top=None):
    if not n:
        yield ()
        return
    for t in range(1, min(n, top or n) + 1):
        for p in parts(n - t, t):
            yield (t,) + p


def one_centre():
    # Compare ALL possible products at each quotient mass. Generate intermediate
    # rows independently via their costs, measured in units of p states.
    for p, leaves in ((3, (5,)), (3, (5, 7)), (5, (3, 7, 11))):
        A = [p * q for q in leaves]
        allparts = distinct = 0
        for n in range(1, 33):
            raw, lifted = Counter(), Counter()
            for partition in parts(n):
                X = Counter(partition)
                raw[canon(mult(A, X))] += 1
                if any(t % p == 0 and t % (p*p) != 0 for t in X):
                    continue
                Z, ways = {}, 1
                for t, m in X.items():
                    if t % p:
                        Z[p*t] = m
                        ways *= 1 + m // p
                    else:
                        Z[t] = p*m
                lifted[canon(mult(leaves, Z))] += ways
            assert raw == lifted
            distinct += len(raw)
            allparts += sum(raw.values())
        print("star", A, "masses 1..32", allparts, "partitions,", distinct, "targets")


def subsets(a):
    for n in range(len(a) + 1):
        yield from map(frozenset, combinations(a, n))


def inverse(A, B, primes):
    """Solve A*X=B directly using only positivity, gcd/lcm columns and exact RREF."""
    assert B and min(B.values()) > 0
    candidates = set()
    for t in B:
        atoms = {p for p in primes if t % p == 0}
        assert prod(atoms) == t
        candidates.update(prod(s) for s in subsets(atoms))
    rows = {b: {-1: Fraction(m)} for b, m in B.items()}
    caps = {}
    for t in candidates:
        column = mult(A, {t: 1})
        cap = min(B.get(b, 0) // m for b, m in column.items())
        if cap:
            caps[t] = cap
            for b, m in column.items():
                rows[b][t] = Fraction(m)
    rows = list(rows.values())
    pivot, free = {}, []
    for t in sorted(caps, key=lambda a: (caps[a], a), reverse=True):
        choices = [row for row in rows if t in row]
        if not choices:
            free.append(t)
            continue
        row = min(choices, key=len)
        rows.remove(row)
        pivot[t] = {j: v/row[t] for j, v in row.items()}
        for other in rows:
            if t not in other:
                continue
            scale = other[t]
            for j, v in pivot[t].items():
                diff = other.get(j, 0) - scale*v
                if diff:
                    other[j] = diff
                else:
                    other.pop(j, None)
    assert not any(rows)
    solutions = set()
    trials = prod(1 + caps[t] for t in free)
    assert trials <= 500000, (free, trials)
    for values in product(*(range(1 + caps[t]) for t in free)):
        coeff = dict(zip(free, values))
        coeff[-1] = -1
        for t, row in reversed(pivot.items()):
            v = -sum(c * coeff[j] for j, c in row.items() if j != t)
            if v.denominator != 1 or not 0 <= v <= caps[t]:
                break
            coeff[t] = int(v)
        else:
            del coeff[-1]
            assert mult(A, coeff) == B
            solutions.add(canon(coeff))
    return solutions, (len(candidates), len(caps), len(free), trials)


def diameter(edges):
    adj = {}
    for a, b in edges:
        adj.setdefault(a, set()).add(b)
        adj.setdefault(b, set()).add(a)
    maximum = 0
    for root in adj:
        reach, front = {root}, {root}
        steps = 0
        while reach != adj.keys():
            front = {v for u in front for v in adj[u]} - reach
            if not front:
                return None
            reach |= front
            steps += 1
        maximum = max(maximum, steps)
    return maximum


def cases():
    # Three lines meet at the same point. Every pair test must ignore
    # the third line. The final extra line is parallel to line 0.
    roots = (3, 5, 7)
    leaves = ({11, 13}, {17, 19}, {23, 29})
    point = {11, 17}
    base = [(r, t) for r, group in zip(roots, leaves) for t in group]
    guard = [(31, 37), (31, 41)]
    star = [(31, r) for r in roots]
    path = [(31, 3), (3, 5), (5, 7)]
    double = [(31, 3), (3, 5), (3, 7)]
    universal = [(31, t) for group in leaves for t in group]
    shapes = [(None, [(31, 37)], 31*37),
              (4, guard + star, 31), (4, guard + double, 31),
              (4, guard[:1] + star, 31),
              (5, guard + path, 31), (2, guard + star + universal, 31)]
    conditions = [([], (0, 0, 0)), ([(0, 1)], (1, 0, 0)),
                  ([(0, 1, 2)], (0, 0, 0)), ([(0, 1), (0, 1, 2)], (0, 1, 0)),
                  ([(0, 1), (1, 2), (0, 2)], None)]
    for D, new, g in shapes:
        edges = base + new
        assert diameter(edges) == D
        A = [a*b for a, b in edges]
        primes = set().union(*map(set, edges))
        weights = {}
        for i, site in enumerate((point, point, point, {19})):
            j = i % 3
            boundary = (set(roots) - {roots[j]}) | leaves[j]
            for v in subsets(boundary):
                cell = v | (site - leaves[j])
                weights.setdefault(cell, {})[i] = prod(boundary - v)
        counts = []
        for conditions_here, initial in conditions:
            intervals = {s: (0, sum(w.values())) for s, w in weights.items()}
            for test in conditions_here:
                s = frozenset(point | (set(roots) - {roots[i] for i in test}))
                assert set(weights[s]) == set(test)
                w = list(weights[s].values())
                intervals[s] = min(w), (max(w) if len(test) == 2 else sum(w))

            def reference(values, scale):
                Y = {}
                for s, (lo, hi) in intervals.items():
                    entry = sum(w*values[i] for i, w in weights[s].items())
                    lo_slack, hi_slack = entry-scale*lo, scale*hi-entry
                    if len(s) % 2:
                        lo_slack, hi_slack = hi_slack, lo_slack
                    Y[g*prod(s)], Y[prod(s)] = lo_slack, g*hi_slack
                return dict(canon(Y))

            B = mult(A, reference([0]*4, 1))
            solutions, metrics = inverse(A, B, primes)
            expected = set()
            for bits in product(range(2), repeat=4):
                if all(sum(bits[i] for i in c) == 1 if len(c) == 2
                       else any(bits[i] for i in c) for c in conditions_here):
                    expected.add(canon(reference(bits, 1)))
            assert solutions == expected
            if D is not None:
                assert all(t % 37 and t % 41 for X in solutions for t, m in X)
            else:
                assert all(gcd(t, g) in (1, g) for X in solutions for t, m in X)
            support = None
            for scale, assignment in [(2, (0, 0, 0)), (3, initial)]:
                if assignment is None:
                    continue  # non-SAT odd inequality cycle is outside Corollary 5
                X = reference([1+b for b in (*assignment, 0)], scale)
                assert all(m > 0 for m in X.values())
                assert mult(A, X) == {b: scale*c for b, c in B.items()}
                assert support is None or support == set(X)
                support = set(X)
                assert all(t in X for Y in solutions for t, m in Y)
            counts.append(len(solutions))
        print("diameter", D, "edges", len(edges), "columns/retained/free/trials", metrics, "counts", counts)


def negative_control():
    # Omit BOTH guard leaves, keep the guard as the central hub. No tests.
    # Two lines, at empty leaf sets. Coordinates of ordinary periods 3 and 5
    # have enough slack for a signed change D(3)D(5) at all-one bits.
    A = [3*7, 3*11, 5*13, 5*17, 19*3, 19*5]
    Y = Counter()
    for boundary in ({5, 7, 11}, {3, 13, 17}):
        for cell in subsets(boundary):
            odd = len(cell) % 2
            Y[prod(cell)*(1 if odd else 19)] += prod(boundary-cell)*(19 if odd else 1)
    extra = Y.copy()
    extra.update({15: 1, 3: -5, 5: -3, 1: 15})
    assert min(extra.values()) >= 0 and 15 not in Y and 15 in extra
    assert mult(A, extra) == mult(A, Y)
    assert mult(A + [19*23], extra) != mult(A + [19*23], Y)
    print("negative control: omitting both guard leaves allows a new period 15")
    # Keep an ordinary forest guard, but violate the proper-subset restriction
    # by fixing a FULL second bundle at a line varying the first one.
    g = 19*23
    A = [7*11, 7*13, 17*3, 17*5, g]
    Y0 = {}
    W = {17, 11, 13}
    for fixed in subsets({3, 5}):
        for cell in subsets(W):
            odd = (len(cell)+len(fixed)) % 2
            Y0[prod(fixed)*prod(cell)*(g if odd else 1)] = prod(W-cell)*(1 if odd else g)
    solutions, metrics = inverse(A, mult(A, Y0), {3, 5, 7, 11, 13, 17, 19, 23})
    assert len(solutions) == 18
    print("negative control: full fixed bundle gives", len(solutions), "instead of 16", metrics)
    # Older exceptional input from Kuosa 2611.00886v2, section 3, p.9.
    for m in (2, 3):
        sols, _ = inverse([2, 3], {2: m, 6: 3*m}, {2, 3})
        assert bool(sols) == (m == 2)
        print("old exceptional input, scale", m, "quotient count", len(sols))


if __name__ == "__main__":
    one_centre()
    divisor = [15, 21]
    target = mult(divisor, {35: 1, 1: 35})
    solutions, metrics = inverse(divisor, target, {3, 5, 7})
    assert len(solutions) == 18
    print("mass 70, two intermediate histograms", len(solutions), "lifts", metrics)
    cases()
    negative_control()
