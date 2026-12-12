"""Small explicit checks, Python 3.10+ standard library. Run without -O.

The oracle walks product permutations and enumerates ordinary quotient
partitions. The counter independently recovers marks and uses exact rational
row selection. It uses a sparse DP for testing, not the space-efficient backend.
"""
import json
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from math import comb, gcd, lcm, prod


def expand(x):
    a = []
    for t, m in x.items():
        for _ in range(m):
            i = len(a)
            a.extend(range(i + 1, i + t))
            a.append(i)
    return a


def hist(a):
    seen = set()
    b = Counter()
    for i in range(len(a)):
        if i not in seen:
            j = i
            k = 0
            while j not in seen:
                seen.add(j)
                k += 1
                j = a[j]
            assert j == i
            b[k] += 1
    return b


def direct(a, x):
    return [i*len(x) + j for i in a for j in x]


def partitions(n, top=None):
    if n == 0:
        yield ()
    else:
        for i in range(1, min(n, top or n)+1):
            for tail in partitions(n-i, i):
                yield (i,) + tail


def independent(rows):
    basis = {}
    selected = []
    for i, row in enumerate(rows):
        x = list(map(Fraction, row))
        for j in sorted(basis):
            if x[j]:
                x = [v-x[j]*w for v, w in zip(x, basis[j])]
        if any(x):
            j = next(j for j, v in enumerate(x) if v)
            basis[j] = [v/x[j] for v in x]
            selected.append(i)
    return selected


def projections(at, bt):
    a, b = hist(at), hist(bt)
    n, rem = divmod(len(bt), len(at))
    if rem:
        return None
    def mark(h, i):
        return sum(t*m for t, m in h.items() if not i % t)
    p = {}
    check = Counter()
    for v in a:
        pv = Counter()
        for r in range(v, n*v+1, v):
            m, err = divmod(v*mark(b, r), mark(a, r))
            x, mod = divmod(m-mark(pv, r), r)
            if err or mod or x < 0:
                return None
            if x:
                pv[r] = x
                check[r] += a[v]*x
        if sum(r*m for r, m in pv.items()) != n*v:
            return None
        p[v] = pv
    if check != b:
        return None
    anchors = [v for v in a if all(v == u or v % u for u in a)]
    for v in set(a)-set(anchors):
        u = next(t for t in anchors if v % t == 0)
        q = Counter()
        for r, m in p[u].items():
            q[lcm(v, r)] += gcd(v, r)*m
        if q != Counter({t: u*x for t, x in p[v].items()}):
            return None
    return n, {v:p[v] for v in anchors}


def sub(x, y):
    return tuple(i-j for i, j in zip(x, y))


def tokens(r):
    p = 2
    result = set()
    while p <= r:
        e = 1
        while r % p == 0:
            e *= p
            r //= p
            result.add(e)
        p += 1
    return result


def solve(at, bt, c, stats, extractor=None):
    data = projections(at, bt)
    if data is None:
        return 0
    n, p = data
    rows = [(a, r) for a in p for r in p[a]]
    heavy = [(a, r) for a, r in rows if p[a][r] > c]
    light = sorted(set(rows) - set(heavy))
    h = max(sum(v == a for v, _ in heavy) for a in p)
    target = (n,) + tuple(p[a][r]*(r//a) for a, r in heavy)
    T = [t for t in range(1, n+1)
         if all(gcd(a, t) <= p[a][lcm(a, t)] for a in p)]
    columns = {t: (t,) + tuple(t if lcm(a, t) == r else 0 for a, r in heavy) for t in T}
    light_cols = {(a, r): [t for t in T if lcm(a, t) == r] for a, r in light}
    if not all(light_cols.values()):
        return 0
    touched = {t for ts in light_cols.values() for t in ts}
    L = lcm(*range(1, c + 1))
    groups = {}
    for t in sorted(touched):
        groups.setdefault(t//gcd(t, L), []).append(t)
    options = []
    varying = []
    for u, ts in groups.items():
        eq = [(a, r) for (a, r), vs in light_cols.items() if vs[0] in ts]
        assert all(set(light_cols[k]) <= set(ts) for k in eq)
        choices = []
        for xs in product(*(range(1+min(c, n//t)) for t in ts)):
            z = dict(zip(ts, xs))
            if sum(t*z[t] for t in ts) <= n and all(
                    sum(gcd(a, t)*z[t] for t in light_cols[a, r]) == p[a][r] for a, r in eq):
                choices.append(z)
        if not choices:
            return 0
        if len({sum(t*x for t,x in z.items()) for z in choices}) > 1:
            varying.append(u)
        options.append(choices)
    free = sorted(set(T)-touched)
    options.extend([[{t:j} for j in range(1+n//t)] for t in free])
    coords = []
    delta = []
    baseline = [0]*len(target)
    for choices in options:
        values = []
        for z in choices:
            v = tuple(sum(x*columns[t][i] for t, x in z.items()) for i in range(len(target)))
            values.append(v)
            if len(values) > 1:
                delta.append({t:t*(x-choices[0][t]) for t,x in z.items()})
        baseline = [v+w for v,w in zip(baseline,values[0])]
        coords.append(values)
    M = [tuple(sum(x*columns[t][i]//t for t,x in z.items()) for z in delta)
         for i in range(len(target))]
    J = independent(M)
    rho = len(J)
    assert len(varying) <= rho
    d = max(0, h.bit_length()-1)
    tests = set()
    for a in p:
        powers = sorted({q for v,r in heavy if v == a for q in tokens(r) if a % q})
        for j in range(d+1):
            for S in combinations(powers, j):
                if all(gcd(x, y) == 1 for x, y in combinations(S, 2)):
                    tests.add(prod(S))
    moments = [tuple(sum(x for t, x in z.items() if t % q == 0) for z in delta) for q in tests]
    assert len(independent(moments)) == len(independent(M+moments)) == rho
    assert rho <= max(1, comb(max(len(tokens(a)) for a in p)+h-1+d, d))
    if h <= 3:
        # At fixed mass, low masses alone must determine the changes.
        fixed = [i for i in range(len(delta)) if M[0][i] == 0]
        low = [tuple(sum(x for t,x in delta[i].items() if gcd(t,L)==b) for i in fixed)
               for b in sorted({gcd(t,L) for t in T})]
        restricted = [tuple(row[i] for i in fixed) for row in M]
        assert len(independent(low+restricted)) == len(independent(low))
    stats["valid_local_models"] += 1
    stats["varying_models"] += bool(varying)
    stats["max_varying"] = max(stats["max_varying"], len(varying))
    stats["max_rank"] = max(stats["max_rank"], rho)
    stats["heavy_"+str(h)] += 1
    rhs = sub(target, baseline)
    if len(independent([row+(r,) for row,r in zip(M,rhs)])) != rho:
        return 0
    if extractor is not None:
        return extractor(coords,target,J)
    want = tuple(target[j] for j in J)
    dp = Counter({(0,)*rho:1})
    for values in coords:
        nd = Counter()
        for u,w in dp.items():
            for v in values:
                new = tuple(u[i]+v[j] for i,j in enumerate(J))
                if all(x<=y for x,y in zip(new,want)):
                    nd[new] += w
        dp = nd
    return dp[want]


def main():
    stats = Counter()
    # All positive targets from the explicit product, plus candidate negatives
    # obtained by moving a cycle while keeping the number of states fixed.
    for periods in [(2,), (2,3), (2,5), (3,4), (4,6), (2,3,5), (6,10,15), (2,4,9)]:
        at = expand(Counter(periods))
        for n in range(1,11):
            truth = Counter()
            for xs in partitions(n):
                bt = direct(at, expand(Counter(xs)))
                truth[tuple(sorted(hist(bt).items()))] += 1
            targets = set(truth)
            for b in truth:
                x = Counter(dict(b))
                r = max(x)
                if r > 1:
                    x[r] -= 1
                    x[1] += 1
                    x[r-1] += 1
                    targets.add(tuple(sorted((+x).items())))
            for b in sorted(targets):
                bt = expand(dict(b))
                for c in (0,1,2,3,4):
                    actual = solve(at,bt,c,stats)
                    assert actual == truth[b], (periods,n,b,c,actual,truth[b])
                    stats["checked"] += 1
                    stats["zero"] += not actual
    fixtures = []
    for periods, x, c, expected in [
            ((10,14,15,21),{1:42,5:1,6:1,7:1,35:1},3,4),
            ((14,21,30),{1:42,5:1,6:1,7:1,30:1,35:1},3,6),
            ((2,), {1:1,3:1,5:1,15:1},0,1)]:
        at = expand(Counter(periods))
        bt = direct(at, expand(x))
        info = Counter()
        actual = solve(at, bt, c, info)
        assert actual == expected
        fixtures.append(dict(N=len(at)+len(bt), count=actual, details=info))
    print(json.dumps({"partition_tests":stats, "fixtures":fixtures},indent=2,sort_keys=True))


if __name__ == "__main__":
    main()
