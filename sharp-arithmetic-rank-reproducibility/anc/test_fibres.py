"""Independent finite checks for the three-heavy fibre argument.

Run Python 3.10+ without -O. No third-party modules or production code.
The targets and projections come from explicit planted permutations.
Thus this checks the fibre argument, not recovery of canonical projections.
The oracle searches the original product AX directly on actual state tables.
"""
import json
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import gcd, lcm, prod


def expand(hist):
    states = []
    for t, m in hist.items():
        for _ in range(m):
            start = len(states)
            states.extend(range(start+1, start+t))
            states.append(start)
    return states


def product_hist(left, right):
    table = [u*len(right)+v for u in left for v in right]
    answer = Counter()
    for start in range(len(table)):
        if table[start] < 0:
            continue
        x = start
        t = 0
        while table[x] >= 0:
            table[x], x = -1, table[x]
            t += 1
        assert x == start
        answer[t] += 1
    return answer


def oracle(at, target, n):
    # Generate columns by walking product orbits. No canonical projections,
    # candidate test, light equations, signature classes or counting DP.
    columns = []
    for t in range(n, 0, -1):
        image = product_hist(at, expand({t: 1}))
        if all(image[r] <= target[r] for r in image):
            columns.append((t, image))
    own = {}
    found = []
    suffix = [set() for _ in range(len(columns)+1)]
    for i in reversed(range(len(columns))):
        suffix[i] = suffix[i+1] | set(columns[i][1])
    def search(i, residual):
        if not residual:
            found.append(tuple(sorted(own.items())))
            return
        if not suffix[i].issuperset(residual):
            return
        t, image = columns[i]
        limit = min(residual[r]//v for r, v in image.items())
        # If t is the last available contributor to some outstanding row,
        # its coefficient is forced. This uses only the original AX columns.
        forced = next((r for r in residual if r not in suffix[i+1]), None)
        if forced is None:
            choices = range(limit+1)
        else:
            z, mod = divmod(residual[forced], image[forced])
            choices = [] if mod or z > limit else [z]
        for z in choices:
            if z:
                own[t] = z
            search(i+1, residual if not z else
                   residual-Counter({r: z*v for r, v in image.items()}))
        own.pop(t, None)
    search(0, target)
    assert len(set(found)) == len(found)
    return found


def add(a, b):
    return tuple(x+y for x, y in zip(a, b, strict=True))


def subtract(a, b):
    return tuple(x-y for x, y in zip(a, b, strict=True))


def eliminate(columns):
    # Each pivot keeps its own expression in original columns. Reducing
    # a residual by this basis yields the only possible pivot completion.
    pivots = {}
    nonpivots = []
    for j, column in enumerate(columns):
        v = tuple(map(Fraction, column))
        w = tuple(Fraction(i == j) for i in range(len(columns)))
        for i, (row, coeff) in pivots.items():
            u = v[i]
            v = subtract(v, (u*x for x in row))
            w = subtract(w, (u*x for x in coeff))
        if not any(v):
            nonpivots.append(j)
        else:
            i = next(i for i, x in enumerate(v) if x)
            pivots[i] = tuple(x/v[i] for x in v), tuple(x/v[i] for x in w)
    return pivots, nonpivots


def check(name, anchors, seed, c):
    assert c >= 3 and all(a % b for a in anchors for b in anchors if a != b)
    at, xt = expand(dict.fromkeys(anchors, 1)), expand(seed)
    target = product_hist(at, xt)
    ps = {a: product_hist(expand({a: 1}), xt) for a in anchors}
    n = len(xt)
    expected = oracle(at, target, n)
    Q = lcm(*range(1, c+1))
    def low(t):
        return gcd(t, Q)
    def high(t):
        return t//low(t)
    heavy = {a: sorted(r for r, m in ps[a].items() if m > c) for a in anchors}
    assert max(map(len, heavy.values())) == 3
    c3 = max((sorted(p.values(), reverse=True)+[0]*4)[3] for p in ps.values())
    assert c3 <= c
    rows = [(a, r) for a in anchors for r in ps[a]]
    b = (n,) + tuple((r//a)*ps[a][r] for a, r in rows)
    T = [t for t in range(1, n+1)
         if all(gcd(a, t) <= ps[a][lcm(a, t)] for a in anchors)]
    free = [t for t in T if all(lcm(a, t) in heavy[a] for a in anchors)]
    groups = defaultdict(list)
    for t in T:
        if t not in free:
            groups[high(t)].append(t)
    cols = {t: (t,) + tuple(t*int(lcm(a, t) == r) for a, r in rows) for t in T}
    lows = sorted({low(t) for t in T})
    def describe(ts, option):
        value = tuple(sum(cols[t][i]*x for t, x in zip(ts, option))
                      for i in range(len(b)))
        small = tuple(sum(t*x for t, x in zip(ts, option) if low(t) == d)
                      for d in lows)
        return value, small
    fixed, varying, directions = [], [], [cols[t] for t in free]
    for H, ts in groups.items():
        relevant = [i for i, (a, r) in enumerate(rows, 1)
                    if ps[a][r] <= c and any(cols[t][i] for t in ts)]
        options = []
        for o in product(range(c+1), repeat=len(ts)):
            image, small = describe(ts, o)
            if image[0] <= n and all(image[i] == b[i] for i in relevant):
                options.append((image, small))
        assert options
        directions.extend(subtract(im, options[0][0]) for im, _ in options[1:])
        if len({im[0] for im, _ in options}) > 1:
            varying.append(options)
        else:
            fixed.append(options)
    rho = len(eliminate(directions)[0])
    assert len(varying) <= rho
    # The state is the aggregate low-type mass vector. The image is kept
    # for direct verification of every collision, in addition to its count.
    dp = {(0,)*len(lows): ((0,)*len(b), 1)}
    for options in fixed:
        nxt = {}
        for small, (image, ways) in dp.items():
            for im, lo in options:
                key, full = add(small, lo), add(image, im)
                previous, total = nxt.get(key, (full, 0))
                assert previous == full
                nxt[key] = full, total+ways
        dp = nxt
    classes = defaultdict(list)
    for t in free:
        classes[tuple(lcm(a, t) for a in anchors)].append(t)
    data = []
    unique_limit = []
    for ts in classes.values():
        d = gcd(*ts)
        assert d in ts and all(t % d == 0 for t in ts)
        ways = [1] + [0]*(n//d)
        for t in ts:
            step = t//d
            for v in range(step, len(ways)):
                ways[v] += ways[v-step]
        threshold = min([t//d for t in ts if t>d]+[len(ways)])
        assert all((count == 1) == (v < threshold) for v, count in enumerate(ways))
        unique_limit.append(threshold)
        data.append((cols[d], ways))
    pivots, missing = eliminate([col for col, _ in data])
    total, valid, all_unique = 0, 0, True
    for choice in product(*varying):
        rem = b
        for im, _ in choice:
            rem = subtract(rem, im)
        for image, mult in dp.values():
            rhs = subtract(rem, image)
            if min(rhs) < 0:
                continue
            for values in product(*(range(1+rhs[0]//data[j][0][0]) for j in missing)):
                residual, y = rhs, [Fraction(0)]*len(data)
                for j, v in zip(missing, values):
                    y[j] = Fraction(v)
                    residual = subtract(residual, (v*u for u in data[j][0]))
                for i, (row, coeff) in pivots.items():
                    scalar = residual[i]
                    residual = subtract(residual, (scalar*u for u in row))
                    y = add(y, (scalar*u for u in coeff))
                if any(residual) or any(t < 0 or t.denominator != 1 for t in y):
                    continue
                valid += 1
                all_unique &= mult == 1 and all(t < w for t, w in zip(y, unique_limit))
                total += mult*prod(info[1][int(t)] for info, t in zip(data, y))
    assert total == len(expected)
    assert (valid == 1 and all_unique) == (total == 1)
    return dict(name=name, A=anchors, X=seed, cap=c, c3=c3, N=len(at)*(1+n),
                heavy_counts={a:len(h) for a,h in heavy.items()}, rank=rho,
                fixed_choices=prod(map(len, fixed)), low_states=len(dp),
                varying_groups=len(varying), free_periods=len(free),
                free_classes=len(classes), compressed_nullity=len(missing),
                valid_aggregates=valid, weighted_count=total,
                direct_count=len(expected), unique=(total == 1))


if __name__ == "__main__":
    fixtures = [
        ("two varying groups", (14, 21, 30),
         {1:42, 5:1, 7:1, 35:1, 6:1, 30:1, 11:4}, 3),
        ("varying and fixed groups", (14, 21),
         {1:12, 6:1, 5:2, 15:2, 30:2}, 3),
        ("same low masses", (2, 385), {2:1, 22:1, 5:2, 7:2, 3:4}, 3),
        ("unique without free periods", (2, 385), {10:1, 1:2, 7:2, 11:2, 15:2}, 3),
        ("cap four", (14, 21), {1:12, 6:1, 5:2, 15:2, 30:2}, 4),
        ("no light groups", (2,), {1:7, 3:7, 5:7}, 6),
    ]
    print(json.dumps([check(*args) for args in fixtures], indent=2))
