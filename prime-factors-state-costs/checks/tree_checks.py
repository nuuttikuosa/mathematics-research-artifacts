"""Independent finite checks for Section 9. Standard library only."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from math import gcd, isqrt, lcm, prod


def check_covers():
    # List all labelled graphs, allowing isolated vertices, and all covers.
    vertices = range(6)
    pairs = list(combinations(vertices, 2))
    universe = (1 << len(vertices)) - 1
    subsets = [[i for i in vertices if mask >> i & 1] for mask in range(universe + 1)]
    total = nonminimal = small = 0
    for code in range(1, 1 << len(pairs)):
        edges = [p for j, p in enumerate(pairs) if code >> j & 1]
        near = [0] * len(vertices)
        for i, j in edges:
            near[i] |= 1 << j
            near[j] |= 1 << i
        active = 0
        for mask in near:
            active |= mask
        covers = {c for c in range(universe + 1)
                  if not c & ~active and all(c & (1 << i | 1 << j) for i, j in edges)}
        minimal = {c for c in covers if all((c ^ (1 << i)) not in covers for i in subsets[c])}
        for c in covers:
            for d in minimal:
                keep = c
                for i in subsets[c]:
                    if near[i].bit_count() <= d.bit_count():
                        keep |= near[i]
                assert not d & ~keep
                total += 1
                nonminimal += c not in minimal
                small += c.bit_count() <= 2
    print("graphs", (1 << len(pairs)) - 1, "cover_pairs", total,
          "nonminimal_reference", nonminimal, "small_reference", small)


def image(anchors, cycles):
    out = Counter()
    for a in anchors:
        for t, m in cycles.items():
            out[lcm(a, t)] += m * gcd(a, t)
    return out


def count(anchors, target):
    # No tags or block structure are used by the solver. Each quotient
    # period divides a target period, so try every such divisor.
    rows = sorted(target)
    candidates = set()
    for r in rows:
        for t in range(1, isqrt(r) + 1):
            if r % t == 0:
                candidates.update((t, r // t))
    cols = []
    for t in sorted(candidates):
        col = image(anchors, {t: 1})
        if not (col - target):
            cols.append(tuple(col[r] for r in rows))
    cols.sort(key=lambda c: -sum(c))

    @lru_cache(None)
    def rec(j, demand):
        if not any(demand):
            return 1
        if j == len(cols):
            return 0
        if any(m and all(col[i] == 0 for col in cols[j:])
               for i, m in enumerate(demand)):
            return 0
        c = cols[j]
        cap = min(v // w for v, w in zip(demand, c) if w)
        return sum(rec(j + 1, tuple(v - k*w for v, w in zip(demand, c)))
                   for k in range(cap + 1))

    return rec(0, tuple(target[r] for r in rows))


def join(targets, tags):
    out = Counter()
    for target, tag in zip(targets, tags, strict=True):
        out.update(image((tag,), target))
    return out


def check_tags():
    tested = zero = 0
    for anchors, p, q in [((15, 21, 55), 3, 5), ((4, 9), 2, 3)]:
        two = image(anchors, {p*q: 1, 1: p*q})
        assert two == image(anchors, {q: p, p: q})
        one = image(anchors, {1: 1})
        bad = Counter({anchors[0]: 1})
        cases = [two, one, bad]
        assert [count(anchors, b) for b in cases] == [2, 1, 0]
        for n in (1, 2, 3):
            for indices in product(range(3), repeat=n):
                b = join([cases[i] for i in indices], (13, 17, 19)[:n])
                expected = prod([2, 1, 0][i] for i in indices)
                assert count(anchors, b) == expected
                tested += 1
                zero += expected == 0
        # A repeated tag allows mass to be exchanged between copies.
        assert count(anchors, join([two, two], (13, 13))) == 3
        assert count(anchors, join([two, two], (13, 17))) == 4
    print("tagged", tested, "including_zero", zero, "repeated_tag_controls", 2)


if __name__ == "__main__":
    assert __debug__
    check_tags()
    check_covers()
    print("PASS")
