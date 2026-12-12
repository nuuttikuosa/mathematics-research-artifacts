"""Exhaustive exact audit for several nested-threshold projections on the same labels.

Run python -B second_cells.py without -O. No third-party dependencies.
"""
import json
from itertools import product
from math import gcd


def insert(basis, column):
    """Fraction-free elimination. Undo insertion by clearing the returned pivot."""
    for i in range(len(column)):
        x = column[i]
        if not x:
            continue
        pivot = basis[i]
        if pivot is None:
            basis[i] = column
            return i
        a = pivot[i]
        g = gcd(a, x)
        a, b = a // g, x // g
        column = [a * c - b * p for c, p in zip(column, pivot)]
    return -1


def leq(a, b):
    return all(x <= y for x, y in zip(a, b))


def audit(shape):
    # A threshold vector w is missed by the coarsening identifying levels 0..w_i-1.
    # If w is witnessed then every componentwise larger vector is too.
    pts = list(product(*(range(n) for n in shape)))
    keys = list(product(*(range(1, n) for n in shape)))
    top_h = 2 ** (len(shape) + 1) - 1
    win = [0] * (top_h + 1)
    examined, families = 0, 0
    for mask in range(1, 1 << len(keys)):
        upper = [w for i, w in enumerate(keys) if mask >> i & 1]
        if any(leq(w, v) and v not in upper for w in upper for v in keys):
            continue
        families += 1
        corners = [w for w in upper if not any(w != v and leq(v, w) for v in upper)]
        lower = sorted({z for w in upper for z in product(*[(0, j) for j in w])
                        if 0 in z})
        labels = [[int(leq(w, x)) for w in lower + upper] for x in pts]
        low = [p[:len(lower)] for p in labels]
        images = [[1 << pts.index(tuple(max(z, j-1) for z, j in zip(x, w)))
                   for w in corners] for x in pts]
        B, C = [None] * len(labels[0]), [None] * len(lower)

        def rec(start, used, rankdiff):
            nonlocal examined
            for j in range(start, len(pts)):
                new = [a | b for a, b in zip(used, images[j])]
                cost = max(a.bit_count() for a in new)
                if cost > top_h:
                    continue
                i, l = insert(B, labels[j]), insert(C, low[j])
                d = rankdiff + (i >= 0) - (l >= 0)
                examined += 1
                win[cost] = max(win[cost], d)
                rec(j + 1, new, d)
                if i >= 0:
                    B[i] = None
                if l >= 0:
                    C[l] = None

        rec(0, [0] * len(corners), 0)
    for j in range(1, len(win)):
        win[j] = max(win[j], win[j-1])
    assert win[2**len(shape)-1] == 0
    return dict(shape=shape, families=families, admitted_pairs=examined, rank_by_cap=win)


if __name__ == "__main__":
    for shape in [(3, 3), (4, 3), (5, 3), (4, 4), (3, 3, 2)]:
        print(json.dumps(audit(shape)), flush=True)
