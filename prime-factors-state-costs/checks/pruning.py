"""Finite check of the labelled lower bound after imposing degree and pair caps.
Primes are represented by vertex identifiers. No product-size restriction."""
from collections import Counter
from itertools import product, combinations


def vertices_and_edges(k, b, e, D, J):
    # k-1 internal vertices, with b branches at every internal step.
    labels = [t for t in product(range(1, e + 1), repeat=k - 1)
              if sum(t) == e + k - 2]
    quota = min(D, b * J, b ** (k - 1) * len(labels))
    for root in range(b):
        kept = 0
        for first in range(b):
            start = kept
            for tail, t, i in product(product(range(b), repeat=k - 3),
                                      labels, range(b)):
                path = (root, first) + tail
                if kept == quota or kept - start == J:
                    break
                edge = {path[:j+1]: v for j, v in enumerate(t)}
                edge[(path, t, i)] = 1
                yield path, t, i, edge
                kept += 1
        assert kept == quota


def verify(k, b, e, D, J):
    rows = list(vertices_and_edges(k, b, e, D, J))
    degrees, pairs = Counter(), Counter()
    for path, t, i, edge in rows:
        degrees.update(edge.keys())
        pairs.update(frozenset(v) for v in combinations(edge, 2))
    assert max(degrees.values()) <= D and max(pairs.values()) <= J
    # Test the original witness, restricted to surviving vertices.
    visited = set()
    for path, t, i, own in rows:
        if (path, t) in visited:
            continue
        visited.add((path, t))
        W = {(path, t, v): 1 for v in range(b)}
        for j, a in enumerate(path):
            for v in range(b):
                if v != a:
                    W[path[:j] + (v,)] = 1
            if t[j] < e:
                W[path[:j+1]] = t[j] + 1
        W = {v: level for v, level in W.items() if v in degrees}
        assert len(W) <= k*b and max(W.values()) <= k*b
        for q, u, index, anchor in rows:
            hits = {v for v in anchor if 1 <= W.get(v, 0) <= anchor[v]}
            assert hits
            if (path, t) == (q, u):
                assert hits == {(q, u, index)}
    return len(rows)


if __name__ == "__main__":
    cases = set()
    for k, b in product((3, 4, 5), (2, 3)):
        for e, D, J in product(range(1, b+1), (1, b, b+1, 2*b+1, b**6),
                               (1, b, b+1, b**6)):
            cases.add((k, b, e, D, J))
    count = sum(verify(*p) for p in sorted(cases))
    print("joint caps: cases", len(cases), "surviving leaves", count, "PASS")
