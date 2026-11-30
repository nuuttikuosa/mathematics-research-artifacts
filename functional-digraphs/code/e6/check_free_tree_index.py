"""Independent finite audit of the centroid-first free-tree oracle.

Python standard library only.  The tested oracle operates on integer counts
and ordinal tokens; it does not enumerate its rooted-tree alphabet.
The reference universe is built independently by leaf augmentation and
all-root AHU canonicalization, without a centroid decomposition.
"""
from collections import Counter
from functools import lru_cache
from math import comb
from pathlib import Path
import json
import time


def rooted_code(graph, vertex, parent=-1):
    return tuple(sorted(rooted_code(graph, w, vertex)
                        for w in graph[vertex] if w != parent))


def free_code(graph):
    return min(rooted_code(graph, v) for v in range(len(graph)))


@lru_cache(None)
def tree_size(code):
    return 1 + sum(map(tree_size, code))


@lru_cache(None)
def order_key(code):
    return tuple(sorted((tree_size(c), order_key(c)) for c in code))


@lru_cache(None)
def maximum_children(code):
    return max([len(code)] + [maximum_children(c) for c in code])


def add_code(graph, code):
    root = len(graph)
    graph.append(set())
    for child in code:
        v = add_code(graph, child)
        graph[root].add(v)
        graph[v].add(root)
    return root


def graph_from_unique(children):
    graph = []
    add_code(graph, tuple(children))
    return graph


def graph_from_pair(first, second):
    graph = []
    u = add_code(graph, first)
    v = add_code(graph, second)
    graph[u].add(v)
    graph[v].add(u)
    return graph


def centroids(graph):
    n = len(graph)
    result = []
    for v in range(n):
        sizes = [tree_size(rooted_code(graph, w, v)) for w in graph[v]]
        if max(sizes, default=0) <= n // 2:
            result.append(v)
    return result


def reference_centroid_key(graph):
    cc = centroids(graph)
    assert 1 <= len(cc) <= 2
    if len(cc) == 1:
        c = cc[0]
        branches = [rooted_code(graph, w, c) for w in graph[c]]
        return (0, tuple(sorted((tree_size(t), order_key(t))
                                for t in branches)))
    u, v = cc
    assert v in graph[u]
    first, second = rooted_code(graph, u, v), rooted_code(graph, v, u)
    assert tree_size(first) == tree_size(second)
    return (1, tuple(sorted((order_key(first), order_key(second)))))


def reference_trees(maximum):
    tables = {1: {(): [set()]}}
    for n in range(2, maximum + 1):
        layer = {}
        for graph in tables[n - 1].values():
            for v in range(n - 1):
                extended = [set(ns) for ns in graph] + [{v}]
                extended[v].add(n - 1)
                layer.setdefault(free_code(extended), extended)
        tables[n] = layer
    return tables


def coefficient(counts, h, lower, residual, capacity):
    """Coefficient product truncated in weight and number of letters."""
    if residual < 0 or capacity < 0:
        return 0
    capacity = min(capacity, residual)
    dp = {(0, 0): 1}
    start = 0
    for weight in range(1, min(h, residual) + 1):
        stop = start + counts[weight]
        letters = max(0, stop - max(start, lower))
        start = stop
        if not letters:
            continue
        nxt = {}
        for (used, length), value in dp.items():
            maximum = min((residual - used) // weight, capacity - length)
            for multiplicity in range(maximum + 1):
                factor = comb(letters + multiplicity - 1, multiplicity)
                key = (used + weight * multiplicity, length + multiplicity)
                nxt[key] = nxt.get(key, 0) + value * factor
        dp = nxt
    return sum(v for (w, _), v in dp.items() if w == residual)


class RootOracle:
    def __init__(self, maximum, child_cap):
        self.maximum, self.d = maximum, child_cap
        self.counts = [0] * (maximum + 1)
        for n in range(1, maximum + 1):
            self.counts[n] = coefficient(self.counts, n - 1, 0, n - 1,
                                         child_cap)
        self.starts = [0] * (maximum + 2)
        for n in range(1, maximum + 1):
            self.starts[n + 1] = self.starts[n] + self.counts[n]

    @lru_cache(None)
    def tail(self, h, residual, capacity, lower):
        return coefficient(self.counts, h, lower, residual, capacity)

    def ordinal(self, code):
        return self.starts[tree_size(code)] + self.rank(code)

    def token(self, ordinal, h):
        for weight in range(1, h + 1):
            if self.starts[weight] <= ordinal < self.starts[weight + 1]:
                return weight, ordinal - self.starts[weight]
        raise ValueError("Ordinal outside eligible prefix")

    def rank_multiset(self, children, total, capacity, h):
        ordinals = sorted(self.ordinal(c) for c in children)
        rank, lower, residual = 0, 0, total
        assert len(children) <= capacity
        for x in ordinals:
            rank += self.tail(h, residual, capacity, lower)
            rank -= self.tail(h, residual, capacity, x)
            weight, _ = self.token(x, h)
            residual, capacity, lower = residual - weight, capacity - 1, x
        assert residual == 0
        return rank

    def unrank_multiset(self, total, capacity, h, rank):
        residual, lower, selected = total, 0, []
        assert 0 <= rank < self.tail(h, total, capacity, lower)
        while residual:
            baseline = self.tail(h, residual, capacity, lower)
            lo, hi = lower, self.starts[h + 1]  # failing formal endpoint
            while hi - lo > 1:
                mid = (lo + hi) // 2
                skipped = baseline - self.tail(h, residual, capacity, mid)
                if skipped <= rank:
                    lo = mid
                else:
                    hi = mid
            x = lo
            rank -= baseline - self.tail(h, residual, capacity, x)
            weight, local = self.token(x, h)
            residual, capacity, lower = residual - weight, capacity - 1, x
            assert 0 <= rank < self.tail(h, residual, capacity, lower)
            selected.append((weight, local))
        assert rank == 0
        # Decode only selected tokens, not binary-search candidates.
        return tuple(self.unrank(w, r) for w, r in selected)

    @lru_cache(None)
    def rank(self, code):
        assert maximum_children(code) <= self.d
        n = tree_size(code)
        return self.rank_multiset(code, n - 1, self.d, n - 1)

    @lru_cache(None)
    def unrank(self, n, rank):
        assert 0 <= rank < self.counts[n]
        return tuple(sorted(self.unrank_multiset(n - 1, self.d, n - 1, rank)))


class FreeOracle:
    def __init__(self, maximum, degree_cap):
        self.maximum, self.delta = maximum, degree_cap
        self.root = RootOracle(maximum, max(0, degree_cap - 1))

    def unique_count(self, n):
        if n <= 0:
            return 0
        if self.delta == 0:
            return int(n == 1)
        return self.root.tail((n - 1) // 2, n - 1, self.delta, 0)

    def count(self, n):
        if n <= 0 or self.delta == 0:
            return int(n == 1)
        unique = self.unique_count(n)
        m = self.root.counts[n // 2] if n % 2 == 0 else 0
        return unique + m * (m + 1) // 2

    def rank(self, graph):
        n = len(graph)
        assert n > 0 and max(map(len, graph)) <= self.delta
        cc = centroids(graph)
        if len(cc) == 1:
            c = cc[0]
            return self.root.rank_multiset(
                [rooted_code(graph, w, c) for w in graph[c]],
                n - 1, self.delta, (n - 1) // 2)
        u, v = cc
        i, j = sorted((self.root.rank(rooted_code(graph, u, v)),
                       self.root.rank(rooted_code(graph, v, u))))
        m = self.root.counts[n // 2]
        return self.unique_count(n) + i * m - i * (i - 1) // 2 + j - i

    def unrank(self, n, rank):
        assert 0 <= rank < self.count(n)
        if n == 1:
            return [set()]
        unique = self.unique_count(n)
        if rank < unique:
            return graph_from_unique(self.root.unrank_multiset(
                n - 1, self.delta, (n - 1) // 2, rank))
        rank -= unique
        m = self.root.counts[n // 2]
        block = lambda i: i * m - i * (i - 1) // 2
        lo, hi = 0, m
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if block(mid) <= rank:
                lo = mid
            else:
                hi = mid
        i = lo
        j = i + rank - block(i)
        assert 0 <= i <= j < m
        return graph_from_pair(self.root.unrank(n // 2, i),
                               self.root.unrank(n // 2, j))


def run(maximum=10):
    started = time.perf_counter()
    reference = reference_trees(maximum)
    expected_counts = [1, 1, 1, 2, 3, 6, 11, 23, 47, 106]
    assert [len(reference[n]) for n in range(1, maximum + 1)] == expected_counts
    rooted_sets = {n: {rooted_code(g, v) for g in reference[n].values()
                      for v in range(n)} for n in range(1, maximum + 1)}
    checked = Counter()
    report = []
    for delta in range(maximum):
        oracle = FreeOracle(maximum, delta)
        assert oracle.count(0) == 0
        rows = []
        for n in range(1, maximum + 1):
            expected = sorted((g for g in reference[n].values()
                               if max(map(len, g)) <= delta),
                              key=reference_centroid_key)
            assert oracle.count(n) == len(expected), (delta, n)
            unique = sum(len(centroids(g)) == 1 for g in expected)
            assert oracle.unique_count(n) == unique
            rows.append({"n": n, "count": len(expected),
                         "unique_centroid": unique,
                         "two_centroids": len(expected) - unique})
            for rank, graph in enumerate(expected):
                assert oracle.rank(graph) == rank, (delta, n, rank)
                decoded = oracle.unrank(n, rank)
                assert free_code(decoded) == free_code(graph)
                assert max(map(len, decoded)) <= delta
                assert oracle.rank(decoded) == rank
                relabelled = [set(n - 1 - w for w in graph[n - 1 - v])
                              for v in range(n)]
                assert oracle.rank(relabelled) == rank
                checked["free_tree_rank_unrank_cases"] += 1
                cc = centroids(graph)
                if len(cc) == 1 and n > 1:
                    c = cc[0]
                    xs = sorted(oracle.root.ordinal(rooted_code(graph, w, c))
                                for w in graph[c])
                    h, residual, capacity, lower = (n - 1) // 2, n - 1, delta, 0
                    for x in xs:
                        for candidate in range(lower, x + 1):
                            weight, _ = oracle.root.token(candidate, h)
                            lhs = oracle.root.tail(h, residual, capacity, candidate)
                            lhs -= oracle.root.tail(h, residual, capacity, candidate + 1)
                            rhs = oracle.root.tail(h, residual - weight,
                                                   capacity - 1, candidate)
                            assert lhs == rhs
                            checked["tail_removal_identities"] += 1
                        weight, _ = oracle.root.token(x, h)
                        residual, capacity, lower = residual - weight, capacity - 1, x
            if delta >= 1:
                eligible_rooted = sorted((code for code in rooted_sets[n]
                                          if maximum_children(code) <= delta - 1),
                                         key=order_key)
                assert oracle.root.counts[n] == len(eligible_rooted)
                for rank, code in enumerate(eligible_rooted):
                    assert oracle.root.rank(code) == rank
                    assert oracle.root.unrank(n, rank) == code
                    checked["rooted_tree_rank_unrank_cases"] += 1
        report.append({"maximum_degree": delta, "sizes": rows})
    attachment_cases, attachment_counts = 0, 0
    for delta in range(2, 9):
        oracle = RootOracle(9, delta - 1)
        for n in range(1, 10):
            eligible = sorted((c for c in rooted_sets[n]
                               if len(c) <= delta - 2 and
                               all(maximum_children(t) <= delta - 1 for t in c)),
                              key=order_key)
            assert oracle.tail(n - 1, n - 1, delta - 2, 0) == len(eligible)
            attachment_counts += 1
            for rank, code in enumerate(eligible):
                assert oracle.rank_multiset(code, n - 1, delta - 2, n - 1) == rank
                decoded = oracle.unrank_multiset(n - 1, delta - 2, n - 1, rank)
                assert tuple(sorted(decoded)) == code
                attachment_cases += 1
    attachment_result = {
        "status": "PASS", "size_maximum": 9, "degree_caps": [2, 8],
        "root_cap": "Delta-2", "nonroot_child_cap": "Delta-1",
        "count_cases": attachment_counts, "rank_unrank_cases": attachment_cases}
    Path(__file__).with_name("attachment_root_cap_checks.json").write_text(
        json.dumps(attachment_result, indent=2) + "\n", encoding="utf-8")
    result = {"status": "PASS", "maximum_vertices": maximum,
              "degree_caps": [0, maximum - 1],
              "reference_method": "leaf augmentation plus minimum over all rooted AHU codes",
              "oracle_method": "centroid decomposition and ordinal coefficient DP",
              "unrestricted_counts": expected_counts,
              "checks": dict(checked), "degree_refinements": report,
              "attachment_root_cap_checks": attachment_result,
              "elapsed_seconds": round(time.perf_counter() - started, 3),
              "limitations": "Finite implementation audit; not a proof of complexity or correctness for arbitrary size."}
    destination = Path(__file__).with_name("free_tree_checks.json")
    destination.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({k: v for k, v in result.items() if k != "degree_refinements"}, indent=2))


if __name__ == "__main__":
    run()
