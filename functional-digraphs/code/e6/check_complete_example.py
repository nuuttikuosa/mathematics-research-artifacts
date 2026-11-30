"""Independent exhaustive audit of the complete E6 graph example.

This deliberately enumerates small labelled universes. It checks the example,
not the complexity of the production indexing theorem. No project code is
imported. The complete order is (canonical kernel matrix, canonical slot vector).
"""
from collections import Counter, defaultdict
from itertools import combinations, permutations, product
from pathlib import Path
from math import comb
from functools import lru_cache
import hashlib
import json

ROOT = Path(__file__).resolve().parent


def adjacency(n, edges):
    out = [set() for _ in range(n)]
    for u, v in edges:
        out[u].add(v)
    return out


def weak_connected(out):
    if not out:
        return False
    seen, pending = {0}, [0]
    while pending:
        u = pending.pop()
        neighbours = out[u] | {v for v, row in enumerate(out) if u in row}
        for v in neighbours - seen:
            seen.add(v)
            pending.append(v)
    return len(seen) == len(out)


def graph_key(out):
    n = len(out)
    return min(tuple(int(v in out[u]) for u in p for v in p)
               for p in permutations(range(n)))


def excess_one_labelled(n):
    # Exactly one vertex has outdegree two, all others have degree zero or one.
    for branch in range(n):
        others = [i for i in range(n) if i != branch]
        for pair in combinations(range(n), 2):
            for choices in product(range(-1, n), repeat=n-1):
                out = [set() for _ in range(n)]
                out[branch].update(pair)
                for v, head in zip(others, choices):
                    if head >= 0:
                        out[v].add(head)
                if weak_connected(out):
                    yield out


def tree_code(root, incoming, core):
    children = sorted(tree_code(u, incoming, core)
                      for u in incoming[root] if u not in core)
    return (1 + sum(t[0] for t in children),) + sum(children, ())


def sequence_key(trees):
    trees = tuple(trees)
    return sum(t[0] for t in trees), trees


def decompose(out):
    n = len(out)
    incoming = [{u for u in range(n) if v in out[u]} for v in range(n)]
    core = {u for u in range(n) if len(out[u]) >= 2}
    pending = list(core)
    while pending:
        u = pending.pop()
        for v in out[u] - core:
            core.add(v)
            pending.append(v)
    keep = sorted(v for v in core
                  if (len(incoming[v] & core), len(out[v])) != (1, 1))
    assert keep
    paths = []
    for u in keep:
        for v in out[u]:
            internal = []
            while v not in keep:
                internal.append(v)
                assert len(out[v]) == 1
                v = next(iter(out[v]))
            paths.append((u, v, sequence_key(tree_code(x, incoming, core)
                                             for x in internal)))
    candidates = []
    for order in permutations(keep):
        matrix = tuple(sum(u == a and v == b for u, v, _ in paths)
                       for a in order for b in order)
        vertex_letters = tuple(tree_code(v, incoming, core) for v in order)
        arc_letters = tuple(word for a in order for b in order
                            for word in sorted(word for u, v, word in paths
                                               if (u, v) == (a, b)))
        # The last slot is the unique empty background, included explicitly.
        candidates.append(((len(keep), matrix),
                           (vertex_letters, arc_letters, (0, ()))))
    best_kernel = min(x[0] for x in candidates)
    best_vector = min(vector for kernel, vector in candidates if kernel == best_kernel)
    return best_kernel, best_vector


def expand(kernel, vector):
    v, matrix = kernel
    trees, words, background = vector
    assert background == (0, ())
    out = [set() for _ in range(v)]

    def attach(code, root):
        assert len(code) == code[0]
        p = 1
        while p < len(code):
            child = len(out)
            out.append({root})
            size = code[p]
            attach(code[p:p+size], child)
            p += size
        assert p == len(code)

    for root, code in enumerate(trees):
        attach(code, root)
    word_iter = iter(words)
    for a in range(v):
        for b in range(v):
            for _ in range(matrix[a*v+b]):
                weight, word = next(word_iter)
                assert weight == sum(t[0] for t in word)
                last = a
                for tree in word:
                    root = len(out)
                    out.append(set())
                    attach(tree, root)
                    out[last].add(root)
                    last = root
                assert b not in out[last], 'duplicate empty parallel path'
                out[last].add(b)
    assert next(word_iter, None) is None
    return out


def interval_dp_counts(grade_counts, blocks, slot_intervals, forbid_zero=False, N=4):
    """The increasing-letter DP, using segment cardinalities, not letter lists.

    blocks gives each slot's ordered equality-block number. Its order is the
    order of letter values, so (1,0) represents first vertex > second vertex.
    """
    p = 1 + max(blocks)
    q = sum(grade_counts)
    intervals = []
    multiplicities = []
    for block in range(p):
        slots = [i for i, b in enumerate(blocks) if b == block]
        lo = max(slot_intervals[i][0] for i in slots)
        hi = min(slot_intervals[i][1] for i in slots)
        if forbid_zero and block == 0:
            lo = max(lo, grade_counts[0])
        if lo >= hi:
            return [0] * (N+1)
        intervals.append((lo, hi))
        multiplicities.append(len(slots))
    cuts = {0, q}
    boundaries = [0]
    for a in grade_counts:
        boundaries.append(boundaries[-1] + a)
    cuts.update(boundaries)
    for lo, hi in intervals:
        cuts.update((lo, hi))
    cuts = sorted(cuts)
    segments = []
    for lo, hi in zip(cuts, cuts[1:]):
        if lo == hi:
            continue
        weight = next(w for w in range(len(grade_counts))
                      if boundaries[w] <= lo < boundaries[w+1])
        allowed = [l <= lo and hi <= h for l, h in intervals]
        segments.append((hi-lo, weight, allowed))

    @lru_cache(None)
    def f(segment, block, budget):
        if budget < 0:
            return 0
        if segment == len(segments):
            return int(block == p and budget == 0)
        count, weight, allowed = segments[segment]
        answer = f(segment+1, block, budget)
        mult = 0
        for number in range(1, p-block+1):
            if not allowed[block+number-1]:
                break
            mult += multiplicities[block+number-1]
            answer += comb(count, number) * f(segment+1, block+number,
                                               budget-weight*mult)
        return answer
    return [f(0, 0, budget) for budget in range(N+1)]


def example_prefix_dp(prefix=(), next_less=None):
    tree_counts, word_counts = [0, 1, 1, 2, 4], [1, 1, 2, 5, 13]
    limits = [sum(tree_counts)] * 2 + [sum(word_counts)] * 2
    intervals = [(0, q) for q in limits]
    for i, value in enumerate(prefix):
        intervals[i] = (value, value+1)
    if next_less is not None:
        intervals[len(prefix)] = (0, next_less)
    answer = 0
    for vertex_blocks in [(0, 0), (0, 1), (1, 0)]:
        v = interval_dp_counts(tree_counts, vertex_blocks, intervals[:2])
        for arc_blocks in [(0, 0), (0, 1)]:
            # Equal parallel arcs cannot both have the unique empty letter.
            a = interval_dp_counts(word_counts, arc_blocks, intervals[2:],
                                   forbid_zero=(arc_blocks == (0, 0)))
            answer += sum(v[w]*a[4-w] for w in range(5))
    return answer


def main():
    reports = []
    full_universe = None
    for n in range(1, 5):
        classes = {}
        labelled = 0
        for out in excess_one_labelled(n):
            labelled += 1
            classes.setdefault(graph_key(out), out)
        index = {}
        for key, out in classes.items():
            record = decompose(out)
            assert record not in index, 'two graph classes share one decorated kernel'
            index[record] = key
            expanded = expand(*record)
            assert len(expanded) == n
            assert graph_key(expanded) == key
        ordered = sorted(index)
        for rank, record in enumerate(ordered):
            decoded = expand(*record)
            assert decompose(decoded) == record
            assert ordered.index(decompose(decoded)) == rank
        reports.append(dict(n=n, labelled_connected=labelled,
                            isomorphism_classes=len(classes),
                            decorated_kernel_classes=len(index),
                            kernel_blocks=len({kernel for kernel, _ in index}),
                            all_rank_unrank_roundtrips='PASS'))
        if n == 4:
            full_universe = ordered
    target = adjacency(4, [(1, 0), (1, 2), (2, 0), (3, 2)])
    target_record = decompose(target)
    target_kernel, target_vector = target_record
    assert target_kernel == (2, (0, 0, 2, 0))
    by_kernel = defaultdict(list)
    for kernel, vector in full_universe:
        by_kernel[kernel].append(vector)
    blocks = sorted(by_kernel)
    preceding = [k for k in blocks if k < target_kernel]
    assert preceding == [(1, (2,)), (2, (0, 0, 1, 1))]
    counts = [len(by_kernel[k]) for k in preceding]
    assert counts == [12, 14], counts
    # An independent coefficient calculation for the preceding blocks:
    # T = z+z^2+2z^3+..., S=1/(1-T), P=MSET_2(S)-{empty,empty}.
    t = [0, 1, 1, 2, 4]
    s = [1]
    for degree in range(1, 5):
        s.append(sum(t[j] * s[degree-j] for j in range(1, degree+1)))
    def multiply(a, b):
        return [sum(a[j] * b[d-j] for j in range(d+1)) for d in range(5)]
    ss = multiply(s, s)
    p = [(ss[d] + (s[d//2] if d % 2 == 0 else 0)) // 2
         for d in range(5)]
    p[0] -= 1
    assert p[:4] == [0, 1, 3, 7]
    assert multiply(t, p)[4] == 12
    assert multiply(multiply(t, t), ss)[4] == 14
    assert multiply(multiply(t, t), p)[4] == 5
    target_block = by_kernel[target_kernel]
    assert len(target_block) == 5
    local_rank = target_block.index(target_vector)
    global_rank = full_universe.index(target_record)
    assert (local_rank, global_rank) == (1, 27)
    one, two = (1,), (2, 1)
    empty, w_one = sequence_key(()), sequence_key((one,))
    w_two_singletons, w_two_tree = sequence_key((one, one)), sequence_key((two,))
    expected = [
        ((one, one), (empty, w_two_singletons), (0, ())),
        ((one, one), (empty, w_two_tree), (0, ())),
        ((one, one), (w_one, w_one), (0, ())),
        ((one, two), (empty, w_one), (0, ())),
        ((two, one), (empty, w_one), (0, ())),
    ]
    assert target_block == expected
    flat = [vertices + arcs + (background,) for vertices, arcs, background in target_block]
    def prefix_count(prefix=(), next_less=None):
        return sum(row[:len(prefix)] == prefix and
                   (next_less is None or row[len(prefix)] < next_less)
                   for row in flat)
    checks = [
        ('all', prefix_count(), 5),
        ('v1=T1', prefix_count((one,)), 4),
        ('v1=v2=T1', prefix_count((one, one)), 3),
        ('v1=v2=T1, arc1<S1', prefix_count((one, one), w_one), 2),
        ('v1=v2=T1, arc1=empty', prefix_count((one, one, empty)), 2),
        ('v1=v2=T1, arc1=empty, arc2<S2_tree',
         prefix_count((one, one, empty), w_two_tree), 1),
        ('target full prefix', prefix_count((one, one, empty, w_two_tree)), 1),
    ]
    assert all(actual == expected for _, actual, expected in checks)
    numerical_queries = [((),None), ((0,),None), ((0,0),None),
                         ((0,0),1), ((0,0,0),None),
                         ((0,0,0),3), ((0,0,0,3),None)]
    dp_values = [example_prefix_dp(prefix, threshold)
                 for prefix, threshold in numerical_queries]
    assert dp_values == [actual for _, actual, _ in checks]
    # Relabel the chosen graph in all 24 ways and independently re-extract.
    for p in permutations(range(4)):
        relabelled = adjacency(4, [(p[u], p[v]) for u in range(4) for v in target[u]])
        assert decompose(relabelled) == target_record
    report = dict(status='PASS', universe='weakly connected simple digraphs with loops and sinks allowed, e_plus=1',
                  order='vertex count, least row-major kernel multiplicity matrix; canonical typed slot vector; empty background last',
                  universes=reports,
                  n4_kernel_counts=[dict(vertices=k[0], matrix=k[1], count=len(by_kernel[k])) for k in blocks],
                  preceding_kernel_counts=counts, target_block_count=len(target_block),
                  independent_coefficient_checks={'T_times_P':12,'T_squared_times_S_squared':14,'T_squared_times_P':5},
                  target_local_rank=local_rank, target_global_rank=global_rank,
                  target_adjacency=[sorted(row) for row in target],
                  target_canonical_decomposition=target_record,
                  target_block_vectors=target_block,
                  prefix_checks=[dict(query=q,count=a) for q,a,_ in checks],
                  independent_interval_dp_counts=dp_values,
                  target_relabellings_checked=24,
                  source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  limitation='Exhaustive finite validation, not a proof of polynomial complexity or historical novelty.')
    (ROOT/'complete_example_validation.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print(json.dumps({k:v for k,v in report.items() if k not in {'target_block_vectors','n4_kernel_counts'}},indent=2))


if __name__ == '__main__':
    main()
