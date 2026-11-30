"""Fresh independent structural and physical-array audit of archived E3.

The production modules are imported unchanged. Reference universes use nested
unordered-tree tuples, direct rotation minima and multisets of components.
No production canonizer, CFL decoder, counts, tests or snapshots are reused.
This is finite verification, not an asymptotic complexity proof.
"""
from pathlib import Path
from functools import lru_cache
from itertools import product
import gc, hashlib, json, random, sys, time, weakref

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
IMPL = BASE / 'linear_implementation'
sys.path[:0] = [str(IMPL), str(BASE), str(BASE.parent)]
from cfl_adjacency_cat import AdjacencyState, RotationRow
from partial_adjacency_cat import PartialAdjacencyState
from rotation_wiring import RotationWiring


class Writes(list):
    def __init__(self, values):
        super().__init__(values)
        self.writes = 0
        self.changed = 0
    def __setitem__(self, i, v):
        assert isinstance(i, int)
        self.writes += 1
        self.changed += self[i] != v
        super().__setitem__(i, v)


def canon(targets):
    """Independent O(n^2) reference; -1 is an undefined target."""
    n = len(targets)
    assert all(-1 <= v < n for v in targets)
    indeg = [0] * n
    incoming = [[] for _ in targets]
    for u, v in enumerate(targets):
        if v >= 0:
            indeg[v] += 1
            incoming[v].append(u)
    queue = [v for v in range(n) if indeg[v] == 0]
    removed = set(queue)
    for u in queue:
        v = targets[u]
        if v >= 0:
            indeg[v] -= 1
            if indeg[v] == 0:
                removed.add(v)
                queue.append(v)
    def tree(v):
        return tuple(sorted(tree(u) for u in incoming[v] if u in removed))
    components = [(0, tree(v)) for v in range(n) if targets[v] == -1]
    remaining = set(range(n)) - removed
    while remaining:
        v = min(remaining)
        vertices = []
        while v not in vertices:
            vertices.append(v)
            remaining.remove(v)
            v = targets[v]
        word = tuple(tree(u) for u in vertices)
        components.append((1, min(word[i:] + word[:i] for i in range(len(word)))))
    return tuple(sorted(components))


def multisets(items, total, begin=0):
    if total == 0:
        yield ()
    for i in range(begin, len(items)):
        w, obj = items[i]
        if w > total:
            break
        for rest in multisets(items, total - w, i):
            yield (obj,) + rest


def reference_universes(maxn):
    trees = {1: ((),)}
    for n in range(2, maxn + 1):
        atoms = [(s, t) for s in range(1, n) for t in trees[s]]
        trees[n] = tuple(sorted(set(tuple(sorted(x)) for x in multisets(atoms, n - 1))))
    @lru_cache(None)
    def words(n):
        if n == 0:
            return ((),)
        return tuple((t,) + rest for s in range(1, n + 1)
                     for t in trees[s] for rest in words(n - s))
    comps = {n: tuple(sorted({min(w[i:] + w[:i] for i in range(len(w)))
                             for w in words(n)})) for n in range(1, maxn + 1)}
    graphs, partials = {}, {}
    for n in range(maxn + 1):
        atoms = [(s, (1, c)) for s in range(1, n + 1) for c in comps[s]]
        graphs[n] = set(tuple(sorted(x)) for x in multisets(atoms, n))
        partial_atoms = sorted(atoms + [(s, (0, t)) for s in range(1, n + 1) for t in trees[s]])
        partials[n] = set(tuple(sorted(x)) for x in multisets(partial_atoms, n))
    return trees, words, graphs, partials


def brute_factors(word):
    """Longest Lyndon prefix by exhaustive rotation comparison, recursively."""
    out, start = [], 0
    while start < len(word):
        best = start + 1
        for end in range(start + 2, len(word) + 1):
            w = word[start:end]
            if all(w < w[i:] + w[:i] for i in range(1, len(w))):
                best = end
        out.append((start, best))
        start = best
    factors = [word[a:b] for a, b in out]
    assert all(factors[i] >= factors[i+1] for i in range(len(factors) - 1))
    return out


def rotation_tests():
    rng = random.Random(20261129)
    result = dict(cases=0, visits=0, callbacks=0, maximum_one_step=0)
    for K in range(1, 11):
        alphabet = min(3, K)
        for word in product(range(alphabet), repeat=K):
            if any(word > word[i:] + word[:i] for i in range(1, K)):
                continue
            p = next(j for j in range(1, K + 1) if K % j == 0 and word == word[:j] * (K // j))
            physical = list(range(K))
            rng.shuffle(physical)
            r = 1 + (result['cases'] % 5)
            targets, flags = [-1] * (r * K), [False] * K
            writes = 0
            def set_arc(u, v, close):
                nonlocal writes
                flags[u] = close
                for c in range(r):
                    targets[c*K + physical[u]] = ((c+1) % r if close else c) * K + physical[v]
                writes += 1
            core = RotationWiring(word, set_arc)
            initial = targets[:]
            previous = writes
            for cut in range(p):
                expected = [-1] * (r*K)
                expected_flags = [False] * K
                # q-1 static L groups and active suffix/prefix on first L.
                ranges = [(j, j+p) for j in range(p, K, p)]
                ranges += [(cut+a, cut+b) for a, b in brute_factors(word[cut:p])]
                ranges += brute_factors(word[:cut])
                for a, b in ranges:
                    expected_flags[b-1] = True
                    for c in range(r):
                        for j in range(a, b):
                            target = j+1 if j+1 < b else a
                            copy = c if j+1 < b else (c+1) % r
                            expected[c*K+physical[j]] = copy*K+physical[target]
                assert targets == expected and flags == expected_flags
                result['visits'] += 1
                ok = core.advance()
                assert ok == (cut+1 < p)
                result['maximum_one_step'] = max(result['maximum_one_step'], writes-previous)
                previous = writes
            assert targets == initial
            assert writes == K+4*p-3
            assert core.advance() is False
            result['callbacks'] += writes
            result['cases'] += 1
    return result


def graph_tests(graphs, partials):
    rows = []
    for n in range(len(graphs)):
        buf = Writes([-7] * (n+8))
        state = AdjacencyState(n, targets=buf, offset=3)
        seen, gaps, lastwrites = set(), [], 0
        while True:
            assert state.targets is buf
            assert buf[:3] == [-7]*3 and buf[n+3:] == [-7]*5
            seen.add(canon([v-3 for v in buf[3:n+3]]))
            gaps.append(buf.writes-lastwrites)
            lastwrites = buf.writes
            if not state.advance():
                gaps.append(buf.writes-lastwrites)
                break
        assert len(gaps)-1 == len(seen), ('duplicate', n)
        assert seen == graphs[n], ('functional universe mismatch', n)
        rows.append(dict(n=n, count=len(seen), physical_assignments=buf.writes,
                         changed_assignments=buf.changed, max_assignment_gap=max(gaps)))
    partrows = []
    for n in range(min(len(partials), 10)):
        state = PartialAdjacencyState(n)
        identity = id(state.targets)
        seen, visits = set(), 0
        while True:
            assert id(state.targets) == identity
            seen.add(canon(state.targets))
            visits += 1
            if not state.advance():
                break
        assert visits == len(seen) and seen == partials[n], ('partial mismatch', n)
        partrows.append(dict(n=n, count=visits))
    labelled = []
    for n in range(6):
        total = {canon(x) for x in product(range(n), repeat=n)}
        partial = {canon(x) for x in product(range(-1, n), repeat=n)}
        assert total == graphs[n] and partial == partials[n]
        labelled.append(dict(n=n, labelled_functions=n**n if n else 1,
                             labelled_partials=(n+1)**n,
                             function_classes=len(total), partial_classes=len(partial)))
    return dict(functional=rows, partial=partrows, labelled_oracle=labelled)


def lifetime_test():
    was_enabled = gc.isenabled()
    gc.collect()
    gc.disable()
    stale = []
    s = PartialAdjacencyState(9)
    previous = s.functional
    last_rows = list(previous.rows)
    count = 0
    while s.advance():
        count += 1
        if s.functional is not previous:
            stale.extend(weakref.ref(x) for x in last_rows)
            stale.append(weakref.ref(previous))
            previous = s.functional
            last_rows = list(previous.rows)
    del s, previous, last_rows
    alive = sum(x() is not None for x in stale)
    if was_enabled:
        gc.enable()
    assert alive == 0
    return dict(n=9, successors=count, retired_weakrefs=len(stale), alive_after_release=alive,
                cyclic_gc_disabled=True)


def main():
    start = time.perf_counter()
    trees, words, graphs, partials = reference_universes(11)
    result = dict(date='2026-11-29', seed=20261129,
                  interpretation='Finite correctness/interface evidence; not a complexity proof.')
    result['rotation'] = rotation_tests()
    result['universes'] = graph_tests(graphs, partials)
    result['lifetime'] = lifetime_test()
    result['rooted_tree_counts'] = {n: len(x) for n, x in trees.items()}
    result['ordered_word_counts'] = {n: len(words(n)) for n in range(12)}
    names = ['rotation_wiring.py', 'cfl_adjacency_cat.py', 'partial_adjacency_cat.py',
             'cfl_all_functional_cat.py', 'weighted_word_dfs.py', 'fixed_content_linear.py']
    result['source_sha256'] = {name: hashlib.sha256((IMPL/name).read_bytes()).hexdigest() for name in names}
    result['source_sha256'][Path(__file__).name] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    result['elapsed_seconds'] = round(time.perf_counter()-start, 3)
    result['status'] = 'PASS'
    (HERE/'independent_e3_results.json').write_text(json.dumps(result, indent=2), encoding='utf-8')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
