"""Independent finite checks for the new E4 path-bounded batch proof.

This is a deliberately explicit reference canonizer, not the claimed fast
batch implementation.  Tuple trees, vertex permutations and full candidate
copies occur only in the checker.  No external modules or network access.
"""
from __future__ import annotations

import argparse
import itertools as it
import json
from pathlib import Path
import random
import time


def indegrees(g):
    d = [0] * len(g)
    for row in g:
        for v in row:
            d[v] += 1
    return d


def excess(g):
    return sum(max(len(row) - 1, 0) for row in g)


def sources(g):
    di = indegrees(g)
    return [v for v, row in enumerate(g) if di[v] == 0 and len(row) == 1]


def chain_lengths(g):
    di = indegrees(g)
    ans = {}
    for v in sources(g):
        u, length = v, 1
        while True:
            w = next(iter(g[u]))
            if di[w] != 1 or len(g[w]) != 1:
                break
            length += 1
            u = w
            assert length <= len(g)
        ans[v] = length
    return ans


def path_length(g):
    best = 0
    def dfs(v, used, depth):
        nonlocal best
        best = max(best, depth)
        for w in g[v]:
            if not (used >> w) & 1:
                dfs(w, used | (1 << w), depth + 1)
    for v in range(len(g)):
        dfs(v, 1 << v, 0)
    return best


def remove_vertices(g, gone):
    keep = [v for v in range(len(g)) if v not in gone]
    mp = {v: i for i, v in enumerate(keep)}
    return tuple(frozenset(mp[w] for w in g[v] if w in mp) for v in keep)


def strip(g):
    di = indegrees(g)
    return remove_vertices(g, {v for v, row in enumerate(g) if not row and di[v] == 0})


def spine_data(g, f, extras):
    n = len(g)
    masks = [0] * n
    for i, (v, w) in enumerate(extras):
        masks[v] |= 1 << (2 * i)
        masks[w] |= 1 << (2 * i + 1)
    di = [0] * n
    children = [[] for _ in range(n)]
    for v, w in enumerate(f):
        if w is not None:
            di[w] += 1
            children[w].append(v)
    queue = [v for v, d in enumerate(di) if d == 0]
    for v in queue:
        w = f[v]
        if w is not None:
            di[w] -= 1
            if di[w] == 0:
                queue.append(w)
    cyc = {v for v, d in enumerate(di) if d > 0}
    for v in cyc:
        children[f[v]].remove(v)
    terms, meta, heights = {}, {}, {}
    def rec(v):
        if v in terms:
            return terms[v]
        childkeys = sorted((rec(w), w) for w in children[v])
        children[v] = [w for _, w in childkeys]
        t = (1 + sum(key[0] for key, _ in childkeys), masks[v], tuple(key for key, _ in childkeys))
        terms[v] = t
        heights[v] = max((heights[w] + 1 for w in children[v]), default=0)
        open_chain = masks[v] == 0 and (not children[v] or (len(children[v]) == 1 and meta[children[v][0]][0]))
        if open_chain:
            leaf = v if not children[v] else meta[children[v][0]][2]
            meta[v] = (True, t[0], leaf)
        else:
            maximum = max((meta[w][1] for w in children[v]), default=0)
            leaf = next((meta[w][2] for w in children[v] if meta[w][1] == maximum and maximum), None)
            meta[v] = (False, maximum, leaf)
        return t
    roots = [v for v, w in enumerate(f) if w is None]
    components = []
    longest = 0
    for v in roots:
        rec(v)
        components.append(((0, terms[v]), [v], False))
        longest = max(longest, heights[v])
    done = set()
    for v in sorted(cyc):
        if v in done:
            continue
        cycle, u = [], v
        while u not in done:
            cycle.append(u)
            done.add(u)
            u = f[u]
        for u in cycle:
            rec(u)
        rotations = [(tuple(terms[u] for u in cycle[i:] + cycle[:i]), cycle[i:] + cycle[:i]) for i in range(len(cycle))]
        word, cycle = min(rotations)
        components.append(((1, len(cycle), word), cycle, True))
        longest = max(longest, len(cycle) - 1 + max(heights[u] for u in cycle))
    components.sort(key=lambda z: z[0])
    vertex_order = []
    def emit(v):
        vertex_order.append(v)
        for w in children[v]:
            emit(w)
    top_values = []
    for _, rr, _ in components:
        for r in rr:
            emit(r)
            for w in children[r]:
                top_values.append((meta[w][1], meta[w][2]))
    maximum = max((v for v, _ in top_values), default=0)
    selector = next((leaf for v, leaf in top_values if v == maximum and maximum), None)
    assert len(vertex_order) == n and len(set(vertex_order)) == n
    return {
        "key": (excess(g), tuple(c[0] for c in components)),
        "order": vertex_order,
        "selector": selector,
        "chain_max": maximum,
        "path_max": longest,
        "terms": terms,
        "components": components,
        "masks": masks,
        "children": children,
    }


def spine_trials(g):
    choices = [sorted(row) if row else [None] for row in g]
    for f in it.product(*choices):
        extra = [(v, w) for v, row in enumerate(g) for w in sorted(row) if w != f[v]]
        for extraorder in it.permutations(extra):
            yield f, extraorder, spine_data(g, f, extraorder)


def relabel(g, order):
    mp = {v: i for i, v in enumerate(order)}
    return tuple(frozenset(mp[w] for w in g[v]) for v in order)


def canon(g):
    best = None
    rep = None
    selected = None
    maxpath = 0
    for _, _, data in spine_trials(g):
        maxpath = max(maxpath, data["path_max"])
        key = data["key"]
        normalized = relabel(g, data["order"])
        lengths = chain_lengths(normalized)
        expected = min(lengths, key=lambda v: (-lengths[v], v)) if lengths else None
        observed = data["order"].index(data["selector"]) if data["selector"] is not None else None
        assert observed == expected, (g, data, expected, observed)
        assert data["chain_max"] == max(lengths.values(), default=0)
        if best is None or key < best:
            best, rep, selected = key, normalized, expected
        elif key == best:
            assert normalized == rep, (g, best, normalized, rep)
    assert maxpath == path_length(g), (g, maxpath, path_length(g))
    return best, rep, selected


def all_reductions(g, loopless=False):
    n, di = len(g), indegrees(g)
    for v in range(n):
        if not g[v] and di[v] == 0:
            yield "isolate", v, remove_vertices(g, {v})
        if g[v] == {v} and di[v] == 1:
            yield "loop", v, remove_vertices(g, {v})
        if di[v] == 0 and len(g[v]) == 1:
            yield "source", v, remove_vertices(g, {v})
        if not g[v] and di[v] == 1:
            p = next(p for p in range(n) if v in g[p])
            if len(g[p]) == 1:
                yield "sink", v, remove_vertices(g, {v})
        if di[v] == len(g[v]) == 1 and g[v] != {v}:
            p = next(p for p in range(n) if v in g[p])
            w = next(iter(g[v]))
            if w not in g[p] and (not loopless or p != w):
                rows = [set(row) for row in g]
                rows[p].remove(v)
                rows[p].add(w)
                yield "suppress", v, remove_vertices(tuple(map(frozenset, rows)), {v})
    if loopless:
        for v in range(n):
            if len(g[v]) == 1:
                w = next(iter(g[v]))
                if v < w and g[w] == {v} and di[v] == di[w] == 1:
                    yield "two_cycle", v, remove_vertices(g, {v, w})


def parent(g, loopless=False):
    _, normalized, chosen = canon(g)
    red = list(all_reductions(normalized, loopless))
    isolates = [(v, z) for kind, v, z in red if kind == "isolate"]
    if isolates:
        result = min(isolates)[1]
    elif chosen is not None:
        result = remove_vertices(normalized, {chosen})
    else:
        priority = {"loop": 0, "two_cycle": 0, "sink": 1, "suppress": 2}
        eligible = [(priority[kind], v, z) for kind, v, z in red if kind in priority]
        if not eligible:
            return None
        result = min(eligible)[2]
    return canon(strip(result))[0]


def inverse_candidates(g, loopless=False):
    n = len(g)
    for v in range(n):
        yield "source", v, g + (frozenset({v}),)
        if not g[v]:
            rows = list(g)
            rows[v] = frozenset({n})
            yield "sink", v, tuple(rows) + (frozenset(),)
    for v, row in enumerate(g):
        for w in row:
            rows = list(g)
            rows[v] = frozenset((set(row) - {w}) | {n})
            yield "subdivide", (v, w), tuple(rows) + (frozenset({w}),)
    if loopless:
        yield "two_cycle", None, g + (frozenset({n + 1}), frozenset({n}))
    else:
        yield "loop", None, g + (frozenset({n}),)
    yield "path", None, g + (frozenset({n + 1}), frozenset())


def components(g):
    und = [set(row) for row in g]
    for v, row in enumerate(g):
        for w in row:
            und[w].add(v)
    seen, ans = set(), []
    for v in range(len(g)):
        if v in seen:
            continue
        todo = [v]
        seen.add(v)
        for u in todo:
            for w in und[u]:
                if w not in seen:
                    seen.add(w)
                    todo.append(w)
        ans.append(set(todo))
    return ans


def bare_cycles(g):
    di = indegrees(g)
    return [cc for cc in components(g) if all(len(g[v]) == di[v] == 1 for v in cc)]


def reduced_sourcefree_candidates(g, loopless=False):
    cycles = bare_cycles(g)
    cycle_vertices = set().union(*cycles) if cycles else set()
    seen_lengths = set()
    for kind, pos, gg in inverse_candidates(g, loopless):
        if kind in {"source", "path"}:
            continue
        if kind == "subdivide" and pos[0] in cycle_vertices:
            cc = next(cc for cc in cycles if pos[0] in cc)
            if len(cc) in seen_lengths:
                continue
            seen_lengths.add(len(cc))
        yield kind, pos, gg


def brute_code(g):
    n = len(g)
    return min(tuple(tuple(sorted(row)) for row in relabel(g, pp)) for pp in it.permutations(range(n)))


def graphs(n, kmax, loopless=False):
    rows = [frozenset(v for v in range(n) if mask >> v & 1) for mask in range(1 << n)]
    allowed = [[row for row in rows if not loopless or v not in row] for v in range(n)]
    for gg in it.product(*allowed):
        if excess(gg) <= kmax:
            yield gg


def run(outpath, maxn=4, kmax=1, loopless=False):
    start = time.monotonic()
    rng = random.Random(20261129)
    stats = {"graphs": 0, "isolate_free_hosts": 0, "source_free_hosts": 0,
             "reduction_checks": 0, "inverse_candidates": 0, "source_selector_checks": 0,
             "parent_projection_checks": 0, "sourcefree_orbit_checks": 0,
             "relabel_checks": 0, "isomorphism_crosschecks": 0}
    invariant_to_brute = {}
    for n in range(maxn + 1):
        for g in graphs(n, kmax, loopless):
            stats["graphs"] += 1
            key, _, _ = canon(g)
            stats["source_selector_checks"] += 1
            h, k = path_length(g), excess(g)
            for _, _, gg in all_reductions(g, loopless):
                assert path_length(gg) <= h
                assert excess(gg) == k
                stats["reduction_checks"] += 1
            if n <= 3 or stats["graphs"] % 19 == 0:
                bc = brute_code(g)
                assert invariant_to_brute.setdefault(key, bc) == bc
                stats["isomorphism_crosschecks"] += 1
            if stats["graphs"] % 13 == 0:
                perm = list(range(n)); rng.shuffle(perm)
                assert canon(relabel(g, perm))[0] == key
                stats["relabel_checks"] += 1
            if len(strip(g)) != n:
                continue
            stats["isolate_free_hosts"] += 1
            ss = sources(g)
            for kind, _, gg in inverse_candidates(g, loopless):
                assert excess(gg) == k
                assert path_length(gg) <= h + 1
                candidatekey, _, _ = canon(gg)
                stats["inverse_candidates"] += 1
                if ss:
                    assert sources(gg)
                elif kind in {"source", "path"}:
                    assert len(sources(gg)) == 1
                    assert parent(gg, loopless) == key
                    stats["parent_projection_checks"] += 1
            if not ss:
                stats["source_free_hosts"] += 1
                cycs = bare_cycles(g)
                exceptional = n - sum(map(len, cycs))
                assert exceptional <= 4 * k * (h + 1)
                full = {canon(gg)[0] for _, _, gg in inverse_candidates(g, loopless) if not sources(gg)}
                small = {canon(gg)[0] for _, _, gg in reduced_sourcefree_candidates(g, loopless)}
                assert full == small, (g, full - small)
                stats["sourcefree_orbit_checks"] += 1
            if stats["graphs"] % 2500 == 0:
                print(json.dumps({"progress": stats, "seconds": time.monotonic() - start}), flush=True)
    result = {"status": "PASS", "scope": {"all_labelled_graphs_n_at_most": maxn, "branching_excess_at_most": kmax,
              "loops_allowed": not loopless, "sinks_allowed": True, "fast_batch_implemented": False,
              "limitations": "Finite reference checks do not validate persistent-trie runtime, full generator, or historical novelty."},
              "checks": stats, "elapsed_seconds": round(time.monotonic() - start, 3)}
    Path(outpath).write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", required=True)
    parser.add_argument("--maxn", type=int, default=4)
    parser.add_argument("--kmax", type=int, default=1)
    parser.add_argument("--loopless", action="store_true")
    aa = parser.parse_args()
    run(aa.output, aa.maxn, aa.kmax, aa.loopless)
