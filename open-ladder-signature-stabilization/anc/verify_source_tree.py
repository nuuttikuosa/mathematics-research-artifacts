"""Verify the explicit three-leaf request on Q_p^(2p-2), p>=3.

Run: python verify_source_tree.py 7
No libraries other than Python's standard library are required.
"""
import sys
from collections import defaultdict


def verify(p):
    if p < 3:
        raise ValueError("use p >= 3")
    columns = 2 * p - 1
    cap = columns
    mid = (p - 1) // 2
    core = [frozenset((r, c) for c in range(columns - 1)) for r in range(p)]
    full = [band | {(r, columns - 1)} for r, band in enumerate(core)]
    pairs = [frozenset({(r, 0), (r, columns - 1)}) for r in range(p)]
    # The request spine includes all end-pairs except the middle one.
    # Each gap has one empty demand; the gap across mid is the branch node.
    remaining = [r for r in range(p) if r != mid]
    request_labels = {}
    request_edges = set()
    empty = frozenset()
    for r in remaining:
        request_labels[('pair', r)] = pairs[r]
    for a, b in zip(remaining, remaining[1:]):
        gap = ('gap', a)
        request_labels[gap] = empty
        request_edges.add(frozenset({('pair', a), gap}))
        request_edges.add(frozenset({gap, ('pair', b)}))
    center = ('gap', mid - 1)
    leaf = ('pair', mid)
    request_labels[leaf] = pairs[mid]
    request_edges.add(frozenset({center, leaf}))

    bags = []
    position = []
    tree = []
    def append(bag, demand, parent):
        i = len(bags)
        bags.append(frozenset(bag))
        position.append(demand)
        if parent is not None:
            tree.append((parent, i))
        return i

    last = append(full[0], ('pair', 0), None)
    middle_bag = None
    for r in range(p - 1):
        gap = ('gap', r if r != mid else mid - 1)
        active = set(core[r])
        if r != mid:
            last = append(active, gap, last)
        for c in range(columns - 1):
            active.add((r + 1, c))
            last = append(active, gap, last)
            active.remove((r, c))
            last = append(active, gap, last)
        assert bags[last] == core[r + 1]
        if r + 1 == mid:
            middle_bag = last
        else:
            last = append(full[r + 1], ('pair', r + 1), last)
    assert middle_bag is not None and position[middle_bag] == center
    append(pairs[mid] | {(mid, columns - 2)}, leaf, middle_bag)

    grid_vertices = frozenset.union(*full)
    grid_edges = {frozenset({(r, c), (r, c + 1)})
                  for r in range(p) for c in range(columns - 1)}
    grid_edges |= {frozenset({(r, c), (r + 1, c)})
                   for r in range(p - 1) for c in range(columns - 1)}
    assert frozenset.union(*bags) == grid_vertices
    assert len(tree) == len(bags) - 1
    assert all(any(e <= bag for bag in bags) for e in grid_edges)

    neighbours = defaultdict(set)
    for i, j in tree:
        neighbours[i].add(j)
        neighbours[j].add(i)
    def connected(indices):
        assert indices
        stack = [next(iter(indices))]
        reached = {stack[0]}
        while stack:
            new = neighbours[stack.pop()] & indices - reached
            reached.update(new)
            stack.extend(new)
        return reached == indices
    assert connected(set(range(len(bags))))
    for v in grid_vertices:
        assert connected({i for i, bag in enumerate(bags) if v in bag})
    for i, bag in enumerate(bags):
        assert request_labels[position[i]] <= bag and len(bag) <= cap
    actual_edges = {frozenset({position[i], position[j]})
                    for i, j in tree if position[i] != position[j]}
    assert actual_edges == request_edges
    for pos in request_labels:
        assert connected({i for i, q in enumerate(position) if q == pos})
    assert [i for i in range(len(bags)) if len(neighbours[i]) == 3] == [middle_bag]
    assert all(len(nbs) <= 3 for nbs in neighbours.values())
    # All requests are distinct across each edge. Each terminal is demanded
    # exactly once; there are three leaves in both witness and request.
    assert all(len({request_labels[x] for x in edge}) == 2 for edge in request_edges)
    assert len([i for i in neighbours if len(neighbours[i]) == 1]) == 3
    req_deg = {pos: sum(pos in e for e in request_edges) for pos in request_labels}
    assert [pos for pos, deg in req_deg.items() if deg == 3] == [center]
    assert sum(deg == 1 for deg in req_deg.values()) == 3
    for pair in pairs:
        for v in pair:
            assert sum(v in demand for demand in request_labels.values()) == 1
    return (p, columns - 1, len(grid_vertices), len(grid_edges), len(bags),
            max(map(len, bags)), len(request_labels), 3)


if __name__ == '__main__':
    result = verify(int(sys.argv[1]) if len(sys.argv) > 1 else 7)
    print("tracks={} cells={} retained={} edges={} witness_bags={} "
          "max_bag={} request_positions={} leaves={}".format(*result))
