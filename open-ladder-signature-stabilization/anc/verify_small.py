"""Verify the finite objects in 'Four sharp examples on two to five tracks'.

Run: python verify_small.py
All input data are the printed coordinates, bags, demands and comparison graphs.
"""
from collections import deque
from itertools import combinations
from string import ascii_uppercase


def clique(vertices):
    return {frozenset(pair) for pair in combinations(vertices, 2)}


def components(vertices, edges):
    remaining = set(vertices)
    while remaining:
        found = {remaining.pop()}
        queue = list(found)
        while queue:
            vertex = queue.pop()
            neighbours = {x for e in edges if vertex in e for x in e}
            new = neighbours & remaining
            found.update(new)
            remaining.difference_update(new)
            queue.extend(new)
        yield found


def torso(vertices, edges, retained):
    filled = {edge for edge in edges if edge <= retained}
    for component in components(vertices - retained, edges):
        boundary = {v for e in edges if e & component for v in e if v in retained}
        filled.update(clique(boundary))
    return filled


def verify_decomposition(vertices, edges, tree, bags):
    indices = set(range(len(bags)))
    assert len(tree) == len(bags) - 1
    assert list(components(indices, tree)) == [indices]
    assert set.union(*bags) == vertices
    assert all(any(e <= bag for bag in bags) for e in edges)
    for vertex in vertices:
        hits = {i for i in indices if vertex in bags[i]}
        assert list(components(hits, tree)) == [hits]


def path_edges(n):
    return {frozenset((i, i + 1)) for i in range(n - 1)}


def verify_centre_colouring(p, grid, edges, retained, centre, leaves):
    """Reconstruct the colours in the original ladder after removing its centre bag."""
    cut = {v for v, label in retained.items() if label in centre}
    pivot, = (retained[v] for v in cut if v[0] == 0)
    groups = [set(leaf) - {pivot} for leaf in leaves]
    cells = {v: retained[v] for v in cut}
    missed = [set(centre) for _ in groups]
    for component in components(grid - cut, edges):
        terminals = {retained[v] for v in component if v[0] in (0, 2 * p - 1)}
        assert terminals
        colour, = (i for i, group in enumerate(groups) if terminals <= group)
        cells.update((v, str(colour + 1)) for v in component)
        missed[colour].difference_update(retained[v] for e in edges if e & component
                                        for v in e if v in cut)
    left = set(ascii_uppercase[:p])
    errors = []
    for group in groups:
        l, r = len(group & left), len(group - left)
        errors.append(min(p - 1 - l + r, l + p - r))
    expected_misses, expected_errors = {4: ("zwB", [2, 3, 2]),
                                        5: ("gcC", [3, 4, 3])}[p]
    assert all(mark in absent for mark, absent in zip(expected_misses, missed, strict=True))
    assert errors == expected_errors
    if p == 5:
        rows = ["".join(cells[c, r] for c in range(2 * p)) for r in range(1, p + 1)]
        # These five reference rows transcribe the diagram in Section 6 of main.tex.
        assert rows == ["111111f222", "11111e3g22", "C111d333h1",
                        "2a1c333333", "22b3333333"]


def verify_source(p, inner, coords, arms, demands, caps, star):
    length = 2 * p - 1
    ends = [(t, r) for t in (0, length) for r in range(1, p + 1)]
    labels = ascii_uppercase[:2 * p] + inner
    retained = {v: label for v, label in zip(ends + coords, labels, strict=True)}
    assert len(retained) == len(set(labels)) == len(labels)
    grid = {(t, r) for t in range(length + 1) for r in range(1, p + 1)}
    horizontal = {frozenset(((t, r), (t + 1, r))) for t, r in grid if t < length}
    vertical = {frozenset(((t, r), (t, r + 1))) for t, r in grid if t < length and r < p}
    edges = horizontal | vertical
    filled = torso(grid, edges, set(retained))
    named = {frozenset(retained[v] for v in edge) for edge in filled}
    boundaries = [frozenset(retained[v] for e in edges if e & component
                            for v in e if v in retained)
                  for component in components(grid - set(retained), edges)]
    expected_boundaries = {
        2: "Auv Duv", 3: "CGH AGHIJ EFHIJ",
        4: "ABuvwxy Duv vwi wxij xyzj GHzij Eyz",
        5: "Auvcdef Cuav Eab avbc bcw cdwx dexy wxyghIJ efyg fghFG",
    }
    assert sorted(map(sorted, boundaries)) == sorted(map(sorted, expected_boundaries[p].split()))
    residual = named - set().union(*(clique(boundary) for boundary in boundaries))
    expected_residual = {2: "AB Bu Cv", 3: "AB BC BG DJ", 4: "BC CD Cu Fz",
                         5: "AB BC Bu CD DE Da hH"}
    assert set(map(frozenset, expected_residual[p].split())) == residual
    bags = [set(b) for arm in arms for b in arm]
    if star:
        verify_centre_colouring(p, grid, edges, retained, bags[0], demands[1:])
        tree, mapping = set(), [0]
        previous = 1
        for i, arm in enumerate(arms[1:], 1):
            for h in range(len(arm)):
                v = previous + h
                tree.add(frozenset((v - 1 if h else 0, v)))
                mapping.append(i if h == len(arm) - 1 else 0)
            previous += len(arm)
    else:
        tree = path_edges(len(bags))
        mapping = [i for i, arm in enumerate(arms) for _ in arm]
    verify_decomposition(set(labels), named, tree, bags)
    for i, pos in enumerate(mapping):
        assert set(demands[pos]) <= bags[i] and len(bags[i]) <= caps[pos]
    abstract = ({frozenset((0, i)) for i in range(1, len(demands))}
                if star else path_edges(len(demands)))
    assert {frozenset(mapping[i] for i in edge) for edge in tree
            if len({mapping[i] for i in edge}) > 1} == abstract
    for pos in range(len(demands)):
        fibre = {i for i, j in enumerate(mapping) if pos == j}
        assert fibre and list(components(fibre, tree)) == [fibre]
    for v in ascii_uppercase[:2 * p]:
        hits = {i for i, demand in enumerate(demands) if v in demand}
        assert hits and list(components(hits, abstract)) == [hits]
    assert all(len({demands[i] for i in edge}) == 2 for edge in abstract)
    print(f"p={p}: {len(labels)} retained vertices, {len(named)} torso edges, "
          f"{len(bags)} bags, maximum size {max(map(len, bags))}.")


def path_realizable(vertices, edges, demands, caps):
    # A visited state remembers the request position and the vertices already
    # forgotten or currently present. One step may exchange bags wholesale.
    vertices = frozenset(vertices)
    options = [
        [frozenset(b) for s in range(cap + 1) for b in combinations(sorted(vertices), s)
         if set(demand) <= set(b)]
        for demand, cap in zip(demands, caps, strict=True)
    ]
    queue = deque((0, frozenset(), bag) for bag in options[0])
    visited = set(queue)
    while queue:
        pos, forgotten, bag = queue.popleft()
        unseen = vertices - (forgotten | bag)
        if not unseen and pos == len(options) - 1:
            return True
        for otherpos in range(pos, min(pos + 2, len(options))):
            for other in options[otherpos]:
                if other & forgotten:
                    continue
                dropped = bag - other
                if any(e & dropped and e & unseen for e in edges):
                    continue
                state = (otherpos, forgotten | dropped, other)
                if state not in visited:
                    visited.add(state)
                    queue.append(state)
    return False


def check_sweep(p, edges, sweep):
    bags = [set(b) for b in sweep]
    assert bags[0] == set(ascii_uppercase[:p])
    assert bags[-1] == set(ascii_uppercase[p:2 * p])
    assert max(map(len, bags)) == p + 1
    verify_decomposition(set.union(*bags), edges, path_edges(len(bags)), bags)


def main():
    request2 = ["D", "", "C", "A", "AB"]
    cap2 = [3, 2, 3, 3, 3]
    verify_source(2, "uv", [(1, 2), (2, 1)],
                  [["Duv"], ["uv"], ["Cuv"], ["Auv"], ["ABu"]], request2, cap2, False)
    target2 = {frozenset(s) for s in ["AB", "BD", "DC", "eA", "eB", "eC", "eD"]}
    check_sweep(2, target2, ["AB", "ABe", "BDe", "CDe", "CD"])
    assert torso(set("ABCDe"), target2, set("ABCD")) == clique("ABCD")
    assert not path_realizable("ABCDe", target2, request2, cap2)

    request3 = ["EF", "", "A", "ABCD"]
    cap3 = [5, 3, 5, 5]
    verify_source(3, "GHIJ", list(enumerate([2, 3, 2, 1], 1)),
                  [["EFHIJ"], ["HIJ"], ["AGHIJ", "ACGHJ", "ABCGJ"], ["ABCDJ"]],
                  request3, cap3, False)
    target3 = {frozenset((u, v)) for u in "EF" for v in "BCD"} | {frozenset("EA")}
    check_sweep(3, target3, ["ABC", "ABCE", "BCE", "BCEF", "EF", "DEF"])
    assert not path_realizable("ABCDEF", target3, request3, cap3)

    request4 = ["B", "AB", "BCDEF", "BGH"]
    coords4 = list(enumerate([3, 4, 3, 2, 1, 2], 1)) + [(4, 4), (5, 3)]
    verify_source(4, "uvwxyzij", coords4, [["Buvwxyz"], ["ABuvwxy"],
                  ["BCDuvyz", "BCDEFyz"], ["Bvwxyzi", "Bwxyzij", "BGHzij"]],
                  request4, [7] * 4, True)
    target4 = set().union(*(clique((x, y)) for a, b in combinations(["A", "CDEF", "GH"], 2)
                            for x in a for y in b))
    check_sweep(4, target4, ["ABCD", "ACDGH", "AEFGH", "EFGH"])
    assert target4.union(*(clique(s) for s in request4)) == clique("ABCDEFGH")

    request5 = ["C", "ABCH", "CDEFG", "CIJ"]
    coords5 = list(enumerate([4, 5, 4, 3, 2, 1, 2, 3], 1))
    coords5 += [(1, 2), (2, 3), (4, 5), (5, 4), (6, 3)]
    arms5 = ["abcdefgh", "Habcdefh Habcdefv Hacdefuv AHcdefuv ABHu",
             "DEabfgh DEFGfgh", "bcdefghw cdefghwx defghwxy IJghwxy"]
    verify_source(5, "abcdefghuvwxy", coords5, [["C" + b for b in arm.split()] for arm in arms5],
                  request5, [9] * 4, True)
    end5 = ascii_uppercase[:10]
    meetings = ["ABDE", "ABDEI", "BDEIJ", "BEFIJ", "BFGIJ", "FGHIJ"]
    target5 = set().union(*(clique(s) for s in meetings)) | {frozenset(("z", v)) for v in end5}
    check_sweep(5, target5, ["ABCDE", "ABCDEz"] + [s + "z" for s in meetings] + ["FGHIJ"])
    assert torso(set(end5 + "z"), target5, set(end5)) == clique(end5)
    augmented = target5.union(*(clique(s) for s in request5))
    missing = clique(end5 + "z") - augmented
    assert missing == {frozenset(s) for s in ["AF", "AG", "AJ", "DH", "EH"]}
    assert frozenset("AH") in augmented
    branches = ["AH", "B", "C", "D", "E", "F", "G", "I", "J", "z"]
    for a, b in combinations(branches, 2):
        assert any(frozenset((u, v)) in augmented for u in a for v in b)
    print("All pinned sweeps and rejection certificates verified.")


if __name__ == "__main__":
    main()
