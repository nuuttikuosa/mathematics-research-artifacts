"""Verify every terminal-retaining torso of the path-power comparison graph.

Run with Python 3, for example: python verify_row_target.py 7
The finite calculation is exponential in the track count.
"""
import argparse
from itertools import combinations


def verify(p):
    left = list(range(p))
    hubs = list(range(p, 2 * p))
    right = list(range(2 * p, 3 * p))
    vertices = left + hubs + right
    edges = {(u, v) for u, v in combinations(vertices, 2) if v - u <= p}
    windows = [left] + [vertices[a:a + p + 1] for a in range(2 * p)] + [right]
    covered = {pair for bag in windows for pair in combinations(bag, 2)}
    assert covered == edges and max(map(len, windows)) == p + 1
    for v in vertices:
        visited = [i for i, bag in enumerate(windows) if v in bag]
        assert visited == list(range(visited[0], visited[-1] + 1))

    def adjacent(u, v, graph):
        return (min(u, v), max(u, v)) in graph

    for mask in range(1 << p):
        omitted = {z for i, z in enumerate(hubs) if (mask >> i) & 1}
        retained = set(vertices) - omitted
        torso = {pair for pair in edges if retained.issuperset(pair)}
        if omitted:
            # Components are computed from the actual graph edges.
            unseen = omitted.copy()
            while unseen:
                root = unseen.pop()
                component, stack = {root}, [root]
                while stack:
                    u = stack.pop()
                    fresh = {v for v in unseen if adjacent(u, v, edges)}
                    stack.extend(fresh)
                    component.update(fresh)
                    unseen -= fresh
                neighbours = {v for v in retained if any(adjacent(v, u, edges)
                                                         for u in component)}
                torso.update(combinations(sorted(neighbours), 2))
            indices = [hubs.index(u) for u in omitted]
            boundary = sorted((set(hubs) - omitted) | set(left[min(indices):])
                              | set(right[:max(indices) + 1]))
            assert len(boundary) >= 2 * p
            assert all(pair in torso for pair in combinations(boundary, 2))
        else:
            torso.update(zip(left, right))
            branches = list(zip(left, right)) + [(z,) for z in hubs]
            assert len(branches) == 2 * p
            assert all(len(s) == 1 or adjacent(*s, torso) for s in branches)
            assert all(any(adjacent(u, v, torso) for u in a for v in b)
                       for a, b in combinations(branches, 2))
    print(f"p={p}: verified the pinned sweep and all {1 << p} target torsos.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("p", type=int, nargs="?", default=7)
    args = parser.parse_args()
    if args.p < 2:
        parser.error("use p >= 2")
    verify(args.p)
