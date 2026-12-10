"""Verify the shifted open-ladder context in the prior-art audit, in small widths."""

from itertools import combinations


def graph(cells, t):
    vertices = [f"{row}{col}" for col in range(cells + 1) for row in "ab"]
    clique = [f"k{i}" for i in range(t - 1)]
    adjacency = {v: set() for v in vertices + clique}

    def edge(u, v):
        adjacency[u].add(v)
        adjacency[v].add(u)

    for col in range(cells):
        edge(f"a{col}", f"b{col}")
        for row in "ab":
            edge(f"{row}{col}", f"{row}{col + 1}")
    for u, v in combinations(clique, 2):
        edge(u, v)
    for col in (0, cells):
        for v in clique:
            edge(f"a{col}", v)
        for v in clique[1:]:
            edge(f"b{col}", v)
    return adjacency


def has_width_at_most(adjacency, width):
    """Try every eligible first vertex, caching the remaining vertex set.

    The remaining filled graph is its torso in the input, hence independent
    of the order in which the other vertices were eliminated.
    """
    failed = set()

    def search(g):
        if len(g) <= width + 1:
            return True
        key = frozenset(g)
        if key in failed:
            return False
        for v in sorted(g, key=lambda x: (len(g[x]), x)):
            neighbors = g[v]
            if len(neighbors) > width:
                break
            child = {u: ns.copy() for u, ns in g.items() if u != v}
            for u in neighbors:
                child[u].discard(v)
                child[u].update(neighbors - {u})
            if search(child):
                return True
        failed.add(key)
        return False

    return search(adjacency)


if __name__ == "__main__":
    for t in (3, 4, 5, 6, 7):
        for cells, expected in ((3, t), (4, t + 1)):
            adjacency = graph(cells, t)
            assert has_width_at_most(adjacency, expected)
            assert not has_width_at_most(adjacency, expected - 1)
        print(f"t={t}: the two augmented open ladders have treewidth {t} and {t + 1}.")
