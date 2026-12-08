"""Finite checks for the planar corridor note. Run with Python 3.10+ without -O."""
from collections import defaultdict
from functools import lru_cache
from itertools import combinations, product


def check_decomposition(p, q, t):
    left = [('left', i) for i in range(p)]
    rows = [[(i, s) for s in range(t + 1)] for i in range(p)]
    core = left[:q] + [row[0] for row in rows[:q]]
    edges = list(combinations(core, 2)) + list(zip(left, left[1:]))
    edges.extend((left[i], rows[i][0]) for i in range(q, p))
    for i, row in enumerate(rows):
        edges.extend(zip(row, row[1:]))
        if i:
            edges.extend(zip(row, rows[i-1]))

    bags = [set(left)]

    def exchange(row, previous, held):
        frontier = set(previous)
        for column, vertex in enumerate(row):
            frontier.add(vertex)
            bags.append(held | frontier)
            if previous:
                frontier.remove(previous[column])
                bags.append(held | frontier)

    previous = []
    for i in range(p-1, q-1, -1):
        exchange(rows[i], previous, set(left[:i+1]))
        previous = rows[i]
    bags.append(set(core + previous))
    for i in range(q-1, -1, -1):
        exchange(rows[i], previous, {row[0] for row in rows[:i+1]})
        previous = rows[i]

    occurrences = defaultdict(list)
    for index, bag in enumerate(bags):
        for v in bag:
            occurrences[v].append(index)
    assert set(occurrences) == set(left).union(*map(set, rows))
    assert all(indices[-1]-indices[0]+1 == len(indices)
               for indices in occurrences.values())
    for u, v in edges:
        u_indices, v_indices = occurrences[u], occurrences[v]
        assert max(u_indices[0], v_indices[0]) <= min(u_indices[-1], v_indices[-1])
    assert max(map(len, bags)) <= p+q-1


def check_lifted_bramble(p, q):
    """Build the graph with thin buffers and compute the exact hitting number."""
    w = p+q
    neighbors = defaultdict(set)

    def edge(u, v):
        neighbors[u].add(v)
        neighbors[v].add(u)

    def add_path(vertices):
        for u, v in zip(vertices, vertices[1:]):
            edge(u, v)

    grid = [[('grid', i, j) for j in range(2*q)] for i in range(2*q)]
    grid_columns = list(zip(*grid))
    for vertices in grid + grid_columns:
        add_path(vertices)

    ends, arms, guards = {}, {}, {}
    boundary = set()
    for side in ('L', 'R'):
        columns = [[(side, i, j) for i in range(p)] for j in range(w+2)]
        for col in columns:
            add_path(col)
        ends[side] = columns[0]
        guards[side] = list(map(set, columns[1:-1]))
        boundary.update(columns[-1])
        for arm in zip(*columns):
            add_path(arm)
            arms[arm[0]] = set(arm)

    local = []
    for i, row in enumerate(grid):
        side = 'L' if i % 2 else 'R'
        endpoint = ends[side][i//2]
        edge(endpoint, row[0] if side == 'L' else row[-1])
        for col in grid_columns:
            local.append(set(row).union(col, [endpoint]))
    for i in range(q, p):
        left, right = ends['L'][i], ends['R'][i]
        edge(left, right)
        local.append({left, right})

    lifts = set()
    for member in local:
        expanded = set(member)
        for terminal in member.intersection(arms):
            expanded.update(arms[terminal])
        lefts = guards['L'] if member.intersection(ends['L']) else [set()]
        rights = guards['R'] if member.intersection(ends['R']) else [set()]
        for left, right in product(lefts, rights):
            lifts.add(frozenset(expanded | left | right))
    lifts = sorted(lifts, key=len)
    masks = defaultdict(int)
    for i, member in enumerate(lifts):
        assert member & boundary
        start = next(iter(member))
        visited, pending = {start}, [start]
        while pending:
            for other in neighbors[pending.pop()] & (member-visited):
                visited.add(other)
                pending.append(other)
        assert visited == member
        neighborhood = set(member).union(*(neighbors[u] for u in member))
        assert all(neighborhood & other for other in lifts[i+1:])
        for u in member:
            masks[u] |= 1 << i

    # A vertex covering a subset of another vertex's members is redundant.
    ordered_masks = sorted(set(masks.values()), key=int.bit_count, reverse=True)
    maximal_masks = []
    for mask in ordered_masks:
        if all(mask & superset != mask for superset in maximal_masks):
            maximal_masks.append(mask)
    candidates = [tuple(mask for mask in maximal_masks if mask & (1 << i))
                  for i in range(len(lifts))]

    @lru_cache(None)
    def can_hit(uncovered, budget):
        if not uncovered:
            return True
        if not budget:
            return False
        first = (uncovered & -uncovered).bit_length()-1
        return any(can_hit(uncovered & ~mask, budget-1) for mask in candidates[first])

    all_sets = (1 << len(lifts)) - 1
    assert not can_hit(all_sets, w-1) and can_hit(all_sets, w)
    return p, q, len(lifts), w


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O so that verification assertions are active.')
    checked = 0
    for p in (5, 6, 8, 12, 16, 24, 36, 48):
        for q in range(2, p-1):
            for t in range(1+min(q-2, p-q-2)):
                check_decomposition(p, q, t)
                checked += 1
    for p in range(5, 251):
        assert sum(min(q-2, p-q-2) for q in range(2, p-1)) == (p-4)**2//4
    print('Short-tail path decompositions verified:', checked)
    print('Stage count identity verified for p = 5 through 250.')
    print('Buffered brambles (p, q, distinct members, exact hitting number):')
    for p, q in ((2, 1), (3, 1), (3, 2), (4, 2), (5, 3)):
        print(check_lifted_bramble(p, q))
