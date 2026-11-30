"""Sparse, iterative canonical codes for digraphs of bounded branching excess.

No claim of a new graph canonization paradigm.  The point of this module is
to implement the linear-workspace representation used in the accompanying
proof.  All graph rows are tuples of neighbours, never n-bit adjacency rows.
"""
from itertools import product, permutations


def least_rotation(word):
    n = len(word)
    if n < 2:
        return tuple(word)
    i, j, offset = 0, 1, 0
    while i < n and j < n and offset < n:
        a, b = word[(i + offset) % n], word[(j + offset) % n]
        if a == b:
            offset += 1
            continue
        if a > b:
            i += offset + 1
            if i == j:
                i += 1
        else:
            j += offset + 1
            if i == j:
                j += 1
        offset = 0
    start = min(i, j)
    return tuple(word[start:]) + tuple(word[:start])


def partial_code(successor, colors):
    """Complete invariant of a vertex-coloured partial functional digraph.

    Time O(n^2), working words O(n), for fixed-width colours.  Child words
    are streamed during comparisons; whole subtree words are never cached.
    """
    n = len(successor)
    indegree = [0] * n
    for v in successor:
        if v >= 0:
            indegree[v] += 1
    queue = [v for v in range(n) if indegree[v] == 0]
    head = 0
    while head < len(queue):
        u = queue[head]
        head += 1
        v = successor[u]
        if v >= 0:
            indegree[v] -= 1
            if indegree[v] == 0:
                queue.append(v)
    cycle = [d > 0 for d in indegree]
    children = [[] for _ in range(n)]
    for u, v in enumerate(successor):
        if v >= 0 and not cycle[u]:
            children[v].append(u)

    def tree_tokens(root):
        # A node contributes opening token 1, colour+3, and closing token 2.
        # The stack contains node events (nonnegative) and close events (-1).
        stack = [root]
        while stack:
            v = stack.pop()
            if v < 0:
                yield 2
            else:
                yield 1
                yield colors[v] + 3
                stack.append(-1)
                stack.extend(reversed(children[v]))

    def compare(a, b):
        # Two complete balanced tree words cannot be proper prefixes.
        aa, bb = tree_tokens(a), tree_tokens(b)
        while True:
            x, y = next(aa, None), next(bb, None)
            if x != y:
                return -1 if x < y else 1
            if x is None:
                return 0

    # A removed vertex precedes its parent; cycle roots come last.
    for v in queue + [u for u in range(n) if cycle[u]]:
        row = children[v]
        for i in range(1, len(row)):
            a, j = row[i], i
            while j and compare(a, row[j - 1]) < 0:
                row[j] = row[j - 1]
                j -= 1
            row[j] = a

    components = []
    for root, v in enumerate(successor):
        if v < 0:
            components.append((0,) + tuple(tree_tokens(root)))
    seen = [False] * n
    for root in range(n):
        if not cycle[root] or seen[root]:
            continue
        word = []
        v = root
        while not seen[v]:
            seen[v] = True
            # Zero occurs only at cycle-tree boundaries, so the least token
            # rotation is automatically an allowed rotation of whole trees.
            word.append(0)
            word.extend(tree_tokens(v))
            v = successor[v]
        components.append((1,) + least_rotation(word))
    # Insertion sorting admits a direct weighted O(n^2) comparison bound.
    for i in range(1, len(components)):
        component, j = components[i], i
        while j and component < components[j - 1]:
            components[j] = components[j - 1]
            j -= 1
        components[j] = component
    return tuple(components)


def excess(rows):
    return sum(max(len(row) - 1, 0) for row in rows)


def code(rows, marked=None):
    """O_k(n^2)-time/O_k(n)-word complete invariant, optionally arc-marked."""
    n = len(rows)
    best = None
    for spine in product(*(row or (-1,) for row in rows)):
        extra = [(u, v) for u, row in enumerate(rows) for v in row
                 if spine[u] != v]
        count = len(extra)
        for ordering in permutations(extra):
            colors = [0] * n
            for i, (u, v) in enumerate(ordering):
                colors[u] |= 1 << (2 * i)
                colors[v] |= 1 << (2 * i + 1)
            if marked is not None:
                u, v = marked
                colors[u] |= 1 << (2 * count)
                colors[v] |= 1 << (2 * count + 1)
            candidate = (count, partial_code(spine, colors))
            if best is None or candidate < best:
                best = candidate
    return best


def remove_arc(rows, arc):
    u, v = arc
    result = list(rows)
    result[u] = tuple(x for x in rows[u] if x != v)
    return tuple(result)


def add_arc(rows, arc):
    u, v = arc
    result = list(rows)
    result[u] = rows[u] + (v,)
    return tuple(result)


def parent(rows):
    best_arc = None
    best_code = None
    for u, row in enumerate(rows):
        if len(row) < 2:
            continue
        for v in row:
            candidate = code(rows, (u, v))
            if best_code is None or candidate < best_code:
                best_code, best_arc = candidate, (u, v)
    return None if best_arc is None else remove_arc(rows, best_arc)


def child(rows, cap, after=None):
    """First/next child in code order, O_k(n^4) time and O_k(n) words."""
    if excess(rows) >= cap:
        return None
    target, best_code, best = code(rows), None, None
    for u, row in enumerate(rows):
        if not row:
            continue
        for v in range(len(rows)):
            if v in row:
                continue
            candidate = add_arc(rows, (u, v))
            candidate_code = code(candidate)
            if after is not None and candidate_code <= after:
                continue
            if best_code is not None and candidate_code >= best_code:
                continue
            if code(parent(candidate)) == target:
                best, best_code = candidate, candidate_code
    return best


def successor(rows, cap):
    """Stateless alternating-output successor within one parent tree."""
    phase = 'after_entry' if excess(rows) % 2 == 0 else 'after_exit'
    while True:
        if phase == 'after_entry':
            nxt = child(rows, cap)
            if nxt is None:
                phase = 'exit'
            else:
                rows, phase = nxt, 'entry'
        elif phase == 'after_exit':
            previous_code = code(rows)
            par = parent(rows)
            if par is None:
                return None
            nxt = child(par, cap, previous_code)
            if nxt is None:
                rows, phase = par, 'exit'
            else:
                rows, phase = nxt, 'entry'
        elif phase == 'entry':
            if excess(rows) % 2 == 0:
                return rows
            phase = 'after_entry'
        else:
            if excess(rows) % 2:
                return rows
            phase = 'after_exit'
