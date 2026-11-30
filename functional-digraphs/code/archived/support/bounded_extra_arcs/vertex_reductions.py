"""Exact branching excess, optionally weakly connected, by vertex search.

The theorem uses O_k(n^3) delay and O_k(n) words, including a finite
parameter-only kernel-root scan. Its computable 2^{O(k log(k+1))} factor is
not claimed to be practical as k grows.
"""
from itertools import combinations
from linear_sparse_canon import code, excess


def decode(key):
    """Decode the reconstructible unmarked sparse canonical code in O_k(n)."""
    count, components = key
    rows = []
    endpoints = [-1]*(2*count)
    for component in components:
        kind = component[0]
        stack = []
        roots = []
        at = 1
        while at < len(component):
            token = component[at]
            if token == 0:
                assert kind == 1 and not stack
                at += 1
            elif token == 1:
                color = component[at+1]-3
                v = len(rows)
                rows.append([])
                if stack:
                    rows[v].append(stack[-1])
                else:
                    roots.append(v)
                for bit in range(2*count):
                    if color >> bit & 1:
                        assert endpoints[bit] == -1
                        endpoints[bit] = v
                stack.append(v)
                at += 2
            elif token == 2:
                assert stack
                stack.pop()
                at += 1
            else:
                raise ValueError('Malformed sparse canonical code')
        assert not stack and roots
        if kind == 1:
            for i, root in enumerate(roots):
                rows[root].append(roots[(i+1) % len(roots)])
        else:
            assert kind == 0 and len(roots) == 1
    for i in range(count):
        source, target = endpoints[2*i:2*i+2]
        assert source >= 0 and target >= 0 and target not in rows[source]
        rows[source].append(target)
    # Every row has at most k+1 entries, so this costs O_k(n).
    return tuple(tuple(sorted(row)) for row in rows)


def normalize(rows):
    return decode(code(rows))


def weakly_connected(rows):
    if not rows:
        return False
    adjacent = [[] for _ in rows]
    for u, row in enumerate(rows):
        for v in row:
            adjacent[u].append(v)
            adjacent[v].append(u)
    seen = [False]*len(rows)
    seen[0] = True
    queue = [0]
    for u in queue:
        for v in adjacent[u]:
            if not seen[v]:
                seen[v] = True
                queue.append(v)
    return len(queue) == len(rows)


def reduction(rows, connected=False):
    """Choose a reduction; canonical invariance requires normalized rows.

    Whether a reduction exists is independent of normalization.
    Return (kind, vertex, predecessor, target), or None.
    """
    n = len(rows)
    if n == 0 or (connected and n == 1):
        return None
    indegree = [0]*n
    predecessor = [-1]*n
    for u, row in enumerate(rows):
        for v in row:
            indegree[v] += 1
            predecessor[v] = u
    if not connected:
        for v, row in enumerate(rows):
            if not row and indegree[v] == 0:
                return ('delete', v, -1, -1)
    best_leaf, best_length = None, -1
    for v, row in enumerate(rows):
        if indegree[v] == 0 and len(row) == 1:
            length = 1
            u = row[0]
            while indegree[u] == 1 and len(rows[u]) == 1:
                length += 1
                u = rows[u][0]
            if length > best_length:
                best_leaf, best_length = v, length
    if best_leaf is not None:
        return ('delete', best_leaf, -1, -1)
    if not connected:
        for v, row in enumerate(rows):
            if row == (v,) and indegree[v] == 1:
                return ('delete', v, -1, -1)
    for v, row in enumerate(rows):
        if not row and indegree[v] == 1:
            p = predecessor[v]
            if len(rows[p]) == 1:
                return ('delete', v, -1, -1)
    for v, row in enumerate(rows):
        if len(row) == 1 and indegree[v] == 1 and row[0] != v:
            p, w = predecessor[v], row[0]
            if w not in rows[p]:
                return ('suppress', v, p, w)
    return None


def apply_reduction(rows, operation):
    kind, removed, predecessor, target = operation
    answer = []
    for u, row in enumerate(rows):
        if u == removed:
            continue
        new_row = []
        for v in row:
            if v == removed:
                if kind == 'suppress' and u == predecessor:
                    v = target
                else:
                    continue
            new_row.append(v - (v > removed))
        answer.append(tuple(sorted(new_row)))
    return tuple(answer)


def parent_code(rows, connected=False):
    canonical = normalize(rows)
    operation = reduction(canonical, connected)
    if operation is None:
        return None
    return code(apply_reduction(canonical, operation))


def parent(rows, connected=False):
    key = parent_code(rows, connected)
    return None if key is None else decode(key)


def extensions(rows, connected=False):
    n = len(rows)
    if not connected:
        yield rows + ((),)
        yield rows + ((n,),)
    for target in range(n):
        yield rows + ((target,),)
    for source, row in enumerate(rows):
        if not row:
            yield rows[:source] + ((n,),) + rows[source+1:] + ((),)
    for source, row in enumerate(rows):
        for target in row:
            replaced = tuple(sorted(n if v == target else v for v in row))
            yield rows[:source] + (replaced,) + rows[source+1:] + ((target,),)


def child(rows, connected=False, after=None):
    target_key = code(rows)
    best_key = None
    for candidate in extensions(rows, connected):
        candidate_key = code(candidate)
        if after is not None and candidate_key <= after:
            continue
        if best_key is not None and candidate_key >= best_key:
            continue
        if parent_code(candidate, connected) == target_key:
            best_key = candidate_key
    return None if best_key is None else decode(best_key)


def first_at_size(root, target, connected=False):
    current = root
    while len(current) < target:
        current = child(current, connected)
        assert current is not None, 'The proven extension property failed'
    return current


def next_at_size(current, target, connected=False):
    while True:
        previous_key = code(current)
        ancestor = parent(current, connected)
        if ancestor is None:
            return None
        following = child(ancestor, connected, previous_key)
        if following is not None:
            return first_at_size(following, target, connected)
        current = ancestor


def kernel_roots(k, target, connected=False):
    """Finite parameter-only exhaustive scan, without a retained root set.

    The bound is 4k for k>0. Even modest k can be impractical. Tests may
    supply a separately independently certified complete root collection.
    """
    if k == 0:
        if connected:
            if target >= 1:
                yield ((),)
                yield ((0,),)
        else:
            yield ()
        return
    for n in range(1, min(4*k, target)+1):
        if n*(n-1) < k:
            continue
        for rows in labelled_exact(n, k):
            if connected and not weakly_connected(rows):
                continue
            if reduction(rows, connected) is not None:
                continue
            if normalize(rows) == rows:
                yield rows


def labelled_exact(n, k):
    """Kernel-only scan, O(k^2) word state for n<=4k.

    Recursion here is confined to the finite parameter preprocessing;
    the unbounded-size search and its leaf cursor use no ancestor stack.
    """
    prefix = []

    def visit(remaining):
        slots = n-len(prefix)
        if not slots:
            if remaining == 0:
                yield tuple(prefix)
            return
        if remaining > slots*max(0,n-1):
            return
        for degree in range(min(n,remaining+1)+1):
            cost = max(degree-1,0)
            if remaining-cost > (slots-1)*max(0,n-1):
                continue
            for row in combinations(range(n),degree):
                prefix.append(row)
                yield from visit(remaining-cost)
                prefix.pop()
    yield from visit(k)


def graphs(target, k, connected=False, roots=None):
    if target < 0 or k < 0:
        raise ValueError('Target size and excess must be nonnegative')
    if k > target*max(0, target-1) or (connected and target == 0):
        return
    root_source = kernel_roots(k, target, connected) if roots is None else roots
    for root in root_source:
        if len(root) > target:
            continue
        current = first_at_size(root, target, connected)
        while current is not None:
            yield current
            current = next_at_size(current, target, connected)
