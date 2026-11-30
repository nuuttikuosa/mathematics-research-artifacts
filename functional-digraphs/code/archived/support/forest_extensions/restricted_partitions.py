"""Lexicographic successor for partitions with parts in S.

Worst-case O(n^2) time per first/successor operation, O(n) working space.
No table indexed by (remainder, minimum part) is retained.
"""

def first_partition(n, allowed, lower=1):
    """Lexicographically smallest nondecreasing S-partition, or None."""
    if n < 0:
        return None
    choices = sorted(s for s in allowed if lower <= s <= n)
    first = [None] * (n + 1)
    first[0] = 0
    for total in range(1, n + 1):
        for s in choices:
            if s > total:
                break
            if first[total-s] is not None:
                first[total] = s
                break
    if first[n] is None:
        return None
    result = []
    while n:
        s = first[n]
        result.append(s)
        n -= s
    assert result == sorted(result)
    return tuple(result)


def next_partition(p, allowed):
    """Return the next lexicographic S-partition with sum(p), or None."""
    n = sum(p)
    tails = [0] * len(p)
    running = 0
    for i in range(len(p)-1, -1, -1):
        running += p[i]
        tails[i] = running
    reachable = [False] * (n+1)
    reachable[0] = True
    best_i = -1
    best_s = None
    for s in sorted((s for s in allowed if 1 <= s <= n), reverse=True):
        for total in range(s, n+1):
            reachable[total] |= reachable[total-s]
        # All pivots are tested using the SAME DP for this threshold s.
        for i, old in enumerate(p):
            if s > old and s <= tails[i] and reachable[tails[i]-s]:
                if i > best_i or (i == best_i and s < best_s):
                    best_i, best_s = i, s
    if best_i == -1:
        return None
    tail = first_partition(tails[best_i]-best_s, allowed, best_s)
    assert tail is not None
    return p[:best_i] + (best_s,) + tail


def partitions(n, allowed):
    p = first_partition(n, allowed)
    while p is not None:
        yield p
        p = next_partition(p, allowed)


def allowed_component_sizes(n, pairs):
    """Feasibility for a common set of allowed (cycle length, max depth) pairs."""
    singles = {k for k, h in pairs if h == 0 and 1 <= k <= n}
    threshold = min((k+h for k, h in pairs if k >= 1 and h >= 1), default=n+1)
    return singles | set(range(threshold, n+1))
