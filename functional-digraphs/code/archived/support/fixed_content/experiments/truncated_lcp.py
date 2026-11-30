"""Constant-workspace LCP threshold for a canonical necklace.

The returned threshold is capped at its first descent d.  This is exactly
the information needed for all ordinary inverse children, whose indices
are strictly smaller than d.  Input symbols are only compared.
"""


def truncated_lcp(word, descent, counters=None):
    n = len(word)
    if descent == n - 1:
        return 0
    best = 0
    start = descent + 1
    while start < n:
        length = 0
        while length < descent and start + length < n:
            if counters is not None:
                counters[0] += 1
            if word[length] != word[start + length]:
                break
            length += 1
        if length > best:
            best = length
        if best == descent:
            return best
        start += max(1, length)
    return best
