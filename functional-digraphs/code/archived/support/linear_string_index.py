"""Deterministic linear integer suffix indexing and constant-time LCP queries.

DC3: Karkkainen, Sanders and Burkhardt (JACM 2006), Section 3.
RMQ: Cartesian tree, Euler +/-1 depths, half-log microblocks and a sparse
table on block minima, as in Bender--Farach-Colton (LATIN 2000).

This is a separate Python implementation of those known algorithms, not a new
string-indexing result. Integer alphabet range must be O(text length). All
retained indices and bit masks fit O(log n)-bit words. No hash tables or
variable-length comparison sorting are used.
"""


def _radix(indices, text, offset, alphabet):
    counts = [0] * (alphabet + 1)
    for i in indices:
        counts[text[i + offset]] += 1
    total = 0
    for j, count in enumerate(counts):
        counts[j], total = total, total + count
    result = [0] * len(indices)
    for i in indices:
        letter = text[i + offset]
        result[counts[letter]] = i
        counts[letter] += 1
    return result


def _dc3(word, alphabet):
    n = len(word)
    if n < 3:
        if n < 2:
            return list(range(n))
        return [0, 1] if word[0] < word[1] else [1, 0]
    text = list(word) + [0, 0, 0]
    n0, n1, n2 = (n + 2) // 3, (n + 1) // 3, n // 3
    sampled_count = n0 + n2
    # At n == 1 mod 3, include one artificial zero triple. Its suffix is
    # skipped during the final merge, but its rank orders the final mod-0 one.
    positions = [i for i in range(n + n0 - n1) if i % 3]
    for offset in [2, 1, 0]:
        positions = _radix(positions, text, offset, alphabet)
    reduced = [0] * (sampled_count + 3)
    name = 0
    previous = None
    for i in positions:
        triple = text[i], text[i + 1], text[i + 2]
        if triple != previous:
            name += 1
            previous = triple
        reduced[i // 3 if i % 3 == 1 else i // 3 + n0] = name
    if name < sampled_count:
        sampled_order = _dc3(reduced[:sampled_count], name)
        for rank, i in enumerate(sampled_order, 1):
            reduced[i] = rank
    else:
        sampled_order = [0] * sampled_count
        for i in range(sampled_count):
            sampled_order[reduced[i] - 1] = i
    zeros = [3 * i for i in sampled_order if i < n0]
    zeros = _radix(zeros, text, 0, alphabet)
    result = []
    p, t = 0, n0 - n1
    while p < n0 and t < sampled_count:
        sample = sampled_order[t]
        if sample < n0:
            i = 3 * sample + 1
            j = zeros[p]
            before = (text[i], reduced[sample + n0]) <= (text[j], reduced[j // 3])
        else:
            i = 3 * (sample - n0) + 2
            j = zeros[p]
            before = (text[i], text[i + 1], reduced[sample - n0 + 1]) <= (text[j], text[j + 1], reduced[j // 3 + n0])
        if before:
            result.append(i)
            t += 1
        else:
            result.append(j)
            p += 1
    while t < sampled_count:
        sample = sampled_order[t]
        result.append(3 * sample + 1 if sample < n0 else 3 * (sample - n0) + 2)
        t += 1
    result.extend(zeros[p:])
    return result


def suffix_array(text):
    """All nonempty suffix starting indices; O(n+max(text)) for nonnegative ints."""
    if not text:
        return []
    if min(text) < 0:
        raise ValueError('DC3 expects nonnegative integer letters')
    # Strict positivity distinguishes actual zero symbols from padding.
    return _dc3([letter + 1 for letter in text], max(text) + 1)


class PlusMinusOneRMQ:
    """O(m) preprocessing/words, O(1) inclusive range argmin on +/-1 depths."""

    def __init__(self, depths):
        if not depths:
            raise ValueError('RMQ needs a nonempty array')
        self.depths = depths
        m = len(depths)
        self.block = b = max(1, (m.bit_length() - 1) // 2)
        # Universal local tables: 2^(b-1) b^2 = O(sqrt(m) log^2(m)) = O(m).
        self.micro = []
        for mask in range(1 << (b - 1)):
            local = [0] * b
            for j in range(1, b):
                local[j] = local[j - 1] + (1 if mask & (1 << (j - 1)) else -1)
            table = [0] * (b * b)
            for left in range(b):
                best = left
                for right in range(left, b):
                    if local[right] < local[best]:
                        best = right
                    table[left * b + right] = best
            self.micro.append(table)
        blocks = (m + b - 1) // b
        self.signatures = [0] * blocks
        minima = [0] * blocks
        for block in range(blocks):
            start, end = block * b, min(m, (block + 1) * b)
            mask, best = 0, start
            for i in range(start + 1, end):
                delta = depths[i] - depths[i - 1]
                if delta not in [-1, 1]:
                    raise ValueError('Depth steps must be +/-1')
                if delta == 1:
                    mask |= 1 << (i - start - 1)
                if depths[i] < depths[best]:
                    best = i
            self.signatures[block] = mask
            minima[block] = best
        self.logs = [0] * (blocks + 1)
        for i in range(2, blocks + 1):
            self.logs[i] = self.logs[i // 2] + 1
        self.sparse = [minima]
        span = 1
        while 2 * span <= blocks:
            previous = self.sparse[-1]
            row = [0] * (blocks - 2 * span + 1)
            for i in range(len(row)):
                a, c = previous[i], previous[i + span]
                row[i] = a if depths[a] <= depths[c] else c
            self.sparse.append(row)
            span *= 2

    def _inside(self, block, left, right):
        b = self.block
        return block * b + self.micro[self.signatures[block]][left * b + right]

    def argmin(self, left, right):
        b, depths = self.block, self.depths
        first, last = left // b, right // b
        if first == last:
            return self._inside(first, left % b, right % b)
        a = self._inside(first, left % b, b - 1)
        c = self._inside(last, 0, right % b)
        best = a if depths[a] <= depths[c] else c
        count = last - first - 1
        if count:
            exponent = self.logs[count]
            width = 1 << exponent
            row = self.sparse[exponent]
            a, c = row[first + 1], row[last - width]
            middle = a if depths[a] <= depths[c] else c
            if depths[middle] < depths[best]:
                best = middle
        return best


class RangeMinimum:
    """General static RMQ through a min-Cartesian tree and Euler +/-1 RMQ."""

    def __init__(self, values):
        if not values:
            raise ValueError('RMQ needs a nonempty array')
        self.values = values
        n = len(values)
        left, right = [-1] * n, [-1] * n
        stack = []
        for i, value in enumerate(values):
            removed = -1
            while stack and values[stack[-1]] > value:
                removed = stack.pop()
            if stack:
                right[stack[-1]] = i
            left[i] = removed
            stack.append(i)
        root = stack[0]
        first, euler, depths = [-1] * n, [], []
        stack = [(root, 0, False)]
        while stack:
            v, depth, returning = stack.pop()
            if first[v] < 0:
                first[v] = len(euler)
            euler.append(v)
            depths.append(depth)
            if not returning:
                if right[v] >= 0:
                    stack.append((v, depth, True))
                    stack.append((right[v], depth + 1, False))
                if left[v] >= 0:
                    stack.append((v, depth, True))
                    stack.append((left[v], depth + 1, False))
        self.first, self.euler = first, euler
        self.pm = PlusMinusOneRMQ(depths)

    def argmin(self, left, right):
        a, b = self.first[left], self.first[right]
        if a > b:
            a, b = b, a
        return self.euler[self.pm.argmin(a, b)]

    def minimum(self, left, right):
        return self.values[self.argmin(left, right)]


def suffix_index(text):
    """Compatibility backend: text's letters are positive; append a zero sentinel.

    Returns (inverse suffix ranks, common_prefix(i,j)); indices include the
    appended sentinel. Construction O(n) and each query O(1) on the word RAM.
    """
    word = list(text) + [0]
    n = len(word)
    sa = suffix_array(word)
    rank = [0] * n
    for r, i in enumerate(sa):
        rank[i] = r
    lcp = [0] * n
    common = 0
    for i in range(n):
        r = rank[i]
        if r == 0:
            common = 0
            continue
        j = sa[r - 1]
        while i + common < n and j + common < n and word[i + common] == word[j + common]:
            common += 1
        lcp[r] = common
        if common:
            common -= 1
    rmq = RangeMinimum(lcp)

    def common_prefix(i, j):
        if i == j:
            return n - i
        left, right = rank[i], rank[j]
        if left > right:
            left, right = right, left
        return rmq.minimum(left + 1, right)

    return rank, common_prefix
