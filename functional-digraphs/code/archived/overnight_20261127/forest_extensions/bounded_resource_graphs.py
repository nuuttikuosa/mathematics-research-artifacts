"""Linear-delay joint n,K,m,H enumeration with a maximum indegree bound.

Uses finite intervals of transient counts. No additional arbitrary common
pair predicate is claimed here. Every component output is exact DPT code.
"""
from resource_graphs import ResourceIterator, GlobalHeightIterator
from restricted_graphs import ConnectedIterator
from bounded_degree import BoundedConnectedIterator, BoundedForest, Capacities


def transient_capacity(n, degree, h):
    """min(n,D**h-1), using only O(log n)-bit integers and stopping at cap."""
    if degree <= 1 or h <= 0:
        return 0
    value = 1
    for _ in range(h):
        value = min(n + 1, value * min(degree, n + 1))
        if value == n + 1:
            break
    return value - 1


class BoundedCycleBoundIterator(BoundedConnectedIterator):
    """Connected n,k, depth <=h, indegree <=D, with no empty height blocks."""
    def __init__(self, n, k, h, degree):
        ConnectedIterator.__init__(self, n)
        self.k, self.degree, self.max_h = k, degree, min(h, n - k)
        self.next_h = 0
        self.done = not (n >= k >= 1 and h >= 0 and degree >= 1)
        if not self.done and n > k:
            if degree == 1:
                self.done = True
            else:
                capacities = Capacities(n, degree)
                self.next_h = max(1, capacities.minimum['A'][(n + k - 1) // k])
                self.done = self.next_h > self.max_h

    def _next_forest(self):
        if self.next_h > self.max_h:
            return None
        h = self.next_h
        self.next_h += 1
        return BoundedForest(self.n, self.k, h, self.degree)


class BoundedResourceIterator(ResourceIterator):
    """n vertices, K cyclic vertices, m components, maximum indegree D.

exact=False bounds every component depth by h; exact=True requires each
component depth to equal h. The empty graph is included at n=K=m=0.
"""
    def __init__(self, n, K, m, h, degree, exact=False):
        self.n, self.K, self.m, self.h, self.degree, self.exact = n, K, m, h, degree, exact
        self.baseline = h if exact else 0
        self.C = transient_capacity(max(0, n), degree, h)
        self.remainder = n - K
        self.started, self.value, self.groups = False, None, []
        self.p, self.weights, self.delta = None, [], []
        self.remaining_group = self.future_count = self.future_cycles = ()
        empty = n == K == m == 0 and h >= 0 and degree >= 0
        nonempty = (1 <= m <= K <= n and h >= 0 and degree >= 1 and
                    m * self.baseline <= self.remainder <= self.C * K)
        self.done = not (empty or nonempty)

    def _bounds(self, i, R):
        k, r = self.p[i], self.remaining_group[i]
        previous = self.delta[i - 1] if i and self.p[i - 1] == k else self.baseline
        upper_tail = self.C * ((r - 1) * k + self.future_cycles[i])
        lo = max(previous, self.baseline, R - upper_tail)
        hi = min(k * self.C, (R - self.future_count[i] * self.baseline) // r)
        return lo, hi

    def _fill(self, start, R):
        for i in range(start, len(self.p)):
            lo, hi = self._bounds(i, R)
            assert lo <= hi, ('empty transient suffix', self.p, i, R, lo, hi)
            self.delta[i] = lo
            R -= lo
        assert R == 0

    def _weights(self):
        m = len(self.p)
        suffix = [0] * (m + 1)
        for i in range(m - 1, -1, -1):
            suffix[i] = suffix[i + 1] + self.p[i]
        remaining, counts, cycles = [0] * m, [0] * m, [0] * m
        at = 0
        while at < m:
            end = at + 1
            while end < m and self.p[end] == self.p[at]:
                end += 1
            for i in range(at, end):
                remaining[i], counts[i], cycles[i] = end - i, m - end, suffix[end]
            at = end
        self.remaining_group, self.future_count, self.future_cycles = tuple(remaining), tuple(counts), tuple(cycles)
        self.delta = [0] * m
        self._fill(0, self.remainder)

    def _next_delta(self):
        R = 0
        for i in range(len(self.delta) - 1, -1, -1):
            R += self.delta[i]
            lo, hi = self._bounds(i, R)
            if self.delta[i] < hi:
                self.delta[i] += 1
                self._fill(i + 1, R - self.delta[i])
                return True
        return False

    def _new_group(self, i, k, multiplicity):
        first = (BoundedConnectedIterator(i, k, self.h, self.degree) if self.exact else
                 BoundedCycleBoundIterator(i, k, self.h, self.degree))
        assert next(first, None) is not None, ('empty component catalogue', i, k, self.h, self.degree, self.exact)
        return [first] + [first.clone() for _ in range(multiplicity - 1)]

    def _initialize_structure(self):
        types = []
        for k, t in zip(self.p, self.delta):
            i = k + t
            if types and types[-1][:2] == (i, k):
                old = types[-1]
                types[-1] = i, k, old[2] + 1
            else:
                types.append((i, k, 1))
        self.groups = [(i, k, self._new_group(i, k, count)) for i, k, count in types]


class BoundedGlobalResourceIterator(GlobalHeightIterator):
    """Exact n,K,m and global H, with maximum indegree <=D, O(n) delay."""
    def __init__(self, n, K, m, H, degree):
        self.n, self.K, self.m, self.H, self.degree, self.T = n, K, m, H, degree, n - K
        self.started, self.value, self.low, self.high, self.split = False, None, None, None, None
        self.C_high = transient_capacity(max(n, 0), degree, H)
        self.C_low = transient_capacity(max(n, 0), degree, H - 1)
        self.done = not (1 <= m <= K <= n and H >= 0 and degree >= 1 and
                         ((H == 0 and self.T == 0) or
                          (H > 0 and H <= self.T <= self.C_high * K)))
        self.delta_r = self.qmin = self.qmax = 0
        self.all_high = False
        if not self.done and H > 0:
            deficit = self.T - self.C_low * K
            if deficit > 0:
                difference = self.C_high - self.C_low
                assert difference > 0
                self.delta_r = (deficit + difference - 1) // difference
            self.qmin = max(1, self.delta_r - K + m)
            self.qmax = min(m - 1, self.T // H)
            self.all_high = m * H <= self.T
            assert self._first_for_q(1) is not None

    def _first_for_q(self, q):
        q = max(q, self.qmin)
        if q <= self.qmax:
            r = max(q, self.delta_r)
            X = max(q * self.H, self.T - self.C_low * (self.K - r))
            return q, r, r + X
        if self.all_high and q <= self.m:
            return self.m, self.K, self.n
        return None

    def _next_split(self):
        q, r, s = self.split
        if q == self.m:
            return None
        if s - r < min(self.T, self.C_high * r):
            return q, r, s + 1
        if r < self.K - (self.m - q):
            r += 1
            X = max(q * self.H, self.T - self.C_low * (self.K - r))
            return q, r, r + X
        return self._first_for_q(q + 1)

    def _initialize_split(self):
        q, r, s = self.split
        self.low = BoundedResourceIterator(self.n - s, self.K - r, self.m - q, self.H - 1, self.degree, False)
        self.high = BoundedResourceIterator(s, r, q, self.H, self.degree, True)
        assert next(self.low, None) is not None and next(self.high, None) is not None

    def __next__(self):
        if self.done:
            raise StopIteration
        if not self.started:
            self.started = True
            if self.H == 0:
                self.high = BoundedResourceIterator(self.n, self.K, self.m, 0, self.degree, True)
                next(self.high)
            else:
                self.split = self._first_for_q(1)
                self._initialize_split()
            return self._output()
        if next(self.high, None) is not None:
            return self._output()
        if self.H == 0:
            self.done = True
            raise StopIteration
        if next(self.low, None) is not None:
            q, r, s = self.split
            self.high = BoundedResourceIterator(s, r, q, self.H, self.degree, True)
            next(self.high)
            return self._output()
        self.split = self._next_split()
        if self.split is None:
            self.done = True
            raise StopIteration
        self._initialize_split()
        return self._output()
