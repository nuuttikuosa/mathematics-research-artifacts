"""O(n)-delay explicit degree-bounded forests and connected functional graphs.

The cycle-root mode A permits D-1 children at roots and D elsewhere.
The ordinary mode T permits D children everywhere. Capacity metadata is
immutable after construction and can be shared by clone() snapshots.
"""
from snapshot_forest import SnapshotForest
from bounded_degree_audit.bounded_classes import Capacities
from restricted_graphs import ConnectedIterator, GraphIterator
from fast_restricted_graphs import LinearNecklaceIterator
from dpt_linear_audit.dpt_linear import forest_alphabet
from indexed_partitions import MinimumPartIndex


class BoundedForest(SnapshotForest):
    def __init__(self, n, k, h, degree, mode='A', profile=False):
        self.n = n
        self.sizes, self.heights = [0] * n, [0] * n
        self.frames, self.free, self.stack = [], [], []
        self.profile, self.steps, self.peak_live, self.live = profile, 0, 0, 0
        self.degree = min(max(n, 1), max(degree, 1))
        self.capacities = Capacities(max(n, 1), self.degree)
        self.done = not (n >= 1 and degree >= 1 and k >= 1 and 0 <= h < n)
        if not self.done:
            self.done = not self.capacities.possible(n, k, 1, True, h, mode)
        self.root = None if self.done else self._seq(n, k, h, True, None, None, None, 0, mode, False)
        self.current, self.event = self.root, None

    def _seq(self, R, j, b, eta, previous, reference, ref_end, start, mode, at_most):
        return self._new(dict(kind='S', pc=0, R=R, j=j, b=b, eta=eta,
                             previous=previous, reference=reference, ref_end=ref_end,
                             start=start, mode=mode, at_most=at_most))

    def _tree(self, m, g, reference, start, mode):
        return self._new(dict(kind='T', pc=0, m=m, g=g, reference=reference,
                             start=start, mode=mode))

    def __next__(self):
        if self.done:
            raise StopIteration
        while True:
            if self.profile:
                self.steps += 1
            f = self.frames[self.current]
            pc = f['pc']
            if f['kind'] == 'T':
                if pc == 0:
                    start, m, g, ref = f['start'], f['m'], f['g'], f['reference']
                    self.sizes[start], self.heights[start] = m, g
                    if m == 1:
                        f['pc'] = 1
                        if self._return(True, ref is not None):
                            return self.sizes, self.heights
                    else:
                        f['first'] = True
                        slots = self.degree - (f['mode'] == 'A')
                        f['child'] = self._seq(m - 1, slots, g - 1, True, None,
                                              ref + 1 if ref is not None else None,
                                              ref + m if ref is not None else None,
                                              start + 1, 'T', True)
                        f['pc'] = 2
                        self._call(f['child'])
                elif pc == 1:
                    if self._return(False):
                        raise StopIteration
                elif pc == 2:
                    if self.event[0]:
                        equal = f['reference'] is not None and f['first']
                        f['first'], f['pc'] = False, 3
                        if self._return(True, equal):
                            return self.sizes, self.heights
                    elif self._return(False):
                        raise StopIteration
                else:
                    assert pc == 3
                    f['pc'] = 2
                    self._call(f['child'])
            else:
                if pc == 0:
                    if f['R'] == 0:
                        if (f['at_most'] or f['j'] == 0) and not f['eta']:
                            f['pc'] = 1
                            if self._return(True):
                                return self.sizes, self.heights
                        elif self._return(False):
                            raise StopIteration
                    elif f['j'] == 0:
                        if self._return(False):
                            raise StopIteration
                    else:
                        ref = f['reference']
                        f['tied'] = ref is not None
                        if f['tied']:
                            assert ref < f['ref_end']
                        bound = ref if f['tied'] else f['previous']
                        f['bound'] = bound
                        f['lower'] = (self.sizes[bound], self.heights[bound]) if bound is not None else (1, 0)
                        f['after'], f['pc'] = None, 2
                elif pc == 1:
                    if self._return(False):
                        raise StopIteration
                elif pc == 2:
                    choice = self.capacities.nextclass(f['R'], f['j'], f['b'], f['eta'],
                                                      f['lower'], f['after'], f['mode'], f['at_most'])
                    if choice is None:
                        if self._return(False):
                            raise StopIteration
                    else:
                        f['choice'] = choice
                        m, g = choice
                        tree_ref = f['bound'] if f['bound'] is not None and choice == f['lower'] else None
                        f['tree'] = self._tree(m, g, tree_ref, f['start'], f['mode'])
                        f['pc'] = 3
                        self._call(f['tree'])
                elif pc == 3:
                    if not self.event[0]:
                        f['after'], f['pc'] = f['choice'], 2
                    else:
                        m, g = f['choice']
                        ref = f['reference']
                        next_ref = ref + self.sizes[ref] if f['tied'] and self.event[1] else None
                        f['tail'] = self._seq(f['R'] - m, f['j'] - 1, f['b'],
                                             f['eta'] and g < f['b'], f['start'], next_ref,
                                             f['ref_end'], f['start'] + m, f['mode'], f['at_most'])
                        f['pc'] = 4
                        self._call(f['tail'])
                elif pc == 4:
                    if self.event[0]:
                        f['pc'] = 5
                        if self._return(True):
                            return self.sizes, self.heights
                    else:
                        f['pc'] = 3
                        self._call(f['tree'])
                else:
                    assert pc == 5
                    f['pc'] = 4
                    self._call(f['tail'])


class BoundedConnectedIterator(ConnectedIterator):
    """Exact n,k,h, maximum graph indegree D; exact DPT component outputs."""
    def __init__(self, n, k, h, degree):
        super().__init__(n)
        self.pair = n * n
        self.forest = BoundedForest(n, k, h, degree)
        self.done = self.forest.done

    def _alphabet(self, output):
        return forest_alphabet(output[0])

    def _necklaces(self, content):
        return LinearNecklaceIterator(content)


class IntervalPartIndex(MinimumPartIndex):
    """Linear preprocessing of the maximum-minimum index for parts in [L,U]."""
    def __init__(self, N, lower, upper, profile=False):
        self.N, self.profile, self.steps = N, profile, 0
        lower, upper = max(1, lower), min(N, upper)
        self.allowed = tuple(lower <= a <= upper for a in range(N + 1))
        M = [0] * (N + 1)
        M[0] = N + 1
        if lower <= upper:
            for R in range(1, N + 1):
                q = (R + upper - 1) // upper
                if q * lower <= R:
                    M[R] = R // q
        self.maximum_minimum = tuple(M)


class BoundedGraphIterator(GraphIterator):
    """Every component has exact common (k,h), all indegrees <= degree.

O(n) full delay and O(n) words. Components are exact DPT codes, listed in
the product iterator's canonical generation order within each size group.
"""
    def __init__(self, n, k, h, degree):
        if n < 0 or k < 1 or h < 0 or degree < 0:
            raise ValueError('Require n>=0, k>=1, h>=0, degree>=0')
        self.n, self.k, self.h, self.degree = n, k, h, degree
        self.partition, self.groups = None, []
        self.started, self.done, self.value = False, False, None
        lower, upper = 1, 0
        if degree >= 1 and k <= n:
            if h == 0:
                lower = upper = k
            elif degree >= 2 and h < n:
                capacities = Capacities(n, degree)
                lower, upper = k + h, min(n, k * capacities.cap['A'][h])
        self.index = IntervalPartIndex(n, lower, upper)

    def _new_connected(self, i):
        return BoundedConnectedIterator(i, self.k, self.h, self.degree)

    def _first_partition(self):
        return self.index.first(self.n)

    def _next_partition(self):
        return self.index.successor(self.partition)


class BoundedPairIndex:
    """Common P and maximum indegree: quadratic preprocessing, linear words.

For D>=2, mode-A capacity is min(N,D**h), and its saturation height H
has at most ceil(log2 N) positions. One low-height bitmask per row plus
its first accepted higher height supports first-feasible-pair queries.
The first-set-bit table has fewer than 2N entries and avoids assuming a
special constant-time bit-scan primitive.
"""
    def __init__(self, N, degree, P):
        if N < 1 or degree < 0:
            raise ValueError('Require N>=1, degree>=0')
        self.N, self.degree, self.P = N, degree, P
        capacities = Capacities(N, max(1, degree))
        self.minimum = tuple(capacities.minimum['A'])
        self.H = self.minimum[N] if degree >= 2 else 0
        zero = [False] * (N + 1)
        masks = [0] * (N + 1)
        first_high = [None] * (N + 1)
        difference = [0] * (N + 2)
        if degree >= 1:
            for k in range(1, N + 1):
                zero[k] = bool(P(k, 0))
                if zero[k]:
                    difference[k] += 1; difference[k + 1] -= 1
                if degree == 1:
                    continue
                for h in range(1, N - k + 1):
                    if P(k, h):
                        lower, upper = k + h, min(N, k * capacities.cap['A'][h])
                        difference[lower] += 1; difference[upper + 1] -= 1
                        if h <= self.H:
                            masks[k] |= 1 << (h - 1)
                        elif first_high[k] is None:
                            first_high[k] = h
        first_bit = [0] * (1 << self.H)
        for word in range(1, len(first_bit)):
            first_bit[word] = 0 if word & 1 else 1 + first_bit[word >> 1]
        self.zero, self.masks, self.first_high = tuple(zero), tuple(masks), tuple(first_high)
        self.first_bit = tuple(first_bit)
        active = 0; allowed = []
        for i in range(1, N + 1):
            active += difference[i]
            if active:
                allowed.append(i)
        self.partitions = MinimumPartIndex(N, allowed)

    def first_positive(self, size, k):
        if self.degree < 2 or k >= size:
            return None
        lower = max(1, self.minimum[(size + k - 1) // k])
        shifted = self.masks[k] >> (lower - 1)
        h = lower + self.first_bit[shifted] if shifted else self.first_high[k]
        return h if h is not None and h <= size - k else None


class IndexedBoundedConnectedIterator(BoundedConnectedIterator):
    """O(i) local delay with the shared BoundedPairIndex for sizes i<=N."""
    def __init__(self, i, index):
        if not 0 <= i <= index.N:
            raise ValueError('Component size exceeds index')
        ConnectedIterator.__init__(self, i, index.P)
        self.index, self.row, self.height = index, 1, None

    def _next_forest(self):
        while self.row <= self.n:
            k = self.row
            if self.height is None:
                if k == self.n and self.index.zero[k]:
                    self.row += 1
                    return BoundedForest(self.n, k, 0, self.index.degree)
                h = self.index.first_positive(self.n, k)
                if h is None:
                    self.row += 1
                    continue
                self.height = h + 1
                return BoundedForest(self.n, k, h, self.index.degree)
            while self.height <= self.n - k:
                h = self.height
                self.height += 1
                if self.P(k, h):
                    return BoundedForest(self.n, k, h, self.index.degree)
            self.row += 1
            self.height = None
        return None


class IndexedBoundedGraphIterator(GraphIterator):
    """O(n) delay after shared O(N^2) preprocessing for arbitrary common P."""
    def __init__(self, n, index):
        if not 0 <= n <= index.N:
            raise ValueError('Graph size exceeds index')
        self.n, self.index = n, index
        self.partition, self.groups = None, []
        self.started, self.done, self.value = False, False, None

    def _new_connected(self, i):
        return IndexedBoundedConnectedIterator(i, self.index)

    def _first_partition(self):
        return self.index.partitions.first(self.n)

    def _next_partition(self):
        return self.index.partitions.successor(self.partition)


class IndexedBoundedGlobalHeightIterator:
    """Arbitrary common P, indegree bound D, and exact global depth H.

Two shared indices cost O(n^2) preprocessing/O(n) words; local output
delay is O(n). Nonempty graphs only, since their maximum depth is defined.
"""
    def __init__(self, n, H, degree, P=lambda k, h: True):
        self.n, self.H, self.degree = n, H, degree
        self.a, self.started, self.value = -1, False, None
        self.low = self.high = self.low_index = self.high_index = None
        self.done = not (n >= 1 and 0 <= H < n and degree >= 0)
        if not self.done:
            self.high_index = BoundedPairIndex(n, degree, lambda k, h: P(k, h) and h == H)
            if H > 0:
                self.low_index = BoundedPairIndex(n, degree, lambda k, h: P(k, h) and h < H)

    def clone(self):
        result = object.__new__(type(self))
        result.__dict__ = self.__dict__.copy()
        result.low = None if self.low is None else self.low.clone()
        result.high = None if self.high is None else self.high.clone()
        return result

    def _next_split(self):
        for a in range(self.a + 1, self.n):
            if (self.low_index.partitions.maximum_minimum[a] > 0 and
                    self.high_index.partitions.maximum_minimum[self.n - a] > 0):
                self.a = a
                self.low = IndexedBoundedGraphIterator(a, self.low_index)
                self.high = IndexedBoundedGraphIterator(self.n - a, self.high_index)
                next(self.low); next(self.high)
                return True
        return False

    def _output(self):
        self.value = (self.low.value if self.low is not None else ()) + self.high.value
        return self.value

    def __iter__(self):
        return self

    def __next__(self):
        if self.done:
            raise StopIteration
        if not self.started:
            self.started = True
            if self.H == 0:
                self.high = IndexedBoundedGraphIterator(self.n, self.high_index)
                if next(self.high, None) is None:
                    self.done = True
                    raise StopIteration
            elif not self._next_split():
                self.done = True
                raise StopIteration
            return self._output()
        if next(self.high, None) is not None:
            return self._output()
        if self.H == 0:
            self.done = True
            raise StopIteration
        if next(self.low, None) is not None:
            self.high = IndexedBoundedGraphIterator(self.n - self.a, self.high_index)
            next(self.high)
            return self._output()
        if not self._next_split():
            self.done = True
            raise StopIteration
        return self._output()
