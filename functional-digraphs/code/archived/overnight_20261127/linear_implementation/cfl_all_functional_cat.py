"""All functional graph classes as mutable CFL row-word encodings.

generate(n, visit, stats=None) has O(n+F_n) total word-RAM work and O(n)
space, with O(n) worst-case encoding delay. Its callback receives one owned,
ephemeral CFLState. No full tree/graph is copied per notification.

Rows are (r, ordered_forest) with positive weight m_r and sum r*m_r=n.
The nonincreasing Lyndon factorization of row W_r turns each factor L into
the cycle L**r. Tree letters use the fixed order (size, canonical BH levels).
decode(state) explicitly materializes the ordinary target array in O(n) work;
that observer cost is separate from CAT generation. Diagnostics are optional
and use growing Python integers only when stats is supplied.
"""


def _work(stats, key, amount=1):
    if stats is not None:
        stats[key] = stats.get(key, 0) + amount


class BHTree:
    """Beyer--Hedetniemi mutable canonical rooted-tree level sequence.

Indices 1..size hold vertices, level[1]=1, parent[1]=0. Maintained parent
indices remove the backwards search for the copied suffix's predecessor.
"""
    __slots__ = ('size', 'level', 'parent', 'stats')

    def __init__(self, size, stats=None):
        self.size = size
        self.stats = stats
        self.level = [0] * (size + 1)
        self.parent = [0] * (size + 1)
        _work(stats, 'allocation_cells', 2 * (size + 1))
        self.reset()

    def reset(self):
        for i in range(1, self.size + 1):
            self.level[i] = i
            self.parent[i] = i - 1
            _work(self.stats, 'tree_reset_cells', 2)

    def advance(self):
        p = self.size
        while p > 1 and self.level[p] == 2:
            p -= 1
            _work(self.stats, 'tree_scan')
        _work(self.stats, 'tree_scan')
        if p == 1:
            return False
        q = self.parent[p]
        distance = p - q
        for i in range(p, self.size + 1):
            self.level[i] = self.level[i - distance]
            old_parent = self.parent[i - distance]
            self.parent[i] = old_parent if old_parent < q else old_parent + distance
            _work(self.stats, 'tree_suffix_cells', 2)
        return True


class OrderedForest:
    """All ordered words of canonical rooted trees of total weight m."""
    __slots__ = ('weight', 'cuts', 'trees', 'active', 'stats')

    def __init__(self, weight, stats=None):
        if weight < 1:
            raise ValueError('ordered-forest weight must be positive')
        self.weight = weight
        self.stats = stats
        self.reset()

    def reset(self):
        self.cuts = [False] * (self.weight - 1)
        _work(self.stats, 'composition_cells', self.weight)
        self._build_trees()

    def _build_trees(self):
        self.trees = []
        self.active = []
        start = 0
        for end in range(1, self.weight + 1):
            _work(self.stats, 'composition_cells')
            if end == self.weight or self.cuts[end - 1]:
                size = end - start
                if size >= 3:
                    self.active.append(len(self.trees))
                self.trees.append(BHTree(size, self.stats))
                start = end
        _work(self.stats, 'composition_blocks')

    def advance(self):
        # Sizes 1 and 2 have a single tree and are absent from the carry list.
        for index in reversed(self.active):
            _work(self.stats, 'tree_carries')
            tree = self.trees[index]
            if tree.advance():
                return True
            tree.reset()
        bit = len(self.cuts) - 1
        while bit >= 0 and self.cuts[bit]:
            self.cuts[bit] = False
            bit -= 1
            _work(self.stats, 'composition_cells')
        if bit < 0:
            return False
        self.cuts[bit] = True
        _work(self.stats, 'composition_cells')
        self._build_trees()
        return True


def _next_partition(parts):
    """Ascending integer partitions, O(n) work including copied suffix."""
    if len(parts) <= 1:
        return None
    total = parts[-2] + parts[-1]
    lower = parts[-2] + 1
    if 0 < total - lower < lower:
        lower = total
    quotient, remainder = divmod(total, lower)
    suffix = ([lower] * quotient if not remainder else
              [lower] * (quotient - 1) + [lower + remainder])
    return parts[:-2] + suffix


class CFLState:
    """Owned mutable row words; retaining a result requires an explicit copy."""
    __slots__ = ('n', 'parts', 'rows', 'active', 'stats', 'ended')

    def __init__(self, n, stats=None):
        if n < 0:
            raise ValueError('n must be nonnegative')
        self.n = n
        self.stats = stats
        self.parts = [1] * n
        self.ended = False
        self._build_rows()

    def _build_rows(self):
        self.rows = []
        self.active = []
        i = 0
        while i < len(self.parts):
            r = self.parts[i]
            j = i + 1
            while j < len(self.parts) and self.parts[j] == r:
                j += 1
                _work(self.stats, 'partition_cells')
            weight = j - i
            if weight >= 2:
                self.active.append(len(self.rows))
            self.rows.append((r, OrderedForest(weight, self.stats)))
            i = j
        _work(self.stats, 'partition_cells', self.n + 1)
        _work(self.stats, 'partition_blocks')

    def advance(self):
        if self.ended:
            return False
        # Weight 1 has one ordered forest and is absent from this carry list.
        for index in reversed(self.active):
            _work(self.stats, 'forest_carries')
            forest = self.rows[index][1]
            if forest.advance():
                return True
            forest.reset()
        parts = _next_partition(self.parts)
        _work(self.stats, 'partition_cells', self.n + 1)
        if parts is None:
            self.ended = True
            return False
        self.parts = parts
        self._build_rows()
        return True


def generate(n, visit, stats=None):
    """Notify once per class, including the empty function at n=0."""
    state = CFLState(n, stats)
    while True:
        _work(stats, 'outputs')
        visit(state)
        if not state.advance():
            return stats


def snapshot(state):
    """Explicit O(n) copy for observers/tests; never called by generate."""
    return tuple((r, tuple(tuple(tree.level[1:]) for tree in forest.trees))
                 for r, forest in state.rows)


def _lyndon_ranges(word):
    """Duval factorization of a dense integer word into nonincreasing factors."""
    i = 0
    while i < len(word):
        j, k = i + 1, i
        while j < len(word) and word[k] <= word[j]:
            k = i if word[k] < word[j] else k + 1
            j += 1
        period = j - k
        while i <= k:
            yield i, i + period
            i += period


def decode(state):
    """Linear-time explicit ordinary target-array observer.

The known linear variable-length integer-string sorter assigns tree letters
their fixed global (size, BH level-word) order. It does not compare large trees
at every Duval step. The output labels are determined by the row/factor order.
"""
    if state.n == 0:
        return []
    from pathlib import Path
    import sys
    base = Path(__file__).resolve().parents[1]
    directory = str(base / 'bounded_extra_arcs')
    if directory not in sys.path:
        sys.path.insert(0, directory)
    from linear_sparse_canon import lexicographic_order
    trees = [tree for _, forest in state.rows for tree in forest.trees]
    signatures = [(tree.size,) + tuple(tree.level[1:]) for tree in trees]
    order = lexicographic_order(signatures, state.n + 1)
    rank = [0] * len(trees)
    current = -1
    previous = None
    for index in order:
        if previous is None or signatures[index] != previous:
            current += 1
        rank[index] = current
        previous = signatures[index]
    targets = []
    offset = 0
    for repeats, forest in state.rows:
        word = rank[offset:offset + len(forest.trees)]
        for begin, end in _lyndon_ranges(word):
            roots = []
            for _ in range(repeats):
                for index in range(begin, end):
                    tree = forest.trees[index]
                    root = len(targets)
                    roots.append(root)
                    targets.append(root)
                    for v in range(2, tree.size + 1):
                        targets.append(root + tree.parent[v] - 1)
            for j, root in enumerate(roots):
                targets[root] = roots[(j + 1) % len(roots)]
        offset += len(forest.trees)
    assert len(targets) == state.n
    return targets
