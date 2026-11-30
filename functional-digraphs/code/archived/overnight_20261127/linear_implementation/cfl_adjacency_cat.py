"""Post-freeze research implementation: CFL rotation orbits with actual targets.

The proof and independent audits accompany this implementation. A callback sees
the same owned mutable target array at every visit; copying/printing it is
observer work. Diagnostic counters are optional and excluded from production
space bounds, since their Python integer values can grow with the output count.

The row iterator groups ordered words by their unordered forest and necklace.
All trees in a forest keep their physical vertex blocks. Only cycle-root arcs
change during its necklace/rotation traversal. The rotation core reports a
marked closing edge, allowing repetitions to be lifted without relabelling.
"""

from pathlib import Path
from functools import partial
import sys

from cfl_all_functional_cat import BHTree, _next_partition, _work
from fixed_content_linear import successor, Work
from rotation_wiring import RotationWiring

_sparse_directory = str(Path(__file__).resolve().parents[1] / 'bounded_extra_arcs')
if _sparse_directory not in sys.path:
    sys.path.insert(0, _sparse_directory)
from linear_sparse_canon import lexicographic_order


def _write_row_root(targets, roots, offset, weight, repeats, stats,
                    source_slot, target_slot, wrap):
    """The callback owns data only, so it cannot form a row/cursor cycle."""
    source = roots[source_slot]
    target = roots[target_slot]
    for copy in range(repeats):
        target_copy = (copy + 1) % repeats if wrap else copy
        targets[offset + copy * weight + source] = (
            offset + target_copy * weight + target)
        _work(stats, 'root_target_writes')


class RotationRow:
    """One positive-weight row, expanded `repeats` times into a shared array."""

    def __init__(self, weight, repeats, targets, offset=0, stats=None,
                 necklace_work=None):
        if weight < 1 or repeats < 1:
            raise ValueError('Row weight and repetition must be positive')
        self.weight = weight
        self.repeats = repeats
        self.targets = targets
        self.offset = offset
        self.stats = stats
        self.necklace_work = necklace_work
        # Removing its auxiliary root gives every unordered rooted forest once.
        self.forest = BHTree(weight + 1, stats)
        self._build_forest()

    def _build_forest(self):
        m = self.weight
        roots = []
        for vertex in range(2, m + 2):
            parent = self.forest.parent[vertex]
            if parent == 1:
                roots.append(vertex)
            else:
                for copy in range(self.repeats):
                    block = self.offset + copy * m
                    self.targets[block + vertex - 2] = block + parent - 2
                    _work(self.stats, 'internal_target_writes')
        signatures = []
        for index, begin in enumerate(roots):
            end = roots[index + 1] if index + 1 < len(roots) else m + 2
            signatures.append((end - begin,) + tuple(
                self.forest.level[v] - 1 for v in range(begin, end)))
        order = lexicographic_order(signatures, m + 1)
        self.root_groups = []
        self.symbols = []
        previous = None
        for index in order:
            signature = signatures[index]
            if previous is None or signature != previous:
                self.root_groups.append([])
                self.symbols.append(signature[1:])
                previous = signature
            self.root_groups[-1].append(roots[index] - 2)
        self.content = tuple(len(group) for group in self.root_groups)
        _work(self.stats, 'forest_preprocessing_cells', m + len(roots))
        _work(self.stats, 'forest_blocks')
        first = tuple(symbol for symbol, count in enumerate(self.content)
                      for _ in range(count))
        self._build_necklace(first)

    def _build_necklace(self, word):
        self.word = word
        used = [0] * len(self.root_groups)
        self.root_slots = []
        for symbol in word:
            self.root_slots.append(self.root_groups[symbol][used[symbol]])
            used[symbol] += 1
        _work(self.stats, 'necklace_initialization_cells', len(word))
        _work(self.stats, 'necklace_blocks')
        writer = partial(_write_row_root, self.targets, self.root_slots,
                         self.offset, self.weight, self.repeats, self.stats)
        self.rotation = RotationWiring(word, writer, stats=self.stats)

    def reset(self):
        self.forest.reset()
        self._build_forest()

    def advance(self):
        if self.rotation.advance():
            return True
        following = successor(self.word, self.necklace_work)
        if following is not None:
            self._build_necklace(following)
            return True
        if self.forest.advance():
            self._build_forest()
            return True
        return False

    def snapshot_word(self):
        """Explicit observer copy, never used by the production traversal."""
        cut = self.rotation.cut
        rotated = self.word[cut:] + self.word[:cut]
        return tuple(self.symbols[symbol] for symbol in rotated)


class AdjacencyState:
    """Owned or externally shared target array and outer-partition row iterators."""

    def __init__(self, n, stats=None, *, targets=None, offset=0):
        if n < 0:
            raise ValueError('Vertex count must be nonnegative')
        if offset < 0:
            raise ValueError('Target offset must be nonnegative')
        if targets is None:
            if offset:
                raise ValueError('A nonzero offset requires an external target array')
            targets = [0] * n
        elif len(targets) < offset + n:
            raise ValueError('External target array is too short')
        self.n = n
        self.offset = offset
        self.stats = stats
        self.necklace_work = Work() if stats is not None else None
        self.targets = targets
        self.parts = [1] * n
        self.ended = False
        self._build_rows()

    def _build_rows(self):
        self.rows = []
        self.active = []
        i = 0
        offset = self.offset
        while i < len(self.parts):
            repeats = self.parts[i]
            j = i + 1
            while j < len(self.parts) and self.parts[j] == repeats:
                j += 1
            weight = j - i
            if weight >= 2:
                self.active.append(len(self.rows))
            self.rows.append(RotationRow(weight, repeats, self.targets, offset,
                                         self.stats, self.necklace_work))
            offset += repeats * weight
            i = j
        _work(self.stats, 'outer_preprocessing_cells', self.n + 1)
        _work(self.stats, 'outer_blocks')

    def advance(self):
        if self.ended:
            return False
        for index in reversed(self.active):
            _work(self.stats, 'row_carries')
            row = self.rows[index]
            if row.advance():
                return True
            row.reset()
        parts = _next_partition(self.parts)
        _work(self.stats, 'outer_preprocessing_cells', self.n + 1)
        if parts is None:
            self.ended = True
            return False
        self.parts = parts
        self._build_rows()
        return True

    def snapshot_code(self):
        """Explicit CFL row-code copy for independent verification only."""
        return tuple((row.repeats, row.snapshot_word()) for row in self.rows)


def generate(n, visit, stats=None):
    """Visit every class through one mutable ordinary target array."""
    state = AdjacencyState(n, stats)
    while True:
        _work(stats, 'outputs')
        visit(state.targets)
        if not state.advance():
            return stats
