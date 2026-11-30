"""Linear-delay, linear-working-space enumeration of functional digraphs.

This implements Section 3 of functional_digraphs_note.tex, with its
two-trivial-tree child interval sharpened to q=max(ceil(r/2), M+1).

The production implementation uses no sorting, hashing, recursion, catalogue
of trees, ancestor stack, or list of children. All codes are immutable tuples.
Every expensive call performs a constant number of linear scans/copies of
the current O(n)-word code. See COSTS.txt for the RAM-model accounting.

The output of connected(n) is a tuple of tree-code tuples. Every tree code
contains its n_v subtree sizes in sorted preorder, as in DPT. Every emitted
component is already the least rotation, under lexicographic tree-code order.

Python integers representing graph data are bounded by n. Complexity claims
refer to O(log n)-bit word RAM operations, not arbitrary-precision bit cost.
Retaining previously emitted immutable outputs is the caller's output storage.

Functions accepting a Component assume a valid canonical DPT code. A supplied
"after" argument must be an actual child of its parent, and restricted
successor/predecessor inputs must satisfy the same Bounds object. Validating
arbitrary malformed input is outside these low-level iterator APIs.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Iterator, Optional

Tree = tuple[int, ...]
Component = tuple[Tree, ...]
TRIVIAL: Tree = (1,)


@dataclass(frozen=True, slots=True)
class Summary:
    vertices: int
    cycle: int
    depth: int
    largest_tree: int
    branching: int
    branch_vertices: int


@dataclass(frozen=True, slots=True)
class Bounds:
    """Parent-closed restrictions on the multiset of attached rooted trees.

    Branching counts tree children; it does NOT count the incoming cycle arc.
    All limits are uniform across connected components of an arbitrary graph.
    """
    min_cycle: int = 1
    max_depth: Optional[int] = None
    max_tree_size: Optional[int] = None
    max_branching: Optional[int] = None
    max_branch_vertices: Optional[int] = None

    def __post_init__(self) -> None:
        if self.min_cycle < 1:
            raise ValueError('min_cycle must be positive')
        if self.max_tree_size is not None and self.max_tree_size < 1:
            raise ValueError('max_tree_size must be positive')
        for bound in (self.max_depth, self.max_branching, self.max_branch_vertices):
            if bound is not None and bound < 0:
                raise ValueError('Depth and branching upper bounds must be nonnegative')

    def accepts(self, info: Summary) -> bool:
        return (info.cycle >= self.min_cycle
                and (self.max_depth is None or info.depth <= self.max_depth)
                and (self.max_tree_size is None or info.largest_tree <= self.max_tree_size)
                and (self.max_branching is None or info.branching <= self.max_branching)
                and (self.max_branch_vertices is None or info.branch_vertices <= self.max_branch_vertices))


@dataclass(slots=True)
class Work:
    """Optional accounting of scans and copies; not a wall-clock benchmark."""
    scans: int = 0
    copies: int = 0
    rotation_calls: int = 0
    candidate_calls: int = 0
    child_queries: int = 0
    parent_queries: int = 0

    @property
    def units(self) -> int:
        return self.scans + self.copies


def _scan(work: Optional[Work], count: int = 1) -> None:
    if work is not None:
        work.scans += count


def _copy(work: Optional[Work], count: int) -> None:
    if work is not None:
        work.copies += count


def vertex_count(component: Component, work: Optional[Work] = None) -> int:
    result = 0
    for tree in component:
        result += len(tree)
        _scan(work)
    return result


def summarize(component: Component, work: Optional[Work] = None) -> Summary:
    """One iterative preorder scan, O(n) time and O(height)<=O(n) space."""
    vertices = depth = largest_tree = branching = branch_vertices = 0
    for tree in component:
        vertices += len(tree)
        largest_tree = max(largest_tree, len(tree))
        ends: list[int] = []
        child_counts: list[int] = []
        for pos, subtree_size in enumerate(tree):
            _scan(work)
            while ends and pos >= ends[-1]:
                ends.pop()
                child_counts.pop()
                _scan(work)
            depth = max(depth, len(ends))
            if child_counts:
                child_counts[-1] += 1
                branching = max(branching, child_counts[-1])
                if child_counts[-1] == 2:
                    branch_vertices += 1
            ends.append(pos + subtree_size)
            child_counts.append(0)
            _copy(work, 2)
    return Summary(vertices, len(component), depth, largest_tree, branching, branch_vertices)


def _trivial_merge_summary(info: Summary) -> Summary:
    return Summary(info.vertices, info.cycle - 1, max(info.depth, 1),
                   max(info.largest_tree, 2), max(info.branching, 1), info.branch_vertices)


def leading_trivial(component: Component, work: Optional[Work] = None) -> int:
    result = 0
    for tree in component:
        _scan(work)
        if tree[0] != 1:
            break
        result += 1
    return result


def _maximum_trivial_run(component: Component, start: int,
                         work: Optional[Work]) -> int:
    longest = run = 0
    # Deliberately index the existing tuple: no component[start:] suffix copy.
    for pos in range(start, len(component)):
        _scan(work)
        run = run + 1 if component[pos][0] == 1 else 0
        if run > longest:
            longest = run
    return longest


def _compare_ranges(a: Tree, start_a: int, length_a: int,
                    b: Tree, start_b: int, length_b: int,
                    work: Optional[Work]) -> int:
    """Lexicographic comparison without materializing either range."""
    for pos in range(min(length_a, length_b)):
        _scan(work)
        x, y = a[start_a + pos], b[start_b + pos]
        if x != y:
            return -1 if x < y else 1
    return (length_a > length_b) - (length_a < length_b)


def _compare_trees(a: Tree, b: Tree, work: Optional[Work]) -> int:
    return _compare_ranges(a, 0, len(a), b, 0, len(b), work)


def least_rotation_index(word: list[int], work: Optional[Work] = None) -> int:
    """Return the least start index among all minimum rotations, in O(len).

    Two competing starts are compared until their first mismatch. Every
    mismatch skips the losing start and the already matched prefix. Prefix
    comparisons are charged to these advances, so the scan is linear.
    No doubled string is built and no early-exit shortcut from Booth's
    historically incorrect variants is used.
    """
    length = len(word)
    if length == 0:
        return 0
    left, right, matched = 0, 1, 0
    while left < length and right < length and matched < length:
        _scan(work)
        a = word[(left + matched) % length]
        b = word[(right + matched) % length]
        if a == b:
            matched += 1
        elif a > b:
            left += matched + 1
            if left == right:
                left += 1
            matched = 0
        else:
            right += matched + 1
            if left == right:
                right += 1
            matched = 0
    return min(left, right)


def is_canonical(component: Component, work: Optional[Work] = None) -> bool:
    """One O(n)-time minimum-rotation test on an at-most-2n integer word."""
    if len(component) <= 1:
        return True
    if work is not None:
        work.rotation_calls += 1
    flat: list[int] = []
    for tree in component:
        flat.append(0)
        flat.extend(tree)
        _copy(work, len(tree) + 1)
    return least_rotation_index(flat, work) == 0


def _last_subtree_start(tree: Tree, work: Optional[Work]) -> int:
    """Immediate-child boundary scan; tree is assumed a valid nontrivial code."""
    pos = last = 1
    while pos < len(tree):
        last = pos
        pos += tree[pos]
        _scan(work)
    return last


def _unmerge(tree: Tree, work: Optional[Work]) -> tuple[Tree, Tree]:
    start = _last_subtree_start(tree, work)
    detached = tree[start:]
    retained = (start,) + tree[1:start]
    # Two slices, one prefix concatenation; their total is at most 2*len(tree).
    _copy(work, len(tree) + start)
    return retained, detached


def parent(component: Component, work: Optional[Work] = None) -> Optional[Component]:
    """DPT's canonical parent, or None for the pure cycle, in O(n)."""
    if work is not None:
        work.parent_queries += 1
    h = leading_trivial(component, work)
    if h == len(component):
        return None
    a, b = _unmerge(component[h], work)
    if _compare_trees(a, b, work) > 0:
        a, b = b, a
    result = component[:h] + (a, b) + component[h + 1:]
    _copy(work, 3 * (len(component) + 1))
    return result


def _merge_valid(a: Tree, b: Tree, work: Optional[Work]) -> bool:
    """Only the newly introduced child-order boundary needs checking."""
    if len(a) == 1:
        return True
    start = _last_subtree_start(a, work)
    return _compare_ranges(a, start, len(a) - start, b, 0, len(b), work) <= 0


def _merge(a: Tree, b: Tree, work: Optional[Work]) -> Tree:
    result = (len(a) + len(b),) + a[1:] + b
    _copy(work, 3 * len(a) + len(b))
    return result


def _replace_pair(component: Component, pos: int, merged: Tree,
                  work: Optional[Work]) -> Component:
    result = component[:pos] + (merged,) + component[pos + 2:]
    _copy(work, 3 * len(component))
    return result


def _child_key(child: Component, work: Optional[Work]) -> tuple[int, int]:
    """(One-based merge index, orientation), independent of any saved state."""
    h = leading_trivial(child, work)
    a, b = _unmerge(child[h], work)
    return h + 1, int(_compare_trees(a, b, work) > 0)


def _special_candidate(component: Component, r: int, index: int, orientation: int,
                        work: Optional[Work]) -> Optional[Component]:
    if work is not None:
        work.candidate_calls += 1
    a, b = component[index - 1], component[index]
    if index == r + 1:
        order = _compare_trees(a, b, work)
        if order > 0 or (order == 0 and orientation == 1):
            return None
    if orientation:
        a, b = b, a
    if not _merge_valid(a, b, work):
        return None
    candidate = _replace_pair(component, index - 1, _merge(a, b, work), work)
    return candidate if is_canonical(candidate, work) else None


def child(component: Component, after: Optional[Component] = None, *,
          reverse: bool = False, work: Optional[Work] = None,
          bounds: Optional[Bounds] = None) -> Optional[Component]:
    """First/next child, or last/previous with reverse=True, in O(n).

    If after is supplied it must be an actual child of component. At most two
    D_i candidates (one possible boundary and the following guaranteed one)
    and four exceptional candidates are ever materialized. No O(n)-sized
    child list or candidate-position list is constructed.
    """
    if work is not None:
        work.child_queries += 1
    k = len(component)
    if k <= 1:
        return None
    r = leading_trivial(component, work)
    if r == k:
        if after is not None:
            return None
        _copy(work, 2 * k)
        candidate = (TRIVIAL,) * (k - 2) + ((2, 1),)
        return candidate if bounds is None or bounds.accepts(summarize(candidate, work)) else None
    key = _child_key(after, work) if after is not None else None
    maximum = _maximum_trivial_run(component, r + 1, work)
    q = max((r + 1) // 2, maximum + 1)
    block_allowed = bounds is None or bounds.accepts(_trivial_merge_summary(summarize(component, work)))

    def trivial_candidate(index: int) -> Optional[Component]:
        if work is not None:
            work.candidate_calls += 1
        candidate = _replace_pair(component, index - 1, (2, 1), work)
        a, b = index - 1, r - index - 1
        if a > max(b, maximum) or is_canonical(candidate, work):
            return candidate
        return None

    # This list has at most four two-word entries, independent of n.
    special: list[tuple[int, int]] = []
    if r >= 1:
        special.extend(((r, 0), (r, 1)))
    if r <= k - 2:
        special.extend(((r + 1, 0), (r + 1, 1)))

    if not reverse:
        if block_allowed and r >= 2 and (key is None or key[0] < r):
            index = max(q, key[0] + 1 if key is not None else q)
            if index <= r - 1:
                candidate = trivial_candidate(index)
                if candidate is not None:
                    return candidate
                # Only the boundary can fail. The next candidate is guaranteed.
                if index + 1 <= r - 1:
                    return trivial_candidate(index + 1)
        for index, orientation in special:
            if key is not None and (index, orientation) <= key:
                continue
            candidate = _special_candidate(component, r, index, orientation, work)
            if candidate is not None and (bounds is None or bounds.accepts(summarize(candidate, work))):
                return candidate
    else:
        for index, orientation in reversed(special):
            if key is not None and (index, orientation) >= key:
                continue
            candidate = _special_candidate(component, r, index, orientation, work)
            if candidate is not None and (bounds is None or bounds.accepts(summarize(candidate, work))):
                return candidate
        if block_allowed and r >= 2:
            index = r - 1 if key is None or key[0] >= r else key[0] - 1
            if index >= q:
                return trivial_candidate(index)
    return None


def sibling(component: Component, *, reverse: bool = False,
            work: Optional[Work] = None, bounds: Optional[Bounds] = None) -> Optional[Component]:
    p = parent(component, work)
    if p is None:
        return None
    return child(p, component, reverse=reverse, work=work, bounds=bounds)


def successor(component: Component, work: Optional[Work] = None, *,
              bounds: Optional[Bounds] = None) -> Optional[Component]:
    """Next alternating-output component from this code alone, in O(n)."""
    parity = (vertex_count(component, work) - len(component)) % 2
    if parity == 0:
        first = child(component, work=work, bounds=bounds)
        if first is not None:
            grandchild = child(first, work=work, bounds=bounds)
            return first if grandchild is None else grandchild
        following = sibling(component, work=work, bounds=bounds)
        return parent(component, work) if following is None else following
    following = sibling(component, work=work, bounds=bounds)
    if following is not None:
        first = child(following, work=work, bounds=bounds)
        return following if first is None else first
    p = parent(component, work)
    if p is None:  # Defensive; an odd-depth component cannot be the root.
        return None
    following = sibling(p, work=work, bounds=bounds)
    return parent(p, work) if following is None else following


def predecessor(component: Component, work: Optional[Work] = None, *,
                bounds: Optional[Bounds] = None) -> Optional[Component]:
    """Previous alternating-output component from this code alone, in O(n)."""
    parity = (vertex_count(component, work) - len(component)) % 2
    if parity == 1:
        last = child(component, reverse=True, work=work, bounds=bounds)
        if last is not None:
            grandchild = child(last, reverse=True, work=work, bounds=bounds)
            return last if grandchild is None else grandchild
        preceding = sibling(component, reverse=True, work=work, bounds=bounds)
        return parent(component, work) if preceding is None else preceding
    preceding = sibling(component, reverse=True, work=work, bounds=bounds)
    if preceding is not None:
        last = child(preceding, reverse=True, work=work, bounds=bounds)
        return preceding if last is None else last
    p = parent(component, work)
    if p is None:
        return None
    preceding = sibling(p, reverse=True, work=work, bounds=bounds)
    return parent(p, work) if preceding is None else preceding


def connected(n: int, work: Optional[Work] = None, *,
              bounds: Optional[Bounds] = None) -> Iterator[Component]:
    """Generate connected n-vertex functional digraphs in O(n) delay/space."""
    if n < 1:
        raise ValueError('Connected graphs require n >= 1')
    if bounds is not None and bounds.min_cycle > n:
        return
    current: Optional[Component] = (TRIVIAL,) * n
    _copy(work, n)
    while current is not None:
        yield current
        current = successor(current, work, bounds=bounds)


def partitions(n: int, minimum: int = 1) -> Iterator[tuple[int, ...]]:
    """Partitions with all parts >= minimum, O(n) delay and O(n) space.

    Each internal node is completable. Given residual R and lower bound a,
    its children choose a..floor(R/2), followed by R; there are no dead ends.
    The explicit stack consists solely of O(n) integer triples.
    """
    if n < 0 or minimum < 1:
        raise ValueError('Require n >= 0 and minimum >= 1')
    if n == 0:
        yield ()
        return
    if n < minimum:
        return
    chosen: list[int] = []
    stack: list[tuple[int, int, int]] = [(n, minimum, minimum)]
    while stack:
        remaining, lower, candidate = stack[-1]
        if candidate > remaining:
            stack.pop()
            if chosen:
                chosen.pop()
            continue
        if candidate > remaining // 2:
            candidate = remaining
        following = candidate + 1 if candidate < remaining // 2 else remaining
        if candidate == remaining:
            following = remaining + 1
        stack[-1] = (remaining, lower, following)
        if candidate == remaining:
            yield tuple(chosen) + (candidate,)
        else:
            chosen.append(candidate)
            stack.append((remaining - candidate, candidate, candidate))


def arbitrary(n: int, work: Optional[Work] = None, *,
              bounds: Optional[Bounds] = None) -> Iterator[tuple[Component, ...]]:
    """All n-vertex functional digraphs, O(n) delay and O(n) working space."""
    if n < 0:
        raise ValueError('Require n >= 0')
    if n == 0:
        yield ()
        return
    for partition in partitions(n, 1 if bounds is None else bounds.min_cycle):
        sizes: list[int] = []
        blocks: list[list[Component]] = []
        for size in partition:
            first = (TRIVIAL,) * size
            _copy(work, size)
            if sizes and sizes[-1] == size:
                blocks[-1].append(first)
            else:
                sizes.append(size)
                blocks.append([first])
        while True:
            yield tuple(c for block in blocks for c in block)
            advanced = False
            for block_index in range(len(blocks) - 1, -1, -1):
                block = blocks[block_index]
                for pos in range(len(block) - 1, -1, -1):
                    following = successor(block[pos], work, bounds=bounds)
                    if following is not None:
                        # Repeated immutable components may safely share storage.
                        for tail in range(pos, len(block)):
                            block[tail] = following
                            _copy(work, 1)
                        advanced = True
                        break
                if advanced:
                    break
                first = (TRIVIAL,) * sizes[block_index]
                _copy(work, sizes[block_index])
                for pos in range(len(block)):
                    block[pos] = first
                    _copy(work, 1)
            if not advanced:
                break
