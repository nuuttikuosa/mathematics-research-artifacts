"""O(K)-delay fixed-content necklaces with O(1) auxiliary word space.

The current mutable word is the output buffer, not auxiliary space.  No
output copy, recursion, search stack, Z array, or parity array is retained.
The state includes its depth-parity bit.  This is NOT a stateless
constant-workspace successor accepting just an arbitrary word.
"""
from functional_digraphs import least_rotation_index
from fixed_content_linear import first_descent
from truncated_lcp import truncated_lcp


class SwapView:
    """Constant-size read-only view of one virtual adjacent transposition."""
    __slots__ = ('word', 'index')

    def __init__(self, word, index):
        self.word, self.index = word, index

    def __len__(self):
        return len(self.word)

    def __getitem__(self, index):
        if index == self.index:
            return self.word[index+1]
        if index == self.index+1:
            return self.word[index-1]
        return self.word[index]


def child_index(word, after=None, reverse=False):
    """Return the next inverse-parent swap index, without copying word."""
    n = len(word)
    if n <= 1:
        return None
    d = first_descent(word)
    r = 1
    while r < n and word[r] == word[0]:
        r += 1

    def permitted(i):
        return after is None or (i < after if reverse else i > after)

    def canonical_swap(i):
        return least_rotation_index(SwapView(word, i)) == 0

    exceptional = d+1
    has_exceptional = (exceptional+1 < n and word[d] <= word[d+2]
                       and word[d+1] < word[d+2])
    if reverse and has_exceptional and permitted(exceptional):
        if canonical_swap(exceptional):
            return exceptional
    boundary = r-1
    has_boundary = boundary < d and r < n
    if not reverse and has_boundary and permitted(boundary):
        if canonical_swap(boundary):
            return boundary

    limit = truncated_lcp(word, d)
    first, last = max(r, limit), d-1
    if after is not None:
        if reverse:
            last = min(last, after-1)
        else:
            first = max(first, after+1)
    i = last if reverse else first
    while first <= i <= last:
        if word[i] < word[i+1]:
            if i != limit or canonical_swap(i):
                return i
        i += -1 if reverse else 1
    if reverse and has_boundary and permitted(boundary):
        if canonical_swap(boundary):
            return boundary
    if not reverse and has_exceptional and permitted(exceptional):
        if canonical_swap(exceptional):
            return exceptional
    return None


class InplaceNecklaces:
    """Current word plus a parity bit and O(1) control fields.

    Start with ``state = InplaceNecklaces(content)`` and inspect
    ``state.word`` once.  Each successful ``advance()`` changes that same
    buffer to the next output.  To retain outputs, the caller must copy
    them.  ``advance(reverse=True)`` computes the predecessor from the
    same state.  A failed advance terminates that traversal and may leave
    the mutable buffer at an ancestor; do not use it as an output.
    """
    __slots__ = ('word', 'parity', 'last_swaps', 'ended')

    def __init__(self, content):
        if any(c <= 0 for c in content):
            raise ValueError('Content multiplicities must be positive')
        self.word = [a for a, c in enumerate(content) for _ in range(c)]
        self.parity = 0
        self.last_swaps = 0
        self.ended = False

    @classmethod
    def from_state(cls, word, parity):
        """Take ownership of an existing valid mutable word and parity bit."""
        state = cls.__new__(cls)
        state.word, state.parity = word, parity
        state.last_swaps = 0
        state.ended = False
        return state

    def _swap(self, i):
        self.word[i], self.word[i+1] = self.word[i+1], self.word[i]
        self.parity ^= 1
        self.last_swaps += 1

    def _up(self):
        d = first_descent(self.word)
        if d == len(self.word)-1:
            return None
        self._swap(d)
        return d

    def _down(self, after=None, reverse=False):
        i = child_index(self.word, after, reverse)
        if i is None:
            return False
        self._swap(i)
        return True

    def advance(self, reverse=False):
        if self.ended:
            return False
        self.last_swaps = 0
        if self.parity == int(reverse):
            if self._down(reverse=reverse):
                self._down(reverse=reverse)
                return True
            old_edge = self._up()
            if old_edge is None:
                self.ended = True
                return False
            self._down(old_edge, reverse)
            return True
        old_edge = self._up()
        if old_edge is None:
            self.ended = True
            return False
        if self._down(old_edge, reverse):
            self._down(reverse=reverse)
            return True
        old_edge = self._up()
        if old_edge is None:
            self.ended = True
            return False
        self._down(old_edge, reverse)
        return True

    def advance_cyclic(self, reverse=False):
        """Advance cyclically; return True exactly when the list wraps.

        Use this instead of advance on a non-terminated state. The
        closing edge has one swap, or zero for a singleton class.
        """
        if self.ended:
            raise ValueError('A terminated linear traversal has no cyclic cursor')
        if self.advance(reverse):
            return False
        self.ended = False
        if reverse:
            self._down(reverse=True)
        return True
