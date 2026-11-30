"""Portable exponential reference implementation of the exact residual repair.

Construction: enumerate accepted tails, insert their reversals into a trie,
then merge equal-depth nodes with identical labelled child-state signatures.
Every alphabet letter is explicit. This is NOT the sparse E6 oracle and makes
no implicit-alphabet performance claim. Enumeration takes q**(n-len(anchor))
candidates and may use exponential memory. Standard library, Python >= 3.10.

Running this file executes independent small-instance tests and writes JSON.
The construction predicate uses rotation minima; its reference oracle instead
checks all shifts by direct symbol comparisons and uses base-q enumeration.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from itertools import product
from pathlib import Path
import hashlib
import json
import time


@dataclass
class TrieNode:
    depth: int
    children: dict[str, int] = field(default_factory=dict)
    terminal: bool = False


@dataclass(frozen=True)
class State:
    depth: int
    terminal: bool
    children: tuple[tuple[str, int], ...]
    count: int


def rotation_minimum(word: str) -> str:
    return min(word[i:] + word[:i] for i in range(len(word)))


class ExactResidualIndex:
    """A minimal layered, partial DFA reading an accepted tail right to left.

    Missing transitions represent the empty residual. Count is the number of
    accepted paths, so suffix states can be shared without collapsing distinct
    accepted words. All comparisons use Python's character order, and the
    explicit alphabet is required to be sorted in that order.
    """

    def __init__(self, alphabet: str, weights: dict[str, int], anchor: str,
                 threshold: str, target_weight: int):
        assert alphabet and alphabet == ''.join(sorted(set(alphabet)))
        assert set(weights) == set(alphabet)
        assert all(isinstance(w, int) and w > 0 for w in weights.values())
        assert threshold and len(anchor) <= len(threshold)
        assert set(anchor + threshold) <= set(alphabet)
        self.alphabet = alphabet
        self.anchor = anchor
        self.threshold = threshold
        self.tail_length = len(threshold) - len(anchor)
        self.nodes = [TrieNode(0)]
        self.candidates = 0
        self.inserted = 0
        for letters in product(alphabet, repeat=self.tail_length):
            self.candidates += 1
            tail = ''.join(letters)
            word = anchor + tail
            if sum(weights[x] for x in word) != target_weight:
                continue
            if not (word == rotation_minimum(word) and word < threshold
                    and threshold <= rotation_minimum(word[::-1])):
                continue
            self.inserted += 1
            node_id = 0
            for depth, letter in enumerate(reversed(tail), 1):
                if letter not in self.nodes[node_id].children:
                    child_id = len(self.nodes)
                    self.nodes[node_id].children[letter] = child_id
                    self.nodes.append(TrieNode(depth))
                node_id = self.nodes[node_id].children[letter]
            self.nodes[node_id].terminal = True

        # Children were created after their parents, so reverse node order is
        # bottom-up. Separate interning tables enforce equal-depth merging.
        intern: list[dict[tuple, int]] = [dict() for _ in range(self.tail_length + 1)]
        self.node_state: list[int | None] = [None] * len(self.nodes)
        self.states: list[State] = []
        for node_id in reversed(range(len(self.nodes))):
            node = self.nodes[node_id]
            if not node.terminal and not node.children:
                # Only an empty-language root can have this form in this trie.
                assert node_id == 0 and self.inserted == 0
                continue
            children = tuple((letter, self.node_state[child])
                             for letter, child in sorted(node.children.items()))
            assert all(child is not None for _, child in children)
            signature = (node.terminal, children)
            table = intern[node.depth]
            if signature not in table:
                state_id = len(self.states)
                table[signature] = state_id
                count = int(node.terminal) + sum(self.states[c].count for _, c in children)
                self.states.append(State(node.depth, node.terminal, children, count))
            self.node_state[node_id] = table[signature]
        self.root = self.node_state[0]
        self.count = self.count_from(self.root)

    def count_from(self, state_id: int | None) -> int:
        return 0 if state_id is None else self.states[state_id].count

    def step(self, state_id: int | None, letter: str) -> int | None:
        if state_id is None:
            return None
        return dict(self.states[state_id].children).get(letter)

    def state_for_suffix(self, suffix: str) -> int | None:
        if len(suffix) > self.tail_length:
            return None
        state_id = self.root
        for letter in reversed(suffix):
            state_id = self.step(state_id, letter)
        return state_id

    def accepts_tail(self, tail: str) -> bool:
        if len(tail) != self.tail_length:
            return False
        state_id = self.state_for_suffix(tail)
        return state_id is not None and self.states[state_id].terminal

    def completions(self, suffix: str) -> frozenset[str]:
        """Materialize R_anchor(suffix); this method is also exponential."""
        result = set()

        def visit(state_id: int | None, reversed_completion: str):
            if state_id is None:
                return
            state = self.states[state_id]
            if state.terminal:
                result.add(reversed_completion[::-1])
            for letter, child in state.children:
                visit(child, reversed_completion + letter)

        visit(self.state_for_suffix(suffix), '')
        return frozenset(result)

    def summary(self) -> dict:
        return {
            "enumerated_candidates": self.candidates,
            "accepted_words": self.count,
            "trie_nodes_including_empty_root": len(self.nodes),
            "retained_dag_states": len(self.states),
            "dag_states_by_layer": [sum(s.depth == d for s in self.states)
                                    for d in range(self.tail_length + 1)],
        }


def reference_accepted_tails(alphabet: str, weights: dict[str, int], anchor: str,
                             threshold: str, target_weight: int) -> set[str]:
    """Independent direct enumeration, using neither trie nor rotation minima."""
    q = len(alphabet)
    length = len(threshold) - len(anchor)
    accepted = set()

    def compare_shift(letters: tuple[str, ...], shift: int, other: tuple[str, ...]) -> int:
        for j, right in enumerate(other):
            left = letters[(shift + j) % len(letters)]
            if left != right:
                return -1 if left < right else 1
        return 0

    target = tuple(threshold)
    for encoded in range(q ** length):
        digits = [''] * length
        value = encoded
        for position in range(length - 1, -1, -1):
            value, digit = divmod(value, q)
            digits[position] = alphabet[digit]
        tail = ''.join(digits)
        letters = tuple(anchor + tail)
        if sum(weights[x] for x in letters) != target_weight:
            continue
        if compare_shift(letters, 0, target) >= 0:
            continue
        if any(compare_shift(letters, shift, letters) < 0 for shift in range(len(letters))):
            continue
        reversed_letters = tuple(reversed(letters))
        if any(compare_shift(reversed_letters, shift, target) < 0
               for shift in range(len(letters))):
            continue
        accepted.add(tail)
    return accepted


def verify_index(index: ExactResidualIndex, reference: set[str]) -> dict:
    assert index.count == index.inserted == len(reference)
    assert index.completions('') == reference
    residuals: list[dict[str, set[str]]] = [dict() for _ in range(index.tail_length + 1)]
    for tail in reference:
        for depth in range(index.tail_length + 1):
            suffix = tail[-depth:] if depth else ''
            completion = tail[:-depth] if depth else tail
            residuals[depth].setdefault(suffix, set()).add(completion)
    state_to_residual = {}
    residual_to_state = {}
    checked_suffixes = checked_child_edges = 0
    # Check all possible suffixes, including those rejected by the partial DFA.
    for depth, ref_layer in enumerate(residuals):
        for letters in product(index.alphabet, repeat=depth):
            suffix = ''.join(letters)
            expected = frozenset(ref_layer.get(suffix, set()))
            state_id = index.state_for_suffix(suffix)
            assert (state_id is None) == (not expected)
            assert index.completions(suffix) == expected
            assert index.count_from(state_id) == len(expected)
            checked_suffixes += 1
            if state_id is not None:
                assert index.states[state_id].depth == depth
                previous = state_to_residual.setdefault(state_id, expected)
                assert previous == expected, 'Incorrect merge of unequal residuals'
                key = (depth, expected)
                previous_id = residual_to_state.setdefault(key, state_id)
                assert previous_id == state_id, 'Equal residuals were not minimized'
            if depth < index.tail_length:
                for letter in index.alphabet:
                    child_id = index.step(state_id, letter)
                    assert child_id == index.state_for_suffix(letter + suffix)
                    quotient = frozenset(h[:-1] for h in expected if h.endswith(letter))
                    assert quotient == frozenset(residuals[depth + 1].get(letter + suffix, set()))
                    assert index.count_from(child_id) == len(quotient)
                    checked_child_edges += 1
            else:
                assert index.accepts_tail(suffix) == (suffix in reference)
    assert len(state_to_residual) == len(index.states)
    return {"all_suffix_checks": checked_suffixes,
            "common_child_and_quotient_checks": checked_child_edges,
            "equal_depth_minimization_verified": True}


def run_case(name: str, alphabet: str, weights: dict[str, int], anchor: str,
             threshold: str, target_weight: int) -> tuple[dict, ExactResidualIndex]:
    start = time.perf_counter()
    index = ExactResidualIndex(alphabet, weights, anchor, threshold, target_weight)
    reference = reference_accepted_tails(alphabet, weights, anchor, threshold, target_weight)
    checks = verify_index(index, reference)
    record = {"name": name, "alphabet": alphabet, "weights": weights,
              "anchor": anchor, "threshold": threshold, "target_weight": target_weight,
              **index.summary(), **checks,
              "seconds": round(time.perf_counter() - start, 6)}
    return record, index


def main() -> None:
    rows = []
    witnesses = []
    for threshold, suffix1, suffix2, accepted_word in [
            ('acacacb', 'bbc', 'bcc', 'abcabcc'),
            ('acacacc', 'bbc', 'cbc', 'abcacbc')]:
        row, index = run_case('old_witness_' + threshold, 'abc',
                              dict.fromkeys('abc', 1), 'ab', threshold, 7)
        parent_ids = [index.state_for_suffix(u) for u in (suffix1, suffix2)]
        child_ids = [index.state_for_suffix('a' + u) for u in (suffix1, suffix2)]
        assert parent_ids[0] != parent_ids[1]
        assert [index.count_from(s) for s in parent_ids] == [4, 5]
        assert child_ids[0] is None and child_ids[1] is not None
        assert [index.count_from(s) for s in child_ids] == [0, 1]
        assert 'ca' not in index.completions(suffix1)
        assert 'ca' in index.completions(suffix2)
        assert index.accepts_tail(accepted_word[2:])
        witnesses.append({"threshold": threshold, "suffixes": [suffix1, suffix2],
                          "distinct_parent_state_ids": parent_ids,
                          "after_prepend_a_state_ids": child_ids,
                          "parent_counts": [4, 5], "child_counts": [0, 1],
                          "accepted_child": accepted_word})
        rows.append(row)

    family_checks = []
    for m in (1, 2):
        length = 2 * m + 6
        threshold = 'a' + 'c' * (length - 1)
        row, index = run_case('fixed_x_family_m' + str(m), 'abcd',
                              dict.fromkeys('abcd', 1), 'ab', threshold, length)
        blocks = [''.join(t) for t in product('bc', repeat=m)]
        state_ids = [index.state_for_suffix('dab' + y + 'd') for y in blocks]
        assert None not in state_ids and len(set(state_ids)) == 2 ** m
        for x in blocks:
            for y in blocks:
                tail = x + 'dab' + y + 'd'
                assert index.accepts_tail(tail) == (x <= y)
                assert (x in index.completions('dab' + y + 'd')) == (x <= y)
        family_checks.append({"m": m, "distinct_states_at_cut": len(set(state_ids)),
                              "state_ids": state_ids, "matrix_entries_checked": len(blocks) ** 2})
        rows.append(row)

    # Unequal strictly positive weights, including nonempty and empty slices.
    for name, weights, target in [
            ('positive_weights_1', {'a': 1, 'b': 2, 'c': 3}, 14),
            ('positive_weights_2', {'a': 1, 'b': 2, 'c': 3}, 15),
            ('positive_weights_3', {'a': 2, 'b': 1, 'c': 4}, 15),
            ('positive_weights_4', {'a': 2, 'b': 1, 'c': 4}, 18),
            ('positive_weights_empty', {'a': 2, 'b': 1, 'c': 4}, 1)]:
        row, _ = run_case(name, 'abc', weights, 'ab', 'acacacc', target)
        rows.append(row)
    assert any(r['accepted_words'] > 0 for r in rows if r['name'].startswith('positive_weights_'))

    result = {
        "status": "PASS",
        "construction": "Enumerate all accepted tails; build trie of reversals; bottom-up equal-depth labelled-child-signature minimization.",
        "predicate": "anchor+tail is its minimum rotation, strictly below threshold, and its reversed rotation minimum is >= threshold; exact positive total weight.",
        "cases": rows,
        "witness_distinctions": witnesses,
        "fixed_x_family": family_checks,
        "totals": {
            "cases": len(rows),
            "candidates_per_enumeration": sum(r['enumerated_candidates'] for r in rows),
            "all_suffix_checks": sum(r['all_suffix_checks'] for r in rows),
            "common_child_and_quotient_checks": sum(r['common_child_and_quotient_checks'] for r in rows)
        },
        "limitations": [
            "Explicit finite alphabet; exponentially many candidate tails are enumerated.",
            "This reference implementation does not preserve the sparse E6 oracle time or space bounds.",
            "No implicit-alphabet performance claim, optimized implementation claim, or graph-index implementation claim.",
            "Finite tests supplement the independent mathematical residual-language and state lower-bound proofs."
        ],
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    }
    Path(__file__).with_suffix('.json').write_text(json.dumps(result, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
    print(json.dumps({"status": result['status'], **result['totals'],
                      "accepted_words_by_case": {r['name']: r['accepted_words'] for r in rows}}, ensure_ascii=False))


if __name__ == '__main__':
    main()
