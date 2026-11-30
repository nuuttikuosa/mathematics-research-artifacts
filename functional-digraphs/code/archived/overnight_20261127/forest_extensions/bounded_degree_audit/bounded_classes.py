"""Constant arithmetic class selection for degree-bounded forest searches.

Independent prototype. `count` is an exact length unless at_most=True.
Mode T bounds every node's children by D. Mode A bounds root children by
D-1 and all other nodes' children by D, matching graph indegree <= D.
"""


class Capacities:
    def __init__(self, n, degree):
        if n < 1 or degree < 1:
            raise ValueError('positive cap and degree required')
        self.n, self.degree = n, min(n, degree)
        ordinary = [1]
        outer = [1]
        for h in range(1, n + 1):
            ordinary.append(min(n, 1 + self.degree * ordinary[-1]))
            outer.append(min(n, 1 + (self.degree - 1) * ordinary[h - 1]))
        self.cap = {'T': ordinary, 'A': outer}
        self.minimum = {}
        for mode, capacities in self.cap.items():
            minimum = [n + 1] * (n + 1)
            h = 0
            for size in range(1, n + 1):
                while h < n and capacities[h] < size:
                    h += 1
                if capacities[h] >= size:
                    minimum[size] = h
            self.minimum[mode] = minimum

    def possible(self, R, count, s, eta, b, mode='T', at_most=False):
        if count < 0:
            return False
        if R == 0:
            return not eta and (at_most or count == 0)
        if R < 0 or count < 1 or b < 0 or b > self.n:
            return False
        B = self.cap[mode][b]
        if not 1 <= s <= B:
            return False
        j = (R + B - 1) // B if at_most else count
        return (j <= count and j * s <= R <= j * B and
                (not eta or s >= b + 1 or R - (j - 1) * s >= b + 1))

    def _intervals(self, R, count, need, b, B, at_most):
        if count < 1:
            return []
        if not at_most:
            if count == 1:
                return [] if need else [(R, R)]
            lo, hi = max(1, R - (count - 1) * B), min(B, R // count)
            if not need:
                return [(lo, hi)]
            return [(lo, min(hi, b, (R - b - 1) // (count - 1))),
                    (max(lo, b + 1), hi)]
        t, r = divmod(R, B)
        if r:
            ranges = [(1, r - 1, t + 1), (r, B, t)]
        else:
            ranges = [(1, B - 1, t), (B, B, t - 1)]
        answer = []
        for lo, hi, q in ranges:
            hi = min(hi, B, R - 1)
            if lo > hi or not 1 <= q <= count - 1:
                continue
            hi = min(hi, R // (q + 1))
            if not need:
                answer.append((lo, hi))
            else:
                answer.extend([(lo, min(hi, b, (R - b - 1) // q)),
                               (max(lo, b + 1), hi)])
        if not need and 1 <= R <= B:
            answer.append((R, R))
        return answer

    def nextclass(self, R, count, b, eta, lower=(1, 0), after=None,
                  mode='T', at_most=False):
        if R <= 0 or count <= 0 or not 0 <= b <= self.n:
            return None
        B = self.cap[mode][b]
        M = max(1, lower[0], after[0] if after else 1)
        if M > min(R, B):
            return None
        lo = self.minimum[mode][M]
        hi = min(b, M - 1)
        if M == lower[0]:
            lo = max(lo, lower[1])
        if after and M == after[0]:
            lo = max(lo, after[1] + 1)
        if lo <= min(hi, b - 1) and self.possible(
                R - M, count - 1, M, eta, b, mode, at_most):
            return M, lo
        if lo <= b <= hi and self.possible(
                R - M, count - 1, M, False, b, mode, at_most):
            return M, b

        result = None
        if b > 0:
            for a, z in self._intervals(R, count, eta, b, B, at_most):
                m = max(M + 1, a, 1)
                if m <= min(z, self.cap[mode][b - 1]):
                    candidate = m, self.minimum[mode][m]
                    result = candidate if result is None else min(result, candidate)
        for a, z in self._intervals(R, count, False, b, B, at_most):
            m = max(M + 1, a, b + 1)
            if m <= min(z, B):
                candidate = m, b
                result = candidate if result is None else min(result, candidate)
        return result


def scanning_next(capacity, R, count, b, eta, lower=(1, 0), after=None,
                  mode='T', at_most=False):
    """Slow class-loop oracle using already separately audited feasibility."""
    if R <= 0 or count <= 0 or not 0 <= b <= capacity.n:
        return None
    for a in range(1, min(R, capacity.cap[mode][b]) + 1):
        for g in range(capacity.minimum[mode][a], min(b, a - 1) + 1):
            candidate = a, g
            if candidate < lower or (after is not None and candidate <= after):
                continue
            if capacity.possible(R - a, count - 1, a, eta and g < b,
                                 b, mode, at_most):
                return candidate
    return None
