"""Sparse threshold evaluation for implicit weighted bracelets.

Research prototype for the 29 November 2026 refinement. No imports from
earlier oracle implementations. The tests use direct word/group actions
and direct individual-letter tensor application as independent references.
The optimized algorithm aggregates grades and never enumerates letters.
"""
from collections import Counter
from itertools import combinations_with_replacement, product
from math import comb, gcd
from pathlib import Path
import hashlib
import json
import random
import time


def canonical(u):
    if not u:
        return ()
    return min(
        [u[i:]+u[:i] for i in range(len(u))]
        + [u[::-1][i:]+u[::-1][:i] for i in range(len(u))])


def phi_table(n):
    out = list(range(n+1))
    if n:
        out[1] = 1
    for p in range(2, n+1):
        if out[p] == p:
            for j in range(p, n+1, p):
                out[j] -= out[j]//p
    return out


class Arithmetic:
    def __init__(self, N):
        self.N = N
        self.products = 0
        self.additions = 0
        self.maximum_small_operand_bits = 0
        self.maximum_large_operand_bits = 0

    def product(self, large, small):
        self.products += 1
        self.maximum_small_operand_bits = max(self.maximum_small_operand_bits, small.bit_length())
        self.maximum_large_operand_bits = max(self.maximum_large_operand_bits, large.bit_length())
        return large*small

    def convolution(self, large, small):
        out = [0]*(self.N+1)
        for i, x in enumerate(large):
            if x:
                for j in range(self.N-i+1):
                    y = small[j]
                    if y:
                        out[i+j] += self.product(x, y)
                        self.additions += 1
        return out

    def shift_add(self, target, source, shift, scale=1):
        for i in range(self.N-shift+1):
            x = source[i]
            if x:
                target[i+shift] += x if scale == 1 else self.product(x, scale)
                self.additions += 1

    def sparse_convolution(self, large, terms):
        out = [0]*(self.N+1)
        for j, small in terms:
            for i in range(self.N-j+1):
                if large[i]:
                    out[i+j] += self.product(large[i], small)
                    self.additions += 1
        return out

    def report(self):
        return {k: v for k, v in vars(self).items() if k != 'N'}


class Alphabet:
    def __init__(self, grades, N):
        self.N = N
        self.grades = tuple((j, c) for j, c in sorted(grades) if 1 <= j <= N and c)
        self.bounds = []
        self.q = 0
        self.F = [0]*(N+1)
        for j, c in self.grades:
            assert c > 0
            self.bounds.append((self.q, self.q+c, j))
            self.F[j] += c
            self.q += c
        self.B = (self.q+1).bit_length()

    def weight(self, ordinal):
        assert 0 <= ordinal < self.q
        return next(j for lo, hi, j in self.bounds if lo <= ordinal < hi)

    def tail(self, ordinal):
        out = [0]*(self.N+1)
        for lo, hi, j in self.bounds:
            out[j] = max(0, hi-max(lo, ordinal+1))
        return out

    def intervals(self, H):
        cuts = {0, self.q}
        for lo, hi, _ in self.bounds:
            cuts.update((lo, hi))
        for a in H:
            cuts.update((a, a+1))
        cuts = sorted(cuts)
        return [(hi-lo, self.weight(lo), lo)
                for lo, hi in zip(cuts, cuts[1:]) if lo < hi]


def automaton_parameters(w):
    H, destinations = [], []
    for s in range(len(w)):
        borders = [b for b in range(s+1) if b == 0 or w[s-b:s] == w[:b]]
        h = max(w[b] for b in borders)
        text = w[:s]+(h,)
        e = max(b for b in range(len(w))
                if b == 0 or (b <= len(text) and text[-b:] == w[:b]))
        H.append(h)
        destinations.append(e)
    return H, destinations


class Threshold:
    def __init__(self, alphabet, word):
        self.alphabet = alphabet
        self.N = alphabet.N
        self.w = tuple(word)
        self.ell = len(word)
        assert 1 <= self.ell <= self.N
        assert all(0 <= a < alphabet.q for a in word)
        self.H, self.e = automaton_parameters(self.w)
        self.order = sorted(range(self.ell), key=lambda s: self.H[s])
        self.tails = [alphabet.tail(a) for a in self.H]
        self.tail_differences = []
        for i in range(self.ell-1):
            left, right = self.tails[self.order[i]], self.tails[self.order[i+1]]
            terms = [(j, left[j]-right[j]) for j in range(self.N+1) if left[j] != right[j]]
            assert all(c > 0 for _,c in terms)
            self.tail_differences.append(terms)
        self.last_tail = [(j,c) for j,c in enumerate(self.tails[self.order[-1]]) if c]
        self.reset_support = len(self.last_tail)+sum(map(len,self.tail_differences))
        assert self.reset_support <= len(alphabet.grades)+self.ell
        self.exceptions = []
        for s in range(self.ell):
            for t in range(self.ell):
                a = max(self.H[s], self.H[t])
                ds = self.e[s] if self.H[s] == a else 0
                dt = self.e[t] if self.H[t] == a else 0
                self.exceptions.append((s*self.ell+dt, ds*self.ell+t, alphabet.weight(a)))
        assert len(self.exceptions) == self.ell**2
        self.parts = [(c, j, self.transition(a)) for c, j, a in alphabet.intervals(self.H)]
        self.arithmetic = Arithmetic(self.N)

    def transition(self, a):
        return [None if a < h else (self.e[s] if a == h else 0)
                for s, h in enumerate(self.H)]

    def apply_tensor(self, vector):
        """Sparse-tail-difference reset recurrence plus unit exceptions."""
        ell, N, op = self.ell, self.N, self.arithmetic
        out = [[0]*(N+1) for _ in range(ell*ell)]
        prefix = [sum(vector[s*ell][j] for s in self.order) for j in range(N+1)]
        Y = op.sparse_convolution(prefix, self.last_tail)
        out[self.order[-1]] = Y[:]
        for i in range(ell-2,-1,-1):
            remove = vector[self.order[i+1]*ell]
            for j in range(N+1):
                prefix[j] -= remove[j]
                assert prefix[j] >= 0
            term = op.sparse_convolution(prefix, self.tail_differences[i])
            for j in range(N+1):
                Y[j] += term[j]
            out[self.order[i]] = Y[:]
        for src, dst, shift in self.exceptions:
            op.shift_add(out[dst], vector[src], shift)
        return out

    def apply_tensor_prefix_suffix(self, vector):
        """Earlier correct reset implementation retained only as audit reference."""
        ell, N, op = self.ell, self.N, self.arithmetic
        out = [[0]*(N+1) for _ in range(ell*ell)]
        products = [op.convolution(vector[s*ell], self.tails[s]) for s in self.order]
        suffix = [sum(p[j] for p in products) for j in range(N+1)]
        prefix = [0]*(N+1)
        for t, prod in zip(self.order, products):
            for j in range(N+1):
                prefix[j] += vector[t*ell][j]
                suffix[j] -= prod[j]
                assert suffix[j] >= 0
            term = op.convolution(prefix, self.tails[t])
            for j in range(N+1):
                out[t][j] += term[j]+suffix[j]
        for src, dst, shift in self.exceptions:
            op.shift_add(out[dst], vector[src], shift)
        return out

    def trace_powers(self):
        ell, N = self.ell, self.N
        traces = [[0]*(N+1) for _ in range(ell+1)]
        for start in range(ell*ell):
            vector = [[0]*(N+1) for _ in range(ell*ell)]
            vector[start][0] = 1
            for length in range(1, ell+1):
                vector = self.apply_tensor(vector)
                for n, count in enumerate(vector[start]):
                    traces[length][n] += count
        return traces

    def zero_matrix(self):
        return [[[0]*(self.N+1) for _ in range(self.ell)] for _ in range(self.ell)]

    def D_matrix(self):
        out = self.zero_matrix()
        for c, j, trans in self.parts:
            for i, dest in enumerate(trans):
                if dest is not None:
                    out[i][dest][j] += c
        return out

    def identity_matrix(self):
        out = self.zero_matrix()
        for i in range(self.ell):
            out[i][i][0] = 1
        return out

    def palindromic_D_step(self, X):
        out = self.zero_matrix()
        for c, j, trans in self.parts:
            if 2*j > self.N:
                continue
            for i, di in enumerate(trans):
                if di is not None:
                    for k, dk in enumerate(trans):
                        if dk is not None:
                            self.arithmetic.shift_add(out[i][dk], X[di][k], 2*j, c)
        return out

    def left_D_multiply(self, X):
        out = self.zero_matrix()
        for c, j, trans in self.parts:
            for i, di in enumerate(trans):
                if di is not None:
                    for k in range(self.ell):
                        self.arithmetic.shift_add(out[i][k], X[di][k], j, c)
        return out

    def trace_matrix(self, X):
        return [sum(X[i][i][n] for i in range(self.ell)) for n in range(self.N+1)]

    def reflection_counts(self):
        h = self.ell//2
        if self.ell % 2:
            X = self.D_matrix()
            for _ in range(h):
                X = self.palindromic_D_step(X)
            return {'odd': self.trace_matrix(X)}
        X = self.identity_matrix()
        for _ in range(h):
            X = self.palindromic_D_step(X)
        edge = self.trace_matrix(X)
        X = self.D_matrix()
        for _ in range(h-1):
            X = self.palindromic_D_step(X)
        vertex = self.trace_matrix(self.left_D_multiply(X))
        return {'edge': edge, 'vertex': vertex}

    def all_above(self):
        powers = self.trace_powers()
        refs = self.reflection_counts()
        phi = phi_table(self.ell)
        above, rotations = [], []
        for n in range(self.N+1):
            R = sum(phi[r]*powers[self.ell//r][n//r]
                    for r in range(1, self.ell+1) if self.ell % r == 0 and n % r == 0)
            F = (self.ell*refs['odd'][n] if self.ell % 2 else
                 (self.ell//2)*(refs['edge'][n]+refs['vertex'][n]))
            assert (R+F) % (2*self.ell) == 0
            above.append((R+F)//(2*self.ell))
            rotations.append(R)
        assert self.arithmetic.maximum_small_operand_bits <= self.alphabet.B
        return {'above': above, 'rotations': rotations, 'reflections': refs,
                'arithmetic': self.arithmetic.report()}


def count_lengths(alphabet, all_weights=False):
    N, F = alphabet.N, alphabet.F
    if not alphabet.q:
        empty = [[0]*(N+1) for _ in range(N+1)] if all_weights else [0]*(N+1)
        return empty, Arithmetic(N).report()
    op = Arithmetic(N)
    powers = [[1]+[0]*N]
    for _ in range(N):
        powers.append(op.convolution(powers[-1], F))
    phi = phi_table(N)
    table = [[0]*(N+1) for _ in range(N+1)] if all_weights else None
    for n in (range(1,N+1) if all_weights else [N]):
        out = [0]*(N+1)
        for ell in range(1, n+1):
            R = sum(phi[r]*powers[ell//r][n//r]
                    for r in range(1, ell+1) if ell % r == 0 and n % r == 0)
            h = ell//2
            if ell % 2:
                fixed = sum(op.product(powers[h][(n-j)//2], F[j])
                            for j in range(n+1) if (n-j) % 2 == 0)
                S = ell*fixed
            else:
                edge = powers[h][n//2] if n % 2 == 0 else 0
                vertex = sum(op.product(powers[h-1][(n-j)//2], powers[2][j])
                             for j in range(n+1) if (n-j) % 2 == 0)
                S = h*(edge+vertex)
            assert (R+S) % (2*ell) == 0
            out[ell] = (R+S)//(2*ell)
        if all_weights:
            table[n] = out
    assert op.maximum_small_operand_bits <= 2*alphabet.B
    return (table if all_weights else out), op.report()


class Index:
    def __init__(self, grades, N):
        self.alphabet = Alphabet(grades, N)
        self.totals, self.count_arithmetic = count_lengths(self.alphabet)
        self.queries = 0

    def below(self, w):
        self.queries += 1
        query = Threshold(self.alphabet, w)
        return self.totals[len(w)]-query.all_above()['above'][self.alphabet.N]

    def rank(self, u):
        c = canonical(tuple(u))
        return sum(self.totals[:len(c)])+self.below(c)

    def unrank(self, r):
        assert 0 <= r < sum(self.totals)
        ell = 1
        while r >= self.totals[ell]:
            r -= self.totals[ell]
            ell += 1
        prefix = ()
        for i in range(ell):
            lo, hi = 0, self.alphabet.q
            while lo+1 < hi:
                mid = (lo+hi)//2
                threshold = prefix+(mid,)+(0,)*(ell-i-1)
                if self.below(threshold) <= r:
                    lo = mid
                else:
                    hi = mid
            prefix += (lo,)
        return prefix


def direct_tensor_apply(threshold, vector):
    """Reference enumerates ACTUAL letters, never used by optimized code."""
    ell, N = threshold.ell, threshold.N
    out = [[0]*(N+1) for _ in range(ell*ell)]
    for a in range(threshold.alphabet.q):
        trans = threshold.transition(a)
        weight = threshold.alphabet.weight(a)
        for s, ds in enumerate(trans):
            if ds is not None:
                for t, dt in enumerate(trans):
                    if dt is not None:
                        src, dst = s*ell+dt, ds*ell+t
                        for j in range(N-weight+1):
                            out[dst][j+weight] += vector[src][j]
    return out


def direct_words(alphabet, ell):
    records = []
    classes = {}
    for u in product(range(alphabet.q), repeat=ell):
        n = sum(alphabet.weight(a) for a in u)
        if n > alphabet.N:
            continue
        rep = canonical(u)
        classes[rep] = n
        rot = sum(all(u[i] == u[(i+s) % ell] for i in range(ell)) for s in range(ell))
        vertex = int(all(u[i] == u[-i % ell] for i in range(ell)))
        edge = int(all(u[i] == u[(1-i) % ell] for i in range(ell)))
        records.append((u, rep, n, rot, vertex, edge))
    return records, classes


def symbolic_class_reference(alphabet, w):
    """Test-only independent orbit enumeration over weak-order templates.

    It enumerates canonical packed patterns, not matrix paths. A grade/
    threshold interval receiving r distinct ordered blocks contributes
    binom(c,r). This handles enormous cardinalities without listing letters.
    The finite-slot count is deliberately not the optimized production
    algorithm or part of the claimed complexity implementation.
    """
    ell = len(w)
    cuts = {0, alphabet.q}
    for lo, hi, _ in alphabet.bounds:
        cuts.update((lo,hi))
    for a in w:
        cuts.update((a,a+1))
    cuts=sorted(cuts)
    intervals=[(lo,hi-lo,alphabet.weight(lo)) for lo,hi in zip(cuts,cuts[1:]) if lo<hi]
    result=[0]*(alphabet.N+1)
    for blocks in range(1,ell+1):
        patterns=[]
        for packed in product(range(blocks),repeat=ell):
            if set(packed)==set(range(blocks)) and canonical(packed)==packed:
                patterns.append((packed,Counter(packed)))
        for assignment in combinations_with_replacement(range(len(intervals)),blocks):
            multiplicity=Counter(assignment)
            ways=1
            for index,r in multiplicity.items():
                c=intervals[index][1]
                if c<r:
                    ways=0
                    break
                ways*=comb(c,r)
            if not ways:
                continue
            used=Counter()
            values=[]
            weights=[]
            for index in assignment:
                lo,c,weight=intervals[index]
                values.append(lo+used[index])
                weights.append(weight)
                used[index]+=1
            for packed,mults in patterns:
                n=sum(weights[b]*r for b,r in mults.items())
                if n<=alphabet.N and tuple(values[b] for b in packed)>=w:
                    result[n]+=ways
    return result


def tests():
    start = time.time()
    rng = random.Random(2026112902)
    operator_cases = threshold_cases = weight_cases = reflection_cases = 0
    coefficients = 0
    max_small_bits = 0
    regimes = [([(1,2)],7,7), ([(1,2),(2,1)],5,10),
               ([(2,2),(5,1)],4,12), ([(1,1),(2,1),(4,2)],4,12)]
    for grades, max_ell, N in regimes:
        alphabet = Alphabet(grades, N)
        for ell in range(1, max_ell+1):
            records, classes = direct_words(alphabet, ell)
            for w in product(range(alphabet.q), repeat=ell):
                query = Threshold(alphabet, w)
                # Artificial polynomial vectors probe the entire linear
                # operator, not only states reachable from a basis row.
                if rng.randrange(7) == 0:
                    vector = [[rng.randrange(4) for _ in range(N+1)] for _ in range(ell*ell)]
                    probe = Threshold(alphabet,w)
                    fast = probe.apply_tensor(vector)
                    assert fast == probe.apply_tensor_prefix_suffix(vector), (grades,w)
                    assert fast == direct_tensor_apply(query, vector), (grades,w)
                    operator_cases += 1
                got = query.all_above()
                expected = Counter(n for c,n in classes.items() if c >= w)
                rot, vertex, edge = Counter(),Counter(),Counter()
                for u, c, n, nr, nv, ne in records:
                    if c >= w:
                        rot[n] += nr
                        vertex[n] += nv
                        edge[n] += ne
                for n, value in enumerate(got['above']):
                    assert value == expected[n], (grades,w,n,value,expected[n])
                    assert got['rotations'][n] == rot[n]
                    if ell % 2:
                        assert got['reflections']['odd'][n] == vertex[n]
                    else:
                        assert got['reflections']['vertex'][n] == vertex[n]
                        assert got['reflections']['edge'][n] == edge[n]
                    weight_cases += 1
                    reflection_cases += 1 if ell % 2 else 2
                max_small_bits = max(max_small_bits, got['arithmetic']['maximum_small_operand_bits'])
                coefficients += got['arithmetic']['products']
                threshold_cases += 1
        print('threshold regime complete', grades, threshold_cases, flush=True)

    index_cases = orientation_checks = total_count_checks = batched_grade_checks = 0
    for grades in [[(1,2)],[(1,2),(2,1)],[(2,2),(3,1)],[(1,0),(3,1),(4,0)]]:
        table,_ = count_lengths(Alphabet(grades,6),all_weights=True)
        for N in range(1,7):
            index = Index(grades, N)
            assert table[N][:N+1] == index.totals
            assert not any(table[N][N+1:])
            batched_grade_checks += 1
            universe = []
            for ell in range(1,N+1):
                records, classes = direct_words(index.alphabet,ell)
                target = sorted(c for c,n in classes.items() if n==N)
                assert index.totals[ell] == len(target)
                total_count_checks += 1
                universe.extend(target)
            for r,u in enumerate(universe):
                assert index.rank(u)==r
                assert index.unrank(r)==u
                index_cases += 1
                for v in [u[::-1],u[1:]+u[:1]]:
                    assert index.rank(v)==r
                    orientation_checks += 1
    assert count_lengths(Alphabet([],0))[0] == [0]
    assert count_lengths(Alphabet([],5))[0] == [0]*6

    # Quantitative implicit alphabets: no individual-letter loop occurs.
    huge = []
    Q=2**180+7
    for ell in (1,2,3,4,5,6):
        alphabet=Alphabet([(1,Q)],ell)
        totals,_=count_lengths(alphabet)
        rot=sum(Q**gcd(ell,s) for s in range(ell))
        ref=(ell*Q**((ell+1)//2) if ell%2 else
             (ell//2)*(Q**(ell//2)+Q**(ell//2+1)))
        assert totals[ell] == (rot+ref)//(2*ell)
        for a in (0,Q//2,Q-1):
            q=Q-a
            rot=sum(q**gcd(ell,s) for s in range(ell))
            ref=(ell*q**((ell+1)//2) if ell%2 else
                 (ell//2)*(q**(ell//2)+q**(ell//2+1)))
            result=Threshold(alphabet,(a,)*ell).all_above()
            assert result['above'][ell] == (rot+ref)//(2*ell)
            huge.append({'length':ell,'alphabet_bits':Q.bit_length(),
                         'threshold':'zero' if a==0 else ('last' if a==Q-1 else 'middle'),
                         'maximum_small_multiplier_bits':result['arithmetic']['maximum_small_operand_bits'],
                         'maximum_large_multiplier_bits':result['arithmetic']['maximum_large_operand_bits']})
    # Mixed huge grades and nonconstant thresholds are compared to an
    # entirely different finite-slot/binomial class-count reference.
    symbolic_huge=[]
    for ell,N in [(4,8),(5,9)]:
        alphabet=Alphabet([(1,Q),(3,Q+11)],N)
        pool=[0,1,Q//3,Q//2,Q-1,Q,Q+1,Q+9,2*Q+10]
        words=[tuple(pool[rng.randrange(len(pool))] for _ in range(ell)) for _ in range(7)]
        words += [(0,Q//3,Q,Q+9)+(0,)*(ell-4),
                  (Q//3,)*ell, (Q-1,)*(ell-2)+(Q,Q)]
        for w in words:
            got=Threshold(alphabet,w).all_above()
            expected=symbolic_class_reference(alphabet,w)
            assert got['above']==expected,(ell,N,w,got['above'],expected)
            symbolic_huge.append({'length':ell,'maximum_weight':N,
                                  'alphabet_bits':alphabet.q.bit_length(),
                                  'threshold_is_canonical':canonical(w)==w,
                                  'threshold_weight':sum(alphabet.weight(a) for a in w),
                                  'target_count_bits':got['above'][N].bit_length()})
    # Actual logarithmic binary searches over a 181-bit ordinal alphabet.
    huge_indices=[]
    for grades,N in [([(1,Q)],4), ([(1,Q),(2,Q+3)],5)]:
        index=Index(grades,N)
        total=sum(index.totals)
        for r in [0,total//2,total-1]:
            before=index.queries
            word=index.unrank(r)
            assert index.rank(word)==r
            huge_indices.append({'size':N,'alphabet_bits':index.alphabet.q.bit_length(),
                                 'rank_position':'first' if r==0 else ('last' if r==total-1 else 'middle'),
                                 'queries_including_final_rank':index.queries-before,
                                 'length':len(word)})
    operation_comparisons=[]
    for ell,N in [(4,8),(8,16),(12,24)]:
        alphabet=Alphabet([(j,2**j+1) for j in range(1,N+1)],N)
        ordinal=lambda j: next(lo for lo,hi,weight in alphabet.bounds if weight==j)
        w=tuple(ordinal(1+2*i) for i in range(ell))
        probe=Threshold(alphabet,w)
        vector=[[rng.randrange(1,4) for _ in range(N+1)] for _ in range(ell*ell)]
        fast=probe.apply_tensor(vector)
        fast_ops=probe.arithmetic.report()
        probe.arithmetic=Arithmetic(N)
        slow=probe.apply_tensor_prefix_suffix(vector)
        slow_ops=probe.arithmetic.report()
        assert fast==slow
        operation_comparisons.append({'length':ell,'maximum_weight':N,
                                     'sparse_reset_support':probe.reset_support,
                                     'fast_coefficient_products':fast_ops['products'],
                                     'prefix_suffix_coefficient_products':slow_ops['products']})
    # In particular, the D-only shortcut must NOT be used for rotation
    # fixed points of arbitrary words: acb has a smaller reversed rotation.
    worked=[]
    for label,w in [('abc',(0,1,2)),('acb',(0,2,1)),('abb',(0,1,1))]:
        r=Threshold(Alphabet([(1,2),(2,1)],4),w).all_above()
        worked.append({'threshold':label,'rotation_sum':r['rotations'][4],
                       'one_reflection':r['reflections']['odd'][4],
                       'at_least':r['above'][4]})
    assert [(x['rotation_sum'],x['one_reflection'],x['at_least']) for x in worked] == [(9,1,2),(3,1,1),(9,1,2)]
    return {'status':'PASS','elapsed_seconds':round(time.time()-start,3),
            'regimes':regimes,'arbitrary_vector_operator_equivalences':operator_cases,
            'threshold_queries':threshold_cases,'weight_and_rotation_checks':weight_cases,
            'individual_reflection_type_checks':reflection_cases,
            'instrumented_coefficient_products':coefficients,
            'small_regime_maximum_small_multiplier_bits':max_small_bits,
            'classical_total_count_checks':total_count_checks,
            'batched_grade_count_checks':batched_grade_checks,
            'all_small_rank_unrank_classes':index_cases,'additional_orientation_rank_checks':orientation_checks,
            'huge_implicit_alphabet_checks':huge,'worked_example':worked,
            'symbolic_mixed_huge_threshold_checks':symbolic_huge,
            'huge_ordinal_rank_unrank_roundtrips':huge_indices,
            'sparse_tail_operator_product_counts':operation_comparisons,
            'scope':'Finite independent validation of reset+exception Q application, D-only reflection recurrence, scalar all-length counts and actual ordinal indexing. Some all-weight entries are zero or outside the stated per-n threshold domain; no asymptotic or novelty conclusion is inferred from tests.'}


if __name__=='__main__':
    r=tests()
    r['source_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    Path(__file__).with_name('refined_bracelet_results.json').write_text(json.dumps(r,indent=2)+'\n')
    print(json.dumps(r,indent=2))
