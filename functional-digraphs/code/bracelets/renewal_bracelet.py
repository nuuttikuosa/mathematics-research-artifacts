"""Forward-reset matrix renewal for arbitrary bracelet thresholds.

Separate from frozen refined_bracelet.py. Equality words follow the
barrier/destination functional graph, not necessarily the threshold word.
"""
from itertools import product
from pathlib import Path
import hashlib
import json
import random
import time

from refined_bracelet import Alphabet, Index, Threshold, direct_words, symbolic_class_reference
from explore_canonical_threshold import ceiling


class RenewalThreshold(Threshold):
    def __init__(self, alphabet, word):
        super().__init__(alphabet,tuple(word))
        self.blocks=[]
        # P is D_reverse(prefix) as a partial deterministic state map.
        P=list(range(self.ell))
        prefix_weight=0
        equality_state=0
        for j in range(1,self.ell+1):
            barrier=self.H[equality_state]
            tails=[alphabet.tail(max(barrier,self.H[s])) for s in self.order]
            differences=[[(degree,left[degree]-right[degree])
                           for degree in range(self.N+1) if left[degree]!=right[degree]]
                         for left,right in zip(tails,tails[1:])]
            last=[(degree,count) for degree,count in enumerate(tails[-1]) if count]
            assert len(last)+sum(map(len,differences))<=len(alphabet.grades)+self.ell
            exceptions=[]
            for s,h in enumerate(self.H):
                if h>barrier and P[self.e[s]] is not None:
                    exceptions.append((s,P[self.e[s]],alphabet.weight(h)))
            self.blocks.append((prefix_weight,P[0],last,differences,exceptions))
            # Prepend this letter to the reversed prefix.
            trans=self.transition(barrier)
            P=[None if dest is None else P[dest] for dest in trans]
            prefix_weight+=alphabet.weight(barrier)
            equality_state=self.e[equality_state]

    def equality_cycles(self):
        done=set()
        cycles=[]
        for start in range(self.ell):
            if start in done:
                continue
            order=[]
            positions={}
            s=start
            while s not in done and s not in positions:
                positions[s]=len(order)
                order.append(s)
                s=self.e[s]
            if s in positions:
                cycles.append(order[positions[s]:])
            done.update(order)
        return cycles

    def reverse_word_trace(self,word):
        fixed=0
        for start in range(self.ell):
            state=start
            for a in reversed(word):
                if a<self.H[state]:
                    state=None
                    break
                state=self.e[state] if a==self.H[state] else 0
            fixed+=state==start
        assert fixed in (0,1)
        return fixed

    def apply_block(self,j,vector):
        prefix_weight,reset_target,last,differences,exceptions=self.blocks[j-1]
        N,ell,op=self.N,self.ell,self.arithmetic
        out=[[0]*(N+1) for _ in range(ell)]
        if prefix_weight>N:
            return out
        if reset_target is not None:
            prefix=[sum(vector[s][n] for s in self.order) for n in range(N+1)]
            reset=op.sparse_convolution(prefix,last)
            for i in range(ell-2,-1,-1):
                for n in range(N+1):
                    prefix[n]-=vector[self.order[i+1]][n]
                    assert prefix[n]>=0
                term=op.sparse_convolution(prefix,differences[i])
                for n in range(N+1):
                    reset[n]+=term[n]
            op.shift_add(out[reset_target],reset,prefix_weight)
        for src,dst,letter_weight in exceptions:
            op.shift_add(out[dst],vector[src],prefix_weight+letter_weight)
        return out

    def trace_powers(self):
        ell,N=self.ell,self.N
        traces=[[0]*(N+1) for _ in range(ell+1)]
        # No forward reset: one cycle of the equality functional graph.
        # Reverse acceptance is invariant under positive word powers.
        for cycle in self.equality_cycles():
            word=tuple(self.H[s] for s in cycle)
            if self.reverse_word_trace(word):
                h=len(cycle)
                cycle_weight=sum(self.alphabet.weight(a) for a in word)
                for d in range(h,ell+1,h):
                    weight=(d//h)*cycle_weight
                    if weight<=N:
                        traces[d][weight]+=h
        for column in range(ell):
            zero=[[0]*(N+1) for _ in range(ell)]
            zero[column][0]=1
            history=[zero]
            for d in range(1,ell+1):
                current=[[0]*(N+1) for _ in range(ell)]
                for j in range(1,d+1):
                    term=self.apply_block(j,history[d-j])
                    for s in range(ell):
                        for n,count in enumerate(term[s]):
                            current[s][n]+=count
                    for n,count in enumerate(term[column]):
                        traces[d][n]+=j*count
                history.append(current)
        return traces


class RenewalIndex(Index):
    def below(self,w):
        self.queries+=1
        query=RenewalThreshold(self.alphabet,w)
        return self.totals[len(w)]-query.all_above()['above'][self.alphabet.N]


def direct_block(query,j,vector):
    """Explicit ACTUAL-letter application of the reversed block word."""
    ell,N=query.ell,query.N
    out=[[0]*(N+1) for _ in range(ell)]
    state=0
    prefix=[]
    for _ in range(j-1):
        prefix.append(query.H[state])
        state=query.e[state]
    prefix=tuple(prefix)
    for a in range(query.H[state]+1,query.alphabet.q):
        word=(a,)+prefix[::-1]
        weight=sum(query.alphabet.weight(b) for b in word)
        for s in range(ell):
            dest=s
            for b in word:
                dest=query.transition(b)[dest]
                if dest is None:
                    break
            if dest is not None:
                for n in range(N-weight+1):
                    out[dest][n+weight]+=vector[s][n]
    return out


def tests():
    started=time.time()
    rng=random.Random(2026112903)
    thresholds=traces=blocks=0
    for grades,maxell,N in [([(1,2)],8,8), ([(1,2),(2,1)],5,10),
                            ([(2,2),(5,1)],4,12), ([(1,1),(2,1),(4,2)],4,12)]:
        alphabet=Alphabet(grades,N)
        for ell in range(1,maxell+1):
            for w in product(range(alphabet.q),repeat=ell):
                renewal=RenewalThreshold(alphabet,w)
                got=renewal.all_above()
                old=Threshold(alphabet,w).all_above()
                assert got['above']==old['above'],(grades,w,got,old)
                assert got['rotations']==old['rotations']
                assert got['reflections']==old['reflections']
                # ALL traces agree at the unchanged arbitrary threshold.
                if rng.randrange(7)==0:
                    expected=Threshold(alphabet,renewal.w).trace_powers()
                    actual=renewal.trace_powers()
                    assert actual==expected,(grades,w,renewal.w,actual,expected)
                    traces+=ell*(N+1)
                    vector=[[rng.randrange(4) for _ in range(N+1)] for _ in range(ell)]
                    for j in range(1,ell+1):
                        assert renewal.apply_block(j,vector)==direct_block(renewal,j,vector),(grades,w,j)
                        blocks+=1
                thresholds+=1
        print('renewal regime complete',grades,thresholds,flush=True)
    Q=2**180+7
    huge=[]
    for ell,N in [(4,8),(5,9)]:
        alphabet=Alphabet([(1,Q),(3,Q+11)],N)
        pool=[0,1,Q//3,Q-1,Q,Q+1,Q+9,2*Q+10]
        for _ in range(15):
            w=tuple(pool[rng.randrange(len(pool))] for _ in range(ell))
            got=RenewalThreshold(alphabet,w).all_above()
            assert got['above']==symbolic_class_reference(alphabet,w),(ell,w)
            huge.append({'ell':ell,'n':N,'B':alphabet.B,'small_operand_max':got['arithmetic']['maximum_small_operand_bits']})
    counterexample=Threshold(Alphabet([(1,2)],5),(0,1,0,0,0)).trace_powers()
    c,_,_=ceiling((0,1,0,0,0),2)
    ceiling_trace=RenewalThreshold(Alphabet([(1,2)],5),c).trace_powers()
    assert counterexample[2][2]-ceiling_trace[2][2]==2
    index_classes=0
    for grades in [[(1,2)],[(1,2),(2,1)],[(2,2),(3,1)],[(1,0),(3,1),(4,0)]]:
        for N in range(1,7):
            index=RenewalIndex(grades,N)
            universe=[]
            for ell in range(1,N+1):
                _,classes=direct_words(index.alphabet,ell)
                universe.extend(sorted(c for c,n in classes.items() if n==N))
            for r,u in enumerate(universe):
                assert index.rank(u)==r
                assert index.unrank(r)==u
                assert index.rank(u[::-1])==r
                index_classes+=1
    huge_indices=[]
    for grades,N in [([(1,Q)],4), ([(1,Q),(2,Q+3)],5)]:
        index=RenewalIndex(grades,N)
        total=sum(index.totals)
        for r in [0,total//2,total-1]:
            before=index.queries
            word=index.unrank(r)
            assert index.rank(word)==r
            huge_indices.append({'size':N,'alphabet_bits':index.alphabet.q.bit_length(),
                                 'rank_position':'first' if r==0 else ('last' if r==total-1 else 'middle'),
                                 'queries_including_final_rank':index.queries-before,'length':len(word)})
    return {'status':'PASS','elapsed_seconds':round(time.time()-started,3),
            'final_threshold_comparisons':thresholds,'all_arbitrary_trace_coefficient_checks':traces,
            'arbitrary_vector_block_checks':blocks,'huge_mixed_symbolic_checks':huge,
            'small_rank_unrank_classes':index_classes,'huge_rank_unrank_roundtrips':huge_indices,
            'nondivisor_counterexample':{'threshold':'01000','ceiling':'01011','d':2,'old':counterexample[2][2],'new':ceiling_trace[2][2]},
            'scope':'Exploratory matrix-renewal implementation; no edits to frozen verified prototype. Renewal compared against original tensor basis algorithm and independent huge-alphabet symbolic orbit counts.'}


if __name__=='__main__':
    result=tests()
    result['source_sha256']=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    Path(__file__).with_name('renewal_bracelet_results.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
