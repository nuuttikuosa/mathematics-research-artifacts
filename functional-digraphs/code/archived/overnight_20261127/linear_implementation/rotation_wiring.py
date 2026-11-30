"""CFL root wiring over all distinct rotations of a canonical necklace.

Separate post-freeze research implementation. Init and the entire rotation
sweep cost O(K) time/words on an integer alphabet bounded by K. Every callback
is an actual root-slot assignment; no factorization is copied at output time.

set_arc(source_slot,target_slot,wrap) marks a factor-closing arc with wrap=True.
For a repeated outer row, such an arc goes to the NEXT row copy (mod repeats).
Ordinary forward arcs have wrap=False. The client maps slots to fixed tree IDs.

The primitive Lyndon prefix table follows Badkobeh--Crochemore (2020/2022).
Suffix factors use next-smaller suffix ranks from the audited linear DC3 code.
"""
from pathlib import Path
import sys
BASE=Path(__file__).resolve().parents[1]
directory=str(BASE)
if directory not in sys.path:sys.path.insert(0,directory)
from linear_string_index import suffix_array


class RotationWiring:
    def __init__(self,word,set_arc,stats=None):
        self.word=tuple(word)
        self.length=len(self.word)
        if not self.word:
            raise ValueError('a necklace must be nonempty')
        if any(not isinstance(x,int) or not 0<=x<self.length for x in self.word):
            raise ValueError('use nonnegative integer letters less than word length')
        self.set_arc=set_arc
        self.stats=stats
        self.cut=0
        self.ended=False
        pi=[0]*self.length
        for j in range(1,self.length):
            i=pi[j-1]
            while i and self.word[i]!=self.word[j]:i=pi[i-1]
            if self.word[i]==self.word[j]:i+=1
            pi[j]=i
        candidate=self.length-pi[-1]
        self.period=(candidate if self.length%candidate==0 else self.length)
        self.repeats=self.length//self.period
        self.primitive=self.word[:self.period]
        order=suffix_array(self.primitive)
        if order[0]!=0:
            raise ValueError('word must be a canonical necklace')
        rank=[0]*self.period
        for value,index in enumerate(order):rank[index]=value
        self.next_smaller=[self.period]*self.period
        stack=[]
        for i in range(self.period-1,-1,-1):
            while stack and rank[stack[-1]]>rank[i]:stack.pop()
            if stack:self.next_smaller[i]=stack[-1]
            stack.append(i)
        self.longest_suffix=[1]*self.period
        period=1
        match=0
        for j in range(1,self.period):
            if self.primitive[j]!=self.primitive[match]:
                assert self.primitive[j]>self.primitive[match]
                self.longest_suffix[j]=j+1
                period=j+1
                match=0
            else:
                self.longest_suffix[j]=self.longest_suffix[match]
                match=(match+1)%period
        self.prefix=[]
        for start in range(0,self.length,self.period):
            end=start+self.period
            for source in range(start,end-1):self._write(source,source+1,False)
            self._write(end-1,start,True)
        self._count('initial_writes',self.length)

    def _count(self,name,amount=1):
        if self.stats is not None:self.stats[name]=self.stats.get(name,0)+amount

    def _write(self,source,target,wrap):
        self.set_arc(source,target,wrap)
        self._count('writes')

    def advance(self):
        """Next distinct cut; False closes back to exact initial root wiring."""
        if self.ended:return False
        i=self.cut
        end=self.next_smaller[i]
        start=i+1
        # Removing the first letter only splits the first suffix factor.
        while start<end:
            stop=self.next_smaller[start]
            assert start<stop<=end
            self._write(stop-1,start,True)
            self._count('suffix_factor_creations')
            start=stop
        # Append this physical slot to the already processed prefix.
        self._write(i,i,True)
        first=i
        width=1
        while width<self.longest_suffix[i]:
            left,right=self.prefix.pop()
            assert right==first
            self._write(right-1,right,False)
            self._write(i,left,True)
            first=left
            width=i+1-first
            self._count('prefix_merges')
        assert width==self.longest_suffix[i]
        self.prefix.append((first,i+1))
        self._count('steps')
        self.cut+=1
        if self.cut==self.period:
            assert self.prefix==[(0,self.period)]
            self.cut=0
            self.ended=True
            return False
        return True

    def word_rotation(self):
        """Explicit observer copy, excluded from the maintained-wiring cost."""
        return self.word[self.cut:]+self.word[:self.cut]
