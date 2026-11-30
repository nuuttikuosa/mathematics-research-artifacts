"""Arbitrary prescribed-part partitions: quadratic preprocessing, linear delay.

The O(N)-word immutable index serves all target sums R<=N. M[R] stores
the greatest achievable minimum part, not a two-dimensional DP table.
"""


class MinimumPartIndex:
    def __init__(self,N,allowed,profile=False):
        self.N=N;self.profile=profile;self.steps=0
        flags=[False]*(N+1)
        for a in allowed:
            if 1<=a<=N:flags[a]=True
        choices=[a for a in range(1,N+1) if flags[a]]
        M=[0]*(N+1);M[0]=N+1
        for R in range(1,N+1):
            best=0
            for a in choices:
                if a>R:break
                best=max(best,min(a,M[R-a]))
            M[R]=best
        self.allowed=tuple(flags);self.maximum_minimum=tuple(M)

    def _tick(self):
        if self.profile:self.steps+=1

    def first(self,R=None,lower=1):
        R=self.N if R is None else R
        if not 0<=R<=self.N:raise ValueError('Target exceeds partition index')
        if R==0:return ()
        M=self.maximum_minimum
        if M[R]<lower:return None
        result=[]
        while R:
            for a in range(lower,M[R]+1):
                self._tick()
                if self.allowed[a] and M[R-a]>=a:break
            else:raise AssertionError('Maximum-minimum witness missing')
            result.append(a);R-=a;lower=a
        return tuple(result)

    def successor(self,p):
        M=self.maximum_minimum;R=0
        for i in range(len(p)-1,-1,-1):
            self._tick();R+=p[i]
            if p[i]>=M[R]:continue
            for a in range(p[i]+1,M[R]+1):
                self._tick()
                if self.allowed[a] and M[R-a]>=a:break
            else:raise AssertionError('Larger first-part witness missing')
            return p[:i]+(a,)+self.first(R-a,a)
        return None


def partitions(N,allowed):
    index=MinimumPartIndex(N,allowed);p=index.first()
    while p is not None:
        yield p;p=index.successor(p)
