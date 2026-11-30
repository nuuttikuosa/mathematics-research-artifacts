"""Copyable explicit-frame forest iterator: O(n) delay and O(n) workspace.

No Python generator objects are stored. Every frame owns O(1) scalars and
child frame indices. The frame pool, free list, resume stack and two token
arrays all have O(n) entries. clone() copies all owned state in O(n).
The current output buffer is mutable; copy it to retain past outputs.
"""
from constant_class_scan import nextclass


class SnapshotForest:
    def __init__(self,n,k,h,profile=False):
        self.n=n;self.sizes=[0]*n;self.heights=[0]*n
        self.frames=[];self.free=[];self.stack=[]
        self.profile=profile;self.steps=0;self.peak_live=0;self.live=0
        self.root=self._seq(n,k,h,True,None,None,None,0)
        self.current=self.root;self.event=None;self.done=False

    def _new(self,frame):
        if self.free:
            at=self.free.pop();self.frames[at]=frame
        else:
            at=len(self.frames);self.frames.append(frame)
        self.live+=1
        if self.profile:self.peak_live=max(self.peak_live,self.live)
        return at

    def _seq(self,R,j,b,eta,previous,reference,ref_end,start):
        return self._new(dict(kind='S',pc=0,R=R,j=j,b=b,eta=eta,
                             previous=previous,reference=reference,
                             ref_end=ref_end,start=start))

    def _tree(self,m,g,reference,start):
        return self._new(dict(kind='T',pc=0,m=m,g=g,reference=reference,start=start))

    def clone(self):
        result=object.__new__(type(self))
        result.__dict__=self.__dict__.copy()
        result.sizes=self.sizes.copy();result.heights=self.heights.copy()
        result.frames=[None if f is None else f.copy() for f in self.frames]
        result.free=self.free.copy();result.stack=self.stack.copy()
        return result

    def _call(self,child):
        self.stack.append(self.current);self.current=child;self.event=None

    def _return(self,is_yield,value=None):
        if not is_yield:
            self.frames[self.current]=None;self.free.append(self.current);self.live-=1
        if not self.stack:
            if not is_yield:self.done=True
            return True
        self.current=self.stack.pop();self.event=(is_yield,value)
        return False

    def __iter__(self):return self

    def __next__(self):
        if self.done:raise StopIteration
        while True:
            if self.profile:self.steps+=1
            f=self.frames[self.current];pc=f['pc']
            if f['kind']=='T':
                if pc==0:
                    start=f['start'];m=f['m'];g=f['g'];ref=f['reference']
                    self.sizes[start]=m;self.heights[start]=g
                    if m==1:
                        f['pc']=1
                        if self._return(True,ref is not None):return self.sizes,self.heights
                    else:
                        f['first']=True
                        f['child']=self._seq(m-1,None,g-1,True,None,
                                             ref+1 if ref is not None else None,
                                             ref+m if ref is not None else None,start+1)
                        f['pc']=2;self._call(f['child'])
                elif pc==1:
                    if self._return(False):raise StopIteration
                elif pc==2:
                    if self.event[0]:
                        equal=f['reference'] is not None and f['first']
                        f['first']=False;f['pc']=3
                        if self._return(True,equal):return self.sizes,self.heights
                    else:
                        if self._return(False):raise StopIteration
                else:
                    assert pc==3
                    f['pc']=2;self._call(f['child'])
            else:
                if pc==0:
                    if f['R']==0:
                        if (f['j'] is None or f['j']==0) and not f['eta']:
                            f['pc']=1
                            if self._return(True):return self.sizes,self.heights
                        elif self._return(False):raise StopIteration
                    elif f['j']==0:
                        if self._return(False):raise StopIteration
                    else:
                        ref=f['reference'];f['tied']=ref is not None
                        if f['tied']:assert ref<f['ref_end']
                        bound=ref if f['tied'] else f['previous'];f['bound']=bound
                        f['lower']=(self.sizes[bound],self.heights[bound]) if bound is not None else (1,0)
                        f['after']=None;f['pc']=2
                elif pc==1:
                    if self._return(False):raise StopIteration
                elif pc==2:
                    choice=nextclass(f['R'],f['j'],f['b'],f['eta'],f['lower'],f['after'])
                    if choice is None:
                        if self._return(False):raise StopIteration
                    else:
                        f['choice']=choice;m,g=choice
                        tree_ref=f['bound'] if f['bound'] is not None and choice==f['lower'] else None
                        f['tree']=self._tree(m,g,tree_ref,f['start']);f['pc']=3
                        self._call(f['tree'])
                elif pc==3:
                    if not self.event[0]:
                        f['after']=f['choice'];f['pc']=2
                    else:
                        m,g=f['choice'];j=f['j'];ref=f['reference']
                        next_ref=ref+self.sizes[ref] if f['tied'] and self.event[1] else None
                        f['tail']=self._seq(f['R']-m,None if j is None else j-1,
                                           f['b'],f['eta'] and g<f['b'],f['start'],
                                           next_ref,f['ref_end'],f['start']+m)
                        f['pc']=4;self._call(f['tail'])
                elif pc==4:
                    if self.event[0]:
                        f['pc']=5
                        if self._return(True):return self.sizes,self.heights
                    else:
                        f['pc']=3;self._call(f['tree'])
                else:
                    assert pc==5
                    f['pc']=4;self._call(f['tail'])
