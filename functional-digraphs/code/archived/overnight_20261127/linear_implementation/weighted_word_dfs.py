"""Separate post-freeze CAT ordered-word traversal by weighted prefix DFS.

The default builds from right to left (prepends). No dynamic Lyndon-factor
maintenance is claimed. Optional enter/exit hooks expose actual prefix events
for later research; arbitrary hook work is outside this generator's bound.
"""
from cfl_all_functional_cat import BHTree, CFLState, _work


class TrackedTree(BHTree):
    __slots__=('changed_start',)

    def __init__(self,size,stats=None):
        super().__init__(size,stats)
        self.changed_start=1

    def advance(self):
        p=self.size
        while p>1 and self.level[p]==2:
            p-=1
            _work(self.stats,'tree_scan')
        _work(self.stats,'tree_scan')
        if p==1:
            self.changed_start=None
            return False
        q=self.parent[p]
        distance=p-q
        for i in range(p,self.size+1):
            self.level[i]=self.level[i-distance]
            old=self.parent[i-distance]
            self.parent[i]=old if old<q else old+distance
            _work(self.stats,'tree_suffix_cells',2)
        self.changed_start=p
        return True


class TreeSequence:
    """O(1)-access view in final left-to-right word order; never copied."""
    __slots__=('owner',)

    def __init__(self,owner):self.owner=owner

    def __len__(self):return len(self.owner.frames)

    def __getitem__(self,index):
        size=len(self)
        if index<0:index+=size
        if not 0<=index<size:raise IndexError(index)
        if self.owner.prepend:index=size-1-index
        return self.owner.frames[index][2]

    def __iter__(self):
        for i in range(len(self)):yield self[i]


class OrderedWordDFS:
    """All tree words of a fixed weight, O(weight+count) total/O(weight) space.

on_enter(view, tree, vertex_start, changed_start) is called AFTER a prefix
node is entered. on_exit(view, tree, vertex_start) is called BEFORE leaving
it, including before its BH tree changes. The client may maintain/undo its
own state. Internal-parent updates need only touch changed_start..tree.size;
new sizes have changed_start=1. Unused vertex positions may remain stale.
"""
    __slots__=('weight','stats','prepend','on_enter','on_exit','frames','trees','ended')

    def __init__(self,weight,stats=None,prepend=True,on_enter=None,on_exit=None):
        if weight<0:raise ValueError('weight must be nonnegative')
        self.weight=weight
        self.stats=stats
        self.prepend=prepend
        self.on_enter=on_enter
        self.on_exit=on_exit
        self.frames=[]
        self.trees=TreeSequence(self)
        self.reset()

    def _start(self,frame):
        room,size,_=frame
        return room-size if self.prepend else self.weight-room

    def _enter(self):
        frame=self.frames[-1]
        _work(self.stats,'prefix_nodes')
        if self.on_enter is not None:
            self.on_enter(self,frame[2],self._start(frame),frame[2].changed_start)

    def _exit(self):
        frame=self.frames[-1]
        if self.on_exit is not None:
            self.on_exit(self,frame[2],self._start(frame))
        _work(self.stats,'prefix_exits')

    def _fill(self,room):
        # Descending tree size chooses the entire remaining weight first.
        # Thus a first completion needs at most one newly pushed frame.
        if room:
            self.frames.append([room,room,TrackedTree(room,self.stats)])
            _work(self.stats,'frame_writes')
            self._enter()

    def reset(self):
        while self.frames:
            self._exit()
            self.frames.pop()
        self.ended=False
        _work(self.stats,'root_visits')
        self._fill(self.weight)

    def advance(self):
        if self.ended:return False
        while self.frames:
            self._exit()
            frame=self.frames[-1]
            room,size,tree=frame
            if tree.advance():
                self._enter()
                self._fill(room-size)
                return True
            if size>1:
                frame[1]=size-1
                frame[2]=TrackedTree(size-1,self.stats)
                _work(self.stats,'frame_writes')
                self._enter()
                self._fill(room-size+1)
                return True
            self.frames.pop()
            _work(self.stats,'frame_writes')
        self.ended=True
        return False


def generate_words(weight,visit,stats=None,prepend=True,on_enter=None,on_exit=None):
    state=OrderedWordDFS(weight,stats,prepend,on_enter,on_exit)
    while True:
        _work(stats,'outputs')
        visit(state)
        if not state.advance():return stats


class DFSAllState(CFLState):
    """The earlier outer CFL product with this separate ordered-word iterator."""
    def _build_rows(self):
        self.rows=[]
        self.active=[]
        i=0
        while i<len(self.parts):
            r=self.parts[i]
            j=i+1
            while j<len(self.parts) and self.parts[j]==r:
                j+=1
                _work(self.stats,'partition_cells')
            weight=j-i
            if weight>=2:self.active.append(len(self.rows))
            self.rows.append((r,OrderedWordDFS(weight,self.stats)))
            i=j
        _work(self.stats,'partition_cells',self.n+1)
        _work(self.stats,'partition_blocks')


def generate_all(n,visit,stats=None):
    state=DFSAllState(n,stats)
    while True:
        _work(stats,'outputs')
        visit(state)
        if not state.advance():return stats
