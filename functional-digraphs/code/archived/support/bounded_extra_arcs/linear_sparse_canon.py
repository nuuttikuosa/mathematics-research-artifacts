"""Linear-space AHU canonization for bounded-excess sparse digraphs.

partial_code costs O((c+1)n) for c distinct vertex colours. In the marked
functional spines used here c<=2k+3, giving O_k(n) canonization and
O_k(n^3) child queries. String sorting uses counting/radix passes;
comparison-based colour-palette compression costs O(c*n). No hash table
or catalogue of isomorphism classes is used.
The output is a complete invariant; it need not equal sparse_canon's
different, token-lexicographic subtree ordering.
"""
from itertools import product,permutations
from sparse_canon import least_rotation,excess,remove_arc,add_arc


def _counting_pairs(pairs,key,alphabet):
    counts=[0]*alphabet
    for pair in pairs:counts[pair[key]]+=1
    total=0
    for letter in range(alphabet):
        old=counts[letter];counts[letter]=total;total+=old
    result=[None]*len(pairs)
    for pair in pairs:
        letter=pair[key];result[counts[letter]]=pair;counts[letter]+=1
    return result


def lexicographic_order(strings,alphabet):
    """Stable lex order of integer strings in O(S+A+P) time/space.

    S is total string length plus number of strings, A=alphabet, and P is
    maximum length. All letters must be in range(A). Length-aware LSD
    sorting touches each character only constantly many times. It visits
    only letters present at each position, not the full alphabet each time.
    """
    if not strings:return []
    longest=max(map(len,strings))
    lengths=[[] for _ in range(longest+1)]
    pairs=[]
    for index,word in enumerate(strings):
        lengths[len(word)].append(index)
        pairs.extend((position,letter) for position,letter in enumerate(word))
    # Stable secondary letter sort followed by primary position sort.
    pairs=_counting_pairs(pairs,1,alphabet)
    pairs=_counting_pairs(pairs,0,longest)
    present=[[] for _ in range(longest)]
    previous=None
    for pair in pairs:
        if pair!=previous:present[pair[0]].append(pair[1]);previous=pair
    buckets=[[] for _ in range(alphabet)]
    active=[]
    for position in range(longest-1,-1,-1):
        # New suffixes are empty, hence precede every previous nonempty tail.
        tail_order=lengths[position+1]+active
        for letter in present[position]:buckets[letter]=[]
        for index in tail_order:buckets[strings[index][position]].append(index)
        active=[index for letter in present[position] for index in buckets[letter]]
    return lengths[0]+active


def _colour_palette(colors):
    """Comparison-based compression with O(c*n) cost, c distinct colours."""
    palette=[]
    for color in colors:
        at=0
        while at<len(palette) and palette[at]<color:at+=1
        if at==len(palette) or palette[at]!=color:palette.insert(at,color)
    ranks=[]
    for color in colors:
        at=0
        while palette[at]!=color:at+=1
        ranks.append(at)
    return palette,ranks


def partial_code(successor,colors):
    """Coloured partial-functional isomorphism invariant, O((c+1)n)."""
    n=len(successor)
    if n==0:return ()
    indegree=[0]*n
    for v in successor:
        if v>=0:indegree[v]+=1
    queue=[u for u in range(n) if indegree[u]==0];head=0
    while head<len(queue):
        u=queue[head];head+=1;v=successor[u]
        if v>=0:
            indegree[v]-=1
            if indegree[v]==0:queue.append(v)
    cycle=[degree>0 for degree in indegree]
    children=[[] for _ in range(n)]
    for u,v in enumerate(successor):
        if v>=0 and not cycle[u]:children[v].append(u)
    roots=[u for u,v in enumerate(successor) if v<0 or cycle[u]]
    layers=[roots]
    while True:
        following=[u for v in layers[-1] for u in children[v]]
        if not following:break
        layers.append(following)
    palette,color_ranks=_colour_palette(colors)
    rank=[0]*n;next_count=0
    for depth in range(len(layers)-1,-1,-1):
        nodes=layers[depth]
        if depth+1<len(layers):
            # All these children have the same depth; their compressed rank
            # alphabet has at most the number of nodes in that next layer.
            buckets=[[] for _ in range(next_count)]
            for u in layers[depth+1]:buckets[rank[u]].append(u)
            for v in nodes:children[v]=[]
            for bucket in buckets:
                for u in bucket:children[successor[u]].append(u)
        keys=[(color_ranks[v],)+tuple(rank[u] for u in children[v]) for v in nodes]
        order=lexicographic_order(keys,max(1,len(palette),next_count))
        previous=None;classes=0
        for local in order:
            key=keys[local]
            if previous is None or key!=previous:classes+=1
            rank[nodes[local]]=classes-1;previous=key
        next_count=classes

    def tree_tokens(root):
        stack=[root]
        while stack:
            v=stack.pop()
            if v<0:yield 2
            else:
                yield 1;yield colors[v]+3
                stack.append(-1);stack.extend(reversed(children[v]))

    components=[]
    for root,v in enumerate(successor):
        if v<0:components.append((0,)+tuple(tree_tokens(root)))
    seen=[False]*n
    for root in roots:
        if not cycle[root] or seen[root]:continue
        word=[];v=root
        while not seen[v]:
            seen[v]=True;word.append(0);word.extend(tree_tokens(v));v=successor[v]
        components.append((1,)+least_rotation(word))
    # Compress only the colour-token alphabet, preserving its order. Raw
    # colour masks remain in the output and therefore retain their meaning.
    def small_token(token):
        if token<3:return token
        color=token-3;at=0
        while palette[at]!=color:at+=1
        return at+3
    keys=[tuple(small_token(token) for token in component) for component in components]
    order=lexicographic_order(keys,len(palette)+3)
    return tuple(components[i] for i in order)


def code(rows,marked=None):
    """Complete marked/unmarked invariant in O_k(n) time and space."""
    n=len(rows);best=None
    for spine in product(*(row or (-1,) for row in rows)):
        extra=[(u,v) for u,row in enumerate(rows) for v in row if spine[u]!=v]
        count=len(extra)
        for ordering in permutations(extra):
            colors=[0]*n
            for i,(u,v) in enumerate(ordering):
                colors[u]|=1<<(2*i);colors[v]|=1<<(2*i+1)
            if marked is not None:
                u,v=marked;colors[u]|=1<<(2*count);colors[v]|=1<<(2*count+1)
            candidate=(count,partial_code(spine,colors))
            if best is None or candidate<best:best=candidate
    return best


def parent(rows):
    best_arc=best_code=None
    for u,row in enumerate(rows):
        if len(row)<2:continue
        for v in row:
            candidate=code(rows,(u,v))
            if best_code is None or candidate<best_code:best_code,best_arc=candidate,(u,v)
    return None if best_arc is None else remove_arc(rows,best_arc)


def child(rows,cap,after=None):
    """First/next child in this invariant's order, O_k(n^3) worst case."""
    if excess(rows)>=cap:return None
    target=code(rows);best_code=best=None
    for u,row in enumerate(rows):
        if not row:continue
        for v in range(len(rows)):
            if v in row:continue
            candidate=add_arc(rows,(u,v));candidate_code=code(candidate)
            if after is not None and candidate_code<=after:continue
            if best_code is not None and candidate_code>=best_code:continue
            if code(parent(candidate))==target:best,best_code=candidate,candidate_code
    return best


def successor(rows,cap):
    phase='after_entry' if excess(rows)%2==0 else 'after_exit'
    while True:
        if phase=='after_entry':
            nxt=child(rows,cap)
            if nxt is None:phase='exit'
            else:rows,phase=nxt,'entry'
        elif phase=='after_exit':
            previous_code=code(rows);par=parent(rows)
            if par is None:return None
            nxt=child(par,cap,previous_code)
            if nxt is None:rows,phase=par,'exit'
            else:rows,phase=nxt,'entry'
        elif phase=='entry':
            if excess(rows)%2==0:return rows
            phase='after_entry'
        else:
            if excess(rows)%2:return rows
            phase='after_exit'
