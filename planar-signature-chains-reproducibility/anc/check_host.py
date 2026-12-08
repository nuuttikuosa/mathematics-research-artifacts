"""Finite checks for the geometric fan conditions and the host J.

Run python check_host.py 6 7 8 9 with Python 3.10+ and NetworkX.
Adapted from the independent review script in fan_note_package.zip.
"""
import sys, math, itertools, networkx as nx
from corr import E
from host import build_host, build_linear, g
ZETA=3.182
def compressed_cells(p):
    B=2*p-1; cells=['Q']*B
    for q in range(2,p-1): cells+=[('E',q)]+['Q']*min(q-2,p-q-2)
    return cells,B
def faces_of(emb):
    seen=set(); F=[]
    for u,v in emb.edges():
        if (u,v) in seen: continue
        f=emb.traverse_face(u,v,mark_half_edges=seen); F.append(f)
    return F
def three_connected(G):
    if G.number_of_nodes()<4 or not nx.is_biconnected(G): return False
    return all(nx.is_biconnected(G.subgraph([w for w in G if w!=v])) for v in G)

def expected_faces(p, cells):
    """The actual face list specified in the proof, with two caps."""
    circumference = len(cells)
    faces, top, bottom = [], [], []
    for s, cell in enumerate(cells):
        left = [None] + [E(s, i) for i in range(1, p+1)]
        right = [None] + [E((s+1) % circumference, i) for i in range(1, p+1)]
        top.append(left[1])
        bottom.append(left[p])
        if cell == 'Q':
            first_spectator = 1
        else:
            q = cell[1]
            width = 2*q
            def at(x, y):
                return g(s, x, y)
            top.extend([at(1,2)] + [at(x,1) for x in range(1,width+1)])
            for x in range(1,width):
                for y in range(1,width):
                    a,b,c,d = at(x,y),at(x+1,y),at(x+1,y+1),at(x,y+1)
                    if x==y and x in (1,width-1):
                        faces.extend([[a,b,c],[a,c,d]])
                    else:
                        faces.append([a,b,c,d])
            for i in range(1,q):
                faces.append([left[i],at(1,2*i),at(1,2*i+1),at(1,2*i+2),left[i+1]])
                faces.append([right[i],at(width,2*i-1),at(width,2*i),at(width,2*i+1),right[i+1]])
            faces.append([left[q]] + [at(x,width) for x in range(1,width+1)]
                         + [at(width,width-1),right[q],right[q+1],left[q+1]])
            first_spectator = q+1
        for i in range(first_spectator,p):
            faces.append([left[i],right[i],right[i+1],left[i+1]])
    return faces + [top,bottom]

def boundary_edges(f):
    return frozenset(frozenset((a,b)) for a,b in zip(f,f[1:]+f[:1]))

def run(p):
    cells,B=compressed_cells(p)
    J,N,L=build_host(p,cells)
    res={}
    res['simple']=nx.number_of_selfloops(J)==0
    res['min degree']=min(d for _,d in J.degree())
    res['3-connected']=three_connected(J)
    ok,emb=nx.check_planarity(J); res['planar']=ok
    F=faces_of(emb); res['Euler V-E+F']=J.number_of_nodes()-J.number_of_edges()+len(F)
    Fs=[set(f) for f in F]
    face_edges = [boundary_edges(f) for f in F]
    assert set(face_edges) == {boundary_edges(f) for f in expected_faces(p,cells+['Q']*2)}
    assert all(len(f) == len(s) for f,s in zip(F,Fs))
    res['embedding has the listed face boundaries']=True
    for i, face in enumerate(Fs):
        for j in range(i+1, len(Fs)):
            shared = face & Fs[j]
            assert len(shared) <= 1 or frozenset(shared) in face_edges[i] & face_edges[j]
    res['face intersections are empty, a vertex, or a common edge']=True
    top={E(s,1) for s in range(L)}; bot={E(s,p) for s in range(L)}
    X=[k for k,f in enumerate(Fs) if top<=f]; Yf=[k for k,f in enumerate(Fs) if bot<=f]
    res['x: exactly one face contains the whole top track']=(len(X)==1)
    res['x contains no bottom vertex']=not (Fs[X[0]]&bot)
    res['y: exactly one face contains the whole bottom track']=(len(Yf)==1)
    res['x != y']=X[0]!=Yf[0]
    x,y=('F',X[0]),('F',Yf[0])
    R=nx.Graph()
    for k,f in enumerate(F):
        for v in f: R.add_edge(('F',k),v)
    # gamma_s through the faces of the cell to the LEFT of seam s
    def incell(f,c):
        allowed={c%L,(c+1)%L}
        return all((v[1]%L in allowed) if v[0]!='g' else (v[1]==c%L) for v in f)
    def gamma(s):
        path=[x]
        for i in range(1,p+1):
            path.append(E(s,i))
            if i<p:
                cand=[k for k,f in enumerate(Fs) if E(s,i) in f and E(s,i+1) in f and incell(f,s-1)]
                assert len(cand)==1,(s,i,cand); path.append(('F',cand[0]))
        return path+[y]
    fan=[0]+list(range(B,N+1)); G=[gamma(s) for s in fan]; m=len(fan)-1
    res['each gamma a radial x-y path, length 2p, internal order p']=all(
        len(set(P))==len(P) and all(R.has_edge(a,b) for a,b in zip(P,P[1:])) and len(P)-1==2*p
        and sum(1 for v in P[1:-1] if v[0]!='F')==p for P in G)
    inner=[set(P[1:-1]) for P in G]
    res['pairwise internally disjoint']=all(not (A&Bx) for A,Bx in itertools.combinations(inner,2))
    # rotation at x: order of the first primal nodes along the boundary of face x
    bx=F[X[0]]; order=[v[1] for v in bx if v[0]=='e' and v[2]==1]
    k0=order.index(0); cyc=order[k0:]+order[:k0]
    res['top vertices appear in seam order around x (so fan paths consecutive in rotation)']=(
        cyc==list(range(L)) or cyc==[0]+list(range(L-1,0,-1)))
    res['dist_R(x,y) = 2p (fan paths are geodesics)']=nx.shortest_path_length(R,x,y)==2*p
    # discs as unions of closed radial faces: J-edges adjacent through radial edges (u,f) off the noose
    def edges_inside(PA,PB,seed):
        noose={frozenset(e) for P in (PA,PB) for e in zip(P,P[1:])}
        A=nx.Graph(); A.add_nodes_from(frozenset(e) for e in J.edges())
        for k,f in enumerate(F):
            n=len(f)
            for j in range(n):
                u=f[j]; e1=frozenset((f[j-1],u)); e2=frozenset((u,f[(j+1)%n]))
                if frozenset((u,('F',k))) not in noose: A.add_edge(e1,e2)
        comps=list(nx.connected_components(A)); assert len(comps)==2,len(comps)
        return next(C for C in comps if frozenset(seed) in C)
    Lam=edges_inside(G[0],G[-1],(E(B,1),E(B,2)))
    Yedges={frozenset(e) for e in build_linear(p,cells).edges()}
    res['J[Lambda] = corridor Y (edges)']=(Lam==Yedges)
    nv=len({v for e in Lam for v in e}); res['|V(J[Lambda])|']=nv
    # each Lambda_a (a>=2) is exactly the a-th cell after the initial run, and linked
    first = edges_inside(G[0], G[1], (E(0,1), E(0,2)))
    first_prefix = {frozenset(e) for e in build_linear(p,cells[:B]).edges()}
    res['first disc equals the initial run']=first == first_prefix
    lin=True; cellok=True; prefok=first == first_prefix
    for a in range(2,m+1):
        s0,s1=fan[a-1],fan[a]
        La=edges_inside(G[a-1],G[a],(E(s0,1),E(s0,2)))
        Ce={frozenset(e) for e in build_linear(p,[cells[s0]],offset=s0).edges()}
        cellok&=(La==Ce)
        H=nx.Graph(); H.add_edges_from(tuple(e) for e in La)
        Hs=H.copy(); Hs.add_edges_from(('S',E(s0,i)) for i in range(1,p+1)); Hs.add_edges_from((E(s1,i),'T') for i in range(1,p+1))
        lin&=(len(list(nx.node_disjoint_paths(Hs,'S','T')))==p)
        PA=edges_inside(G[0],G[a],(E(0,1),E(0,2)))
        Pe={frozenset(e) for e in build_linear(p,cells[:s1]).edges()}
        prefok&=(PA==Pe)
    res['each Lambda_a (a>=2) is one cell']=cellok
    res['consecutive paths linked (p disjoint paths in Lambda_a)']=lin
    res['A_a = corridor prefix Y_1...Y_{B+a-1}']=prefok
    r=2*p; k=r+math.ceil(ZETA*math.sqrt(nv))+1; q=math.floor(((k-r)/ZETA)**2)
    res['parameters r=2p, k, q']=(r,k,q); res['b=2p<=r, |V(Lambda)|<=q, q>=2r, k>r']=(2*p<=r and nv<=q and q>=2*r and k>r)
    res['fan length m']=m
    assert m==1+(p-2)**2//4
    assert m == (2*p)**2//16-p+2
    assert all(value is not False for value in res.values())
    assert res['min degree'] == 3 and res['Euler V-E+F'] == 2
    return res
if __name__=="__main__":
    for p in map(int,sys.argv[1:]):
        print(f"--- p={p}")
        for k,v in run(p).items(): print(f"  {k}: {v}")
