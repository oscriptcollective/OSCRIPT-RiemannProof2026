# Triangular lattice on an L x L torus. Each site is PRO(+1) or CON(-1).
# Rule A: every triad is mixed (2-1), never 3-0.
# Rule B (Sarah's linking rule): two triads sharing an edge have OPPOSITE majorities.
import itertools, numpy as np
def tris(L):
    T=[]
    for x in range(L):
        for y in range(L):
            a=(x,y); b=((x+1)%L,y); c=(x,(y+1)%L); d=((x+1)%L,(y+1)%L)
            T.append((a,b,c)); T.append((b,d,c))   # up and down triangles
    return T
def edges_shared(T):
    E={}
    for i,t in enumerate(T):
        for e in itertools.combinations(sorted(t),2): E.setdefault(e,[]).append(i)
    return [v for v in E.values() if len(v)==2]
for L in [2,3,4]:
    sites=[(x,y) for x in range(L) for y in range(L)]; T=tris(L); P=edges_shared(T)
    nA=nAB=0; ex=None
    for bits in itertools.product([1,-1],repeat=L*L):
        s=dict(zip(sites,bits)); m=[sum(s[v] for v in t) for t in T]
        if any(abs(x)==3 for x in m): continue
        nA+=1
        if all(m[i]!=m[j] for i,j in P):
            nAB+=1; ex=ex or bits
    print(f"L={L}: {2**(L*L)} configs | rule A (all triads mixed): {nA} | A + linking rule B: {nAB}" + (f"  e.g. {ex}" if ex else ""))
