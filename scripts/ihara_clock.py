import numpy as np
from math import gcd
from functools import reduce
n=144; S=[12,19,34,38,48,57,72,87,91,106]
C=sorted(set([a%n for a in S]+[(-a)%n for a in S]))
print("connection set (+-arcs):",C," degree",len(C))
def eig(C):
    j=np.arange(n); return np.array([sum(np.cos(2*np.pi*c*jj/n) for c in C) for jj in j])
lam=eig(C); d=len(C); bound=2*np.sqrt(d-1)
print("Ramanujan bound",round(bound,3))
big=[(j,round(float(l),3)) for j,l in enumerate(lam) if abs(l)>bound+1e-9]
nt=[x for x in big if x[0]!=0]
print("eigenvalues beyond bound:",big)
print(f"non-trivial eigenvalues beyond bound: {len(nt)} -> non-trivial off-circle poles {2*len(nt)};  incl. trivial: {2*len(big)}")
# what the paper's table lists
print("largest non-trivial:",sorted([x[1] for x in nt],key=abs,reverse=True)[:6])
# NULL: random connected circulants of the same shape: 7 distinct +- pairs (a in 1..71) plus the seam arc 72  (degree 15)
rng=np.random.default_rng(2); cnt=[]
jj=np.arange(n)
for _ in range(20000):
    a=rng.choice(np.arange(1,72),7,replace=False); Cr=list(a)+list(n-a)+[72]
    if reduce(gcd,Cr+[n])!=1: continue
    l=np.cos(2*np.pi*np.outer(jj,Cr)/n).sum(1)
    cnt.append(2*int(np.sum(np.abs(l[1:])>bound+1e-9)))
cnt=np.array(cnt); obs=2*len(nt)
print(f"\nNULL: {len(cnt)} random connected degree-15 circulants on Z/144 with the seam arc:")
print(f"  non-trivial off-circle poles: mean {cnt.mean():.2f}, sd {cnt.std():.2f}; P(>= {obs}) = {np.mean(cnt>=obs):.3f}; P(== {obs}) = {np.mean(cnt==obs):.3f}")
v,c=np.unique(cnt,return_counts=True); print("  distribution:",dict(zip(v.tolist(),c.tolist())))
# and random 15-regular graphs (the paper's null), quick: configuration model via networkx if available
try:
    import networkx as nx
    r=[]
    for s in range(200):
        G=nx.random_regular_graph(15,144,seed=s); ev=np.linalg.eigvalsh(nx.to_numpy_array(G))
        r.append(2*int(np.sum(np.abs(ev[:-1])>bound+1e-9)))
    print(f"paper's null (random 15-regular graphs, 200): mean {np.mean(r):.2f}")
except ImportError: print("(networkx not installed; paper reports mean 2.01 for random regular graphs)")
