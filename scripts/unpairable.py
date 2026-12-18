"""
unpairable.py -- Observation B. For each gap g in {2,4,6}, build the reflection network on primes
5 <= p <= x: join primes a < b when their midpoint c = (a+b)/2 is a gap-g centre (c - g/2 and c + g/2
both prime). Find a maximum matching. Compare the unmatched count with the mod-12 race imbalance.
One command: py unpairable.py  (needs numpy, networkx). ~1-3 minutes.
"""
import numpy as np, networkx as nx, time
from networkx.algorithms.bipartite import hopcroft_karp_matching
def sieve(n):
    s=np.ones(n+1,bool); s[:2]=False
    for i in range(2,int(n**.5)+1):
        if s[i]: s[i*i::i]=False
    return s
pairing={2:{1:11,11:1,5:7,7:5},4:{1:5,5:1,7:11,11:7},6:{5:11,11:5,1:7,7:1}}
for x in [10_000, 30_000, 100_000]:
    S=sieve(2*x+10); P=[p for p in range(5,x+1) if S[p]]; Pa=np.array(P)
    cnt={r:int(np.sum(Pa%12==r)) for r in (1,5,7,11)}
    for g in (2,4,6):
        h=g//2
        centres=np.array([c for c in range(5,x+1) if S[c-h] and S[c+h] and c-h>=5])
        G=nx.Graph(); G.add_nodes_from(P)
        E=0
        for i,a in enumerate(P):
            # b = 2c - a > a with c a centre and b <= x
            for c in centres[(centres>a)&(centres<=(a+x)//2)]:
                b=2*c-a
                if b<=x and S[b] and b!=a: G.add_edge(a,b); E+=1
        unmatched=0
        for comp in nx.connected_components(G):
            H=G.subgraph(comp)
            if H.number_of_edges()==0: unmatched+=len(comp); continue
            side={r for r in (1,5,7,11) if r<pairing[g][r]}
            top={v for v in comp if v%12 in side}
            M=hopcroft_karp_matching(H,top_nodes=top)
            unmatched+=len(comp)-len(M)
        pairs=sorted({tuple(sorted((r,pairing[g][r]))) for r in (1,5,7,11)})
        imb=sum(abs(cnt[r]-cnt[s]) for r,s in pairs)
        detail=" + ".join(f"|pi(x;12,{r})-pi(x;12,{s})|={abs(cnt[r]-cnt[s])}" for r,s in pairs)
        print(f"x={x:>7,d} gap {g}: edges {E:>9,d}  unmatched {unmatched:>4d}   race imbalance {imb:>4d} ({detail})  equal: {unmatched==imb}")
