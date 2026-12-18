import itertools
# Necklace: n triads in a ring; triad k = (j_k, f_k, j_{k+1}) with joint vertices shared by neighbours, f_k free.
for n in [2,3,4,5,6,8]:
    ok=0; total=0
    for bits in itertools.product([1,-1],repeat=2*n):
        j=bits[:n]; f=bits[n:]
        m=[j[k]+f[k]+j[(k+1)%n] for k in range(n)]
        if any(abs(x)==3 for x in m): continue
        total+=1
        if all(m[k]!=m[(k+1)%n] for k in range(n)): ok+=1
    print(f"ring of {n} triads (each linked to 2): mixed configs {total}, alternating-majority configs {ok}")
