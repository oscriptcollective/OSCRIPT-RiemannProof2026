import itertools
I=[1,1j,-1,-1j]
def close(a,b): return abs(a-b)<1e-9
def solutions(n,w,vals=(0,1,2,3)):
    out=[]
    for j0 in vals:
        for f0 in vals:
            for j1 in vals:
                if j0==f0==j1: continue
                S0=I[j0]+I[f0]+I[j1]
                if abs(S0)<1e-9: continue
                def dfs(k,js,fs,S):   # triad k uses js[k], needs f_k, js[k+1]; target S
                    if k==n:
                        if js[n]==js[0] and close(S,S0): out.append((tuple(js[:n]),tuple(fs)))
                        return
                    for f in vals:
                        for jn in vals:
                            if k==n-1 and jn!=js[0]: continue
                            if js[k]==f==jn: continue
                            s=I[js[k]]+I[f]+I[jn]
                            if close(s,S): dfs(k+1,js+[jn],fs+[f],w*S)
                dfs(1,[j0,j1],[f0],w*S0)
    return out
def rot(c): j,f=c; return (j[1:]+j[:1], f[1:]+f[:1])
def ph(c,m): j,f=c; return (tuple((x+m)%4 for x in j), tuple((x+m)%4 for x in f))
for n in [2,3,4,5,6,8,12]:
    for w,lab in [(1j,"+i"),(-1j,"-i")]:
        sol=solutions(n,w)
        eq_i=sum(rot(c)==ph(c,1) for c in sol); eq_mi=sum(rot(c)==ph(c,3) for c in sol)
        r2=sum(rot(rot(c))==ph(c,2) for c in sol)
        def order(c):
            x=rot(c);k=1
            while x!=c: x=rot(x);k+=1
            return k
        ords={}
        for c in sol: o=order(c); ords[o]=ords.get(o,0)+1
        print(f"n={n:2d} linking {lab}: {len(sol):6d} configs | turn = cross seam (x i): {eq_i} | turn = x(-i): {eq_mi} | two turns = PRO/CON flip: {r2} | ring-turn orders {dict(sorted(ords.items()))}")
print("PRO/CON-only values, quarter-turn linking, n=4,8:",[len(solutions(n,1j,vals=(0,2))) for n in (4,8)])

print("\n--- mirror test on the n=4 ring ---")
sol=solutions(4,1j); st=set(sol); idx={c:i for i,c in enumerate(sol)}
def conj(c): j,f=c; return (tuple((-x)%4 for x in j), tuple((-x)%4 for x in f))   # i <-> -i : OMAL-CON <-> OMAL-PRO
def rev(c):                                   # reverse the ring's direction: triad k -> triad -k
    j,f=c; n=len(j)
    return (tuple(j[(-k+1)%n] for k in range(n)), tuple(f[(-k)%n] for k in range(n)))
M=lambda c: rev(conj(c))
print("mirror (conjugate + reverse) maps solutions to solutions:",all(M(c) in st for c in sol))
eq=[c for c in sol if rot(c)==ph(c,1)]
for name,S in [("16 seam-equivariant configs",eq),("all 152",sol)]:
    Sset=set(S)
    perm=lambda g: tuple(sorted((S.index(c),S.index(g(c))) for c in S)) if all(g(c) in Sset for c in S) else None
    gens=[rot,M]
    if any(perm(g) is None for g in gens): print(name,": not closed"); continue
    P=[dict(perm(g)) for g in gens]
    def comp(a,b): return {x:a[b[x]] for x in b}
    idp={x:x for x in range(len(S))}
    G=[idp]; frontier=[idp]
    while frontier:
        nf=[]
        for g in frontier:
            for p in P:
                h=comp(p,g)
                if h not in G: G.append(h); nf.append(h)
        frontier=nf
    def order(g):
        h=g;k=1
        while h!=idp: h=comp(g,h);k+=1
        return k
    print(f"  {name}: group from (ring turn, mirror) has {len(G)} elements, orders {sorted(order(g) for g in G)}; mirror^2 = identity: {comp(P[1],P[1])==idp}")
