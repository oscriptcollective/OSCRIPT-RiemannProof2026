"""Two sides, one spectrum.
Supersingular elliptic curves mod p (their symmetries form the definite quaternion algebra ramified
exactly at p and at infinity: Deuring), joined by 2-isogenies, form a finite graph. Its eigenvalues are
3 plus the Hecke eigenvalues a_2 of the weight-2 modular forms of level p, which live on the hyperbolic
modular curve (Eichler; Jacquet-Langlands; Mestre). Checked here for p = 11, 23, 43, 47.
One command: python two_branes.py"""
import numpy as np
def run(p,start):
    n=next(a for a in range(2,p) if pow(a,(p-1)//2,p)==p-1)
    def mul(x,y): return ((x[0]*y[0]+n*x[1]*y[1])%p,(x[0]*y[1]+x[1]*y[0])%p)
    def add(*xs): return (sum(x[0] for x in xs)%p,sum(x[1] for x in xs)%p)
    def c(k): return (k%p,0)
    els=[(a,b) for a in range(p) for b in range(p)]
    def coeffs(X):
        X2=mul(X,X); X3=mul(X2,X)
        a=add(mul(c(-1),X2),mul(c(1488),X),c(-162000))
        b=add(mul(c(1488),X2),mul(c(40773375),X),c(8748000000))
        d=add(X3,mul(c(-162000),X2),mul(c(8748000000),X),c(-157464000000000))
        return a,b,d
    def roots(X):
        a,b,d=coeffs(X); out=[]
        for y in els:
            y2=mul(y,y)
            if add(mul(y2,y),mul(a,y2),mul(b,y),d)!=(0,0): continue
            m=1
            if add(mul(c(3),y2),mul(c(2),mul(a,y)),b)==(0,0):
                m=2
                if add(mul(c(6),y),mul(c(2),a))==(0,0): m=3
            out.append((y,m))
        return out
    seen=[c(start)]; E={}; i=0
    while i<len(seen):
        E[seen[i]]=roots(seen[i])
        for y,m in E[seen[i]]:
            if y not in seen: seen.append(y)
        i+=1
    idx={j:k for k,j in enumerate(seen)}; M=np.zeros((len(seen),)*2)
    for j,r in E.items():
        for y,m in r: M[idx[j],idx[y]]+=m
    return len(seen),np.sort(np.linalg.eigvals(M).real)
r2=np.sqrt(2); r5=np.sqrt(5); r3=np.sqrt(3)
for p,expect in [(11,[-2]),(23,[(-1-r5)/2,(-1+r5)/2]),(43,[-2,-r2,r2]),(47,None)]:
    k,ev=run(p,1728)
    e=f"expected 3 and {np.round(sorted(expect),3)}" if expect else "(level-47 forms: one Galois orbit of 4)"
    print(f"p={p}: {k} supersingular classes; graph eigenvalues {np.round(ev,3)};  {e}")
