"""balance.py -- the two-cost balance behind the square root. One command: py balance.py"""
import math, numpy as np
def primes(n):
    s=np.ones(n+1,bool); s[:2]=False
    for i in range(2,int(n**.5)+1):
        if s[i]: s[i*i::i]=False
    return [int(x) for x in np.nonzero(s)[0]]
def count(p,A,B):
    x=np.arange(p,dtype=np.int64); r=(x*x%p*x+A*x+B)%p
    sq=np.zeros(p,np.int64); sq[(x*x)%p]=1
    return int(np.where(r==0,1,2*sq[r]).sum())+1
P=[p for p in primes(3000) if p>=5]
print("Cost of a pair whose product is fixed at p:  C(m) = m + p/m")
for p in [101,1009,2999]:
    ms=np.arange(1,p+1); C=ms+p/ms; m=int(ms[np.argmin(C)])
    print(f"  p={p:5d}: best m = {m:3d} (sqrt p = {math.sqrt(p):6.2f}), least cost = {C.min():7.2f}, 2 sqrt p = {2*math.sqrt(p):7.2f}")
print("\nHow close do real curves come to the least cost 2 sqrt p?  max |a_p| / (2 sqrt p):")
for name,(A,B) in {"y^2=x^3+1":(0,1),"y^2=x^3-x":(-1,0),"y^2=x^3+x+1":(1,1)}.items():
    best=0;bp=0
    for p in P:
        if (4*A**3+27*B**2)%p==0: continue
        r=abs(p+1-count(p,A,B))/(2*math.sqrt(p))
        if r>best: best,bp=r,p
    print(f"  {name:14s} max ratio {best:.4f} at p = {bp}   (never above 1: the pair never unbalances)")
