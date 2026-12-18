"""
abc_multiplicity.py -- abc is a bound on MULTIPLICITY, the thing the Riemann proof had to build.
One command:  py abc_multiplicity.py   (needs numpy, sympy). ~1 minute.

PART 1 (polynomials, the easy world): Mason-Stothers. For coprime polynomials a + b = c,
   max degree <= (number of distinct roots of abc) - 1.
   Its proof is Stepanov-like: the Wronskian W = a b' - a' b has degree <= deg a + deg b - 1,
   and every root of abc with multiplicity k divides W at least k-1 times. Multiplicity, counted
   by the derivative, cannot exceed the degree. We check both facts on random examples.
PART 2 (integers, the hard world): no derivative. abc says c <= rad(abc)^(1+eps).
   Quality q = log c / log rad(abc). Excess multiplicity = log(abc) - log rad(abc)
   = sum over p of (k_p - 1) log p. We measure how far integers push it, for every coprime
   triple with c <= 30,000, and how the number of 'hits' (rad(abc) < c) grows with N.
"""
import numpy as np, math, random, sympy as sp
x=sp.symbols('x'); random.seed(1)
print("PART 1: Mason-Stothers over the rationals (polynomials)")
def randpoly(d): return sp.Poly(sum(random.randint(-3,3)*x**i for i in range(d))+x**d, x)
ok_mason=ok_wr=0; valid=0; trials=200
for t in range(trials):
    # build a, b with repeated roots so multiplicity is present
    f,g,h=randpoly(random.randint(1,2)),randpoly(random.randint(1,2)),randpoly(random.randint(1,3))
    a=f**random.randint(2,4); b=-(g**random.randint(2,3))*h
    c=a+b
    if sp.gcd(a,b).degree()>0 or c.degree()<1 or c.is_zero: continue
    valid+=1
    abc=a*b*c; rad=sp.Poly(sp.quo(abc.as_expr(),sp.gcd(abc,abc.diff(x)).as_expr()),x)
    n0=rad.degree(); m=max(a.degree(),b.degree(),c.degree())
    ok_mason += m<=n0-1
    W=a*b.diff(x)-a.diff(x)*b
    # every root of abc with multiplicity k divides W k-1 times  <=>  abc/rad divides W
    ok_wr += sp.rem(W, sp.Poly(sp.quo(abc.as_expr(),rad.as_expr()),x)).is_zero
print(f"   random examples with repeated roots: Mason-Stothers holds {ok_mason}/{valid}; "
      f"multiplicity divides the Wronskian {ok_wr}/{valid}")

print("\nPART 2: integers, every coprime a + b = c with c <= 30,000")
N=30000
rad=np.ones(N+1,dtype=np.int64)
for p in range(2,N+1):
    if rad[p]==1 and p>1:
        rad[p::p]*=p
qs=[]; hits_at={}; nhits=0; best=[]
checkpoints=[1000,2000,4000,8000,16000,30000]
for c in range(3,N+1):
    a=np.arange(1,(c+1)//2); a=a[np.gcd(a,c)==1]; b=c-a
    r=rad[a].astype(float)*rad[b]*rad[c]
    q=math.log(c)/np.log(r)
    h=q>1; nhits+=int(h.sum())
    for i in np.nonzero(q>1.3)[0]: best.append((float(q[i]),int(a[i]),int(b[i]),c))
    if c in checkpoints: hits_at[c]=nhits
best.sort(reverse=True)
print("   top triples by quality:")
for q,a,b,c in best[:6]:
    print(f"     q = {q:.4f}   {a} + {b} = {c}   rad(abc) = {int(rad[a]*rad[b]*rad[c])}")
print("   hits (rad(abc) < c) up to N:")
xs=[];ys=[]
for n_,h_ in hits_at.items():
    print(f"     N = {n_:6d}: {h_:5d}"); xs.append(math.log(n_)); ys.append(math.log(h_))
slope=np.polyfit(xs,ys,1)[0]
print(f"   growth exponent of the hit count: {slope:.3f}")
print("\nReading: in polynomials the derivative turns multiplicity into divisibility of W, whose degree")
print("caps it (same shape as Stepanov). Integers have no derivative; abc asks that multiplicity stay")
print("bounded anyway. The best integer triple uses quality only up to the value printed above.")
