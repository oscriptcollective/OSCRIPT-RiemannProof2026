"""
evert_twice.py -- Can the clock's mirrors be everted into the double cover?
One command: py evert_twice.py  (no packages needed beyond python)

The four prime lanes mod 12 are (Z/12)* = {1,5,7,11}: every element squares to 1 (Part VIII).
These are the symmetries of the field Q(zeta_12) = Q(sqrt -1, sqrt -3), Galois group V4.
Evert once = apply a mirror; evert twice = identity. That is the V4 (mirror) world.
The double cover would lift V4 to Q8: each mirror becomes a quarter turn, and twice gives -1.

Test (Witt 1936): a biquadratic field Q(sqrt a, sqrt b) lies inside a Q8 extension of Q
iff the forms <a, b, ab> and <1, 1, 1> are isometric over Q, i.e. same signature and the
same Hasse invariant at every prime. Prediction is NOT obvious in advance for the clock field;
controls: Dedekind's classic Q(sqrt 2, sqrt 3) (known to lift) and a grid of fields.
"""
from itertools import combinations
from math import gcd
def legendre(a,p): a%=p; return 0 if a==0 else (1 if pow(a,(p-1)//2,p)==1 else -1)
def split(a,p):
    k=0
    while a%p==0: a//=p; k+=1
    return k,a
def hilbert(a,b,p):
    if p==0: return -1 if (a<0 and b<0) else 1          # infinite place
    al,u=split(a,p); be,v=split(b,p)
    if p!=2:
        e=(p-1)//2
        return (-1)**(al*be*e) * legendre(u,p)**be * legendre(v,p)**al
    eps=lambda x: ((x-1)//2)%2; om=lambda x: ((x*x-1)//8)%2
    return (-1)**((eps(u)*eps(v)+al*om(v)+be*om(u))%2)
def primes_of(*xs):
    s={2}
    for x in xs:
        x=abs(x); d=2
        while d*d<=x:
            while x%d==0: s.add(d); x//=d
            d+=1
        if x>1: s.add(x)
    return sorted(s)
def hasse(form,p):
    r=1
    for x,y in combinations(form,2): r*=hilbert(x,y,p)
    return r
def lifts_to_Q8(a,b):
    f=[a,b,a*b]
    if any(x<0 for x in f): return False,"signature (fails at infinity)"
    for p in primes_of(a,b):
        if hasse(f,p)!=1: return False,f"Hasse invariant at p={p}"
    return True,"all places agree"
print("Witt test: does Q(sqrt a, sqrt b) sit inside a Q8 extension?")
cases=[(-1,-3,"the clock field Q(zeta_12): lanes mod 12"),(2,3,"Dedekind 1886 (known: yes)"),
       (-1,2,"Q(zeta_8): lanes mod 8"),(-1,-2,"Q(sqrt-1, sqrt-2)"),(2,5,"Q(sqrt2, sqrt5)"),(3,5,"Q(sqrt3, sqrt5)")]
for a,b,name in cases:
    ok,why=lifts_to_Q8(a,b); print(f"   ({a:>2},{b:>2})  {name:40s} -> {'LIFTS' if ok else 'no'}  [{why}]")
# grid census
real=[(a,b) for a in range(2,30) for b in range(a+1,30) if all(int(x**.5)**2!=x for x in (a,b,a*b))
      and all(not (x%4==0 and int((x//4)**.5)**2==x//4) for x in (a,b))]
nl=sum(lifts_to_Q8(a,b)[0] for a,b in real)
cplx=[(a,b) for a in range(-29,0) for b in range(2,30)]
nc=sum(lifts_to_Q8(a,b)[0] for a,b in cplx)
print(f"\nCensus: real biquadratic fields tested {len(real)}, lifting {nl};  fields with a complex mirror tested {len(cplx)}, lifting {nc}")

print("\nWhy, in group terms: count the mirrors (elements of order 2)")
def qmul(x,y):
    a1,b1,c1,d1=x; a2,b2,c2,d2=y
    return (a1*a2-b1*b2-c1*c2-d1*d2,a1*b2+b1*a2+c1*d2-d1*c2,a1*c2-b1*d2+c1*a2+d1*b2,a1*d2+b1*c2-c1*b2+d1*a2)
Q8=[(s*(i==0),s*(i==1),s*(i==2),s*(i==3)) for i in range(4) for s in (1,-1)]
one=(1,0,0,0)
def order(g):
    x=g;n=1
    while x!=one: x=qmul(x,g); n+=1
    return n
inv=[g for g in Q8 if order(g)==2]
print(f"   Q8 has {len(inv)} mirror: {inv} -- the sign itself, central")
print("   So in any Q8 world, every reflection must be the sign. Complex conjugation is a reflection")
print("   (order 2), so it must act as -1, which is invisible on the V4 quotient: the V4 field must be")
print("   totally real. The clock field Q(zeta_12) contains complex conjugation as a genuine mirror:")
print("   on the lanes it is multiplication by 11 = -1 mod 12, i.e. the gap-2 (twin prime) pairing.")
print("\n   Check: gap-2 pairing of lanes is x -> 11x mod 12:", {x:(11*x)%12 for x in (1,5,7,11)})
