"""The olindromic residue. One command: python olindrome.py
Lines 1..n..1, their mirrors (n+1 minus each entry), and the triad residue
(two alike minus the odd one out), then the nesting chains."""
from sympy import factorint, isprime
import random
f=lambda n:n*n-n+1
print("height  column sum  residue  = n^2-n+1  factors")
for n in range(1,14):
    A=list(range(1,n+1))+list(range(n-1,0,-1)); B=[n+1-a for a in A]
    R=sum(2*a-b for a,b in zip(A,B))
    print(f"{n:6d}  {set(a+b for a,b in zip(A,B))!s:10s}  {R:7d}  {f(n):9d}  {factorint(R)}")
print("\nSylvester nesting (residue becomes next height): ",end="")
s=2; seq=[]
for _ in range(6): seq.append(s); s=f(s)
print(seq, " partial sums of 1/s:", [round(sum(1/x for x in seq[:k]),6) for k in range(1,7)])
print("\nThree-triads nesting (3 x residue becomes next height):")
h=2
for lev in range(6):
    r=f(h); print(f"  level {lev}: height {h}, residue {r}, prime: {isprime(r)}"); h=3*r
random.seed(1)
print("\nChance a residue of this shape is prime, by size (control):")
for lo in [10**2,10**5,10**10,10**22]:
    xs=[(random.randrange(lo,10*lo)//3)*3 for _ in range(4000)]
    print(f"  heights ~{lo:.0e}: {sum(isprime(f(x)) for x in xs)/4000:.3f}")
