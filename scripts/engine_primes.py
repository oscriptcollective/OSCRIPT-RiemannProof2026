"""
engine_primes.py -- Where the proof draws its divisibility: inert primes = quaternionic = quarter turn
                    = balanced at BOTH places (p-adic slopes 1/2,1/2 and size sqrt p).
One command: py engine_primes.py  (needs numpy)
"""
import numpy as np, math
def primes(n):
    s=np.ones(n+1,bool); s[:2]=False
    for i in range(2,int(n**.5)+1):
        if s[i]: s[i*i::i]=False
    return [int(x) for x in np.nonzero(s)[0]]
def count(p,A,B):
    x=np.arange(p,dtype=np.int64); r=(x*x%p*x+A*x+B)%p
    sq=np.zeros(p,np.int64); sq[(x*x)%p]=1
    return int(np.where(r==0,1,2*sq[r]).sum())+1
def chi(d,p):   # Kronecker symbol (-d / p) for odd p not dividing d
    return 1 if pow((-d)%p,(p-1)//2,p)==1 else -1
cases=[("y^2 = x^3 + 1", 0,1, 3, "Q(sqrt -3)"),("y^2 = x^3 - x",-1,0, 4, "Q(i)")]
P=[p for p in primes(3000) if p>=5]
for name,A,B,d,K in cases:
    rows={"inert":[0,0,0,0,0],"split":[0,0,0,0,0]}
    # [count, slopes(1/2,1/2), angle 90, proof weight 1-chi = 2, never any p-torsion over F_{p^k} (checked to k=60 for inert; exact order for split)]
    for p in P:
        c=chi(d,p); kind="inert" if c==-1 else "split"
        a=p+1-count(p,A,B)
        half = (a%p==0)                       # Newton polygon of X^2 - aX + p
        quarter = (a==0)
        weight2 = (1-c)==2
        # p-torsion ever? N_k = p^k + 1 - (alpha^k + conj^k); mod p: 1 - s_k with s_k = a s_{k-1} - p s_{k-2}
        # mod p, s_k = alpha^k + conj^k. Ordinary: conj = 0 mod p, so s_k = a^k and p-torsion appears
        # at k = order of a mod p. Supersingular: a = 0 so s_k = 0 mod p for all k (check directly).
        tors=False
        if a%p:
            k=1; x=a%p
            while x!=1: x=x*a%p; k+=1
            s0,s1=2,a                          # confirm with the exact recurrence up to that k
            for _ in range(k-1): s0,s1=s1,(a*s1-p*s0)%p
            tors = (1-s1)%p==0
        else:
            s0,s1=2,a
            for _ in range(60):
                tors |= (1-s1)%p==0; s0,s1=s1,(a*s1-p*s0)%p
        r=rows[kind]; r[0]+=1; r[1]+=half; r[2]+=quarter; r[3]+=weight2; r[4]+= (not tors)
    print(f"{name}   (CM field K = {K}), primes 5..3000")
    print("   kind    primes  p-adic slopes 1/2,1/2  angle exactly 90  proof weight 1-chi=2  never any p-torsion")
    for kind,r in rows.items():
        print(f"   {kind:6s} {r[0]:7d}  {r[1]:20d}  {r[2]:16d}  {r[3]:19d}  {r[4]:18d}")
print("""
Reading: at an inert prime the p-adic sizes of the Frobenius pair are p^(-1/2) and p^(-1/2):
balanced at the finite place, exactly as |alpha| = sqrt(p) balances it at the infinite place.
At a split prime they are 1 and p^(-1): one side carries all the divisibility.""")
# product formula check for one inert and one split prime of y^2=x^3+1
for p in [5,7]:
    a=p+1-count(p,0,1)
    if a%p==0: v=(0.5,0.5)
    else: v=(0,1)
    print(f"p={p}: a={a}, p-adic valuations of the pair {v}; |alpha|_inf * |alpha|_p for each:",
          [round(math.sqrt(p)*p**(-vi),4) for vi in v])
