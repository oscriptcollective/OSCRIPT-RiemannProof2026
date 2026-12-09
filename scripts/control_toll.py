"""
control_toll.py -- (1) Is 1/2 specific to a balanced mirror? (2) What is a fixed sqrt(x) toll?
One command:  py control_toll.py   (needs numpy)

PART 1 (control, predictions fixed first): partial sums S(x) of +/-1 sequences.
  one-sided (no mirror, all +1)          -> exponent 1
  rigid mirror (periodic, chi_-4)        -> exponent 0 (bounded)
  balanced, free phases (fair coin)      -> exponent 1/2
  imbalanced 51:49 coin                  -> 1/2 at small x, then 1 once x >> (1/0.02)^2 = 2500
  primes: Moebius mu(n), Liouville lambda(n) -> 1/2 (this is equivalent to RH; data only, not proof)
Exponent = slope of log max|S| over dyadic windows, x from 1e4 to 1e7.

PART 2 (hypothesis for the proof's m-independent sqrt(x)):
  Prime counting with prime powers (psi) and without (theta) differ by the prime
  squares p^2 <= x, a pair of EQUAL parts. That difference is ~ sqrt(x), fixed,
  with nothing to trade against. Prediction: (psi - theta)/sqrt(x) -> 1, and
  theta(x) - x sits on average at -sqrt(x) while psi(x) - x sits at 0.
"""
import numpy as np, math
X=10**7
rng=np.random.default_rng(2026)
# sieve: smallest prime factor
spf=np.zeros(X+1,np.int32)
for i in range(2,int(X**.5)+1):
    if spf[i]==0:
        blk=spf[i*i::i]; blk[blk==0]=i; spf[i*i::i]=blk
idx=np.arange(X+1); spf[(spf==0)&(idx>=2)]=idx[(spf==0)&(idx>=2)]
# Omega and mu by peeling smallest factors
Om=np.zeros(X+1,np.int8); sqf=np.ones(X+1,bool); n=idx.copy(); n[0]=1
last=np.zeros(X+1,np.int32)
active=n>1
while active.any():
    p=spf[n*(active)+(~active)]
    p=np.where(active,spf[np.where(active,n,1)],1)
    sqf&=~(active&(p==last))
    last=np.where(active,p,last); Om+=active; n=np.where(active,n//np.maximum(p,1),n); active=n>1
lam=np.where(Om%2==0,1,-1).astype(np.int64); lam[0]=0
mu=np.where(sqf,lam,0); mu[0]=0
seqs={
 "one-sided, all +1 (no mirror)": np.ones(X,np.int64),
 "rigid mirror: chi_-4 (periodic)": np.array([0,1,0,-1],np.int64)[np.arange(1,X+1)%4],
 "balanced coin 50:50": rng.choice([1,-1],X),
 "imbalanced coin 51:49": rng.choice([1,-1],X,p=[.51,.49]),
 "Moebius mu (primes)": mu[1:],
 "Liouville lambda (primes)": lam[1:],
}
def exponent(s,lo=4,hi=7):
    S=np.cumsum(s); xs=[];ys=[]
    for k in np.arange(lo,hi,0.25):
        a,b=int(10**k),int(10**(k+0.25))
        xs.append(math.log(b)); ys.append(math.log(max(1,np.abs(S[a:b]).max())))
    return np.polyfit(xs,ys,1)[0]
print("PART 1: growth exponent of the partial sums, x = 1e4 .. 1e7")
for name,s in seqs.items():
    if "coin" in name:
        pr=[.51,.49] if "51" in name else [.5,.5]
        es=[exponent(np.random.default_rng(k).choice([1,-1],X,p=pr)) for k in range(12)]
        print(f"   {name:34s} {np.mean(es):+.3f} (mean of 12 runs, spread {np.std(es):.3f})")
    else:
        e=exponent(s); print(f"   {name:34s} {e:+.3f}")
eb_small=exponent(seqs["imbalanced coin 51:49"],2,3.3); eb_big=exponent(seqs["imbalanced coin 51:49"],5,7)
print(f"   51:49 coin, x = 1e2..2e3 : {eb_small:+.3f}   x = 1e5..1e7 : {eb_big:+.3f}   (crossover predicted at x ~ 2500)")

print("\nPART 2: the fixed toll of the prime squares")
isprime=(spf==idx)&(idx>=2)
logp=np.where(isprime,np.log(np.maximum(idx,1)),0.0)
# psi: add log p at every prime power
vm=logp.copy()
for p in np.nonzero(isprime[:int(X**.5)+1])[0]:
    q=p*p
    while q<=X: vm[q]+=math.log(p); q*=p
theta=np.cumsum(logp); psi=np.cumsum(vm)
for x in [10**4,10**5,10**6,10**7]:
    print(f"   x = {x:>10,d}: (psi - theta)/sqrt(x) = {(psi[x]-theta[x])/math.sqrt(x):.4f}   squares + cubes predict 1 + x^(-1/6) = {1+x**(-1/6):.4f}")
xs=np.unique(np.logspace(3,7,4000).astype(int))
t_off=np.mean((theta[xs]-xs)/np.sqrt(xs)); p_off=np.mean((psi[xs]-xs)/np.sqrt(xs))
print(f"   average of (theta(x) - x)/sqrt(x) over 1e3..1e7: {t_off:+.3f}   (prediction -1)")
print(f"   average of (psi(x)   - x)/sqrt(x) over 1e3..1e7: {p_off:+.3f}   (prediction  0)")
