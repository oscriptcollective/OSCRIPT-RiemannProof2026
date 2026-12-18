"""
polar_seam.py -- The Riemann hypothesis for curves as a circle, and the quaternionic quarter turn.
One command:  py polar_seam.py   (needs numpy, matplotlib). Writes polar_seam.png.

For an elliptic curve E over F_p, count points N_p. Then a_p = p + 1 - N_p, and the
two Frobenius numbers alpha, conj(alpha) are the roots of X^2 - a_p X + p.
Their product is p (fixed). The Riemann hypothesis for curves (Hasse 1933) says
they are balanced: |alpha| = |conj alpha| = sqrt(p), i.e. they sit on a circle.

PRE-REGISTERED TEST: curves whose endomorphisms are quaternionic at p
(supersingular primes; Deuring) should have Frobenius at EXACTLY the quarter
turn (angle 90 deg, alpha^2 = -p: a quarter turn whose square is the sign -1,
like the horizon map F with F^2 = parity). Ordinary primes should not.
Fails if any supersingular prime >= 5 gives an angle other than 90 deg, or if
ordinary primes pile up at 90 deg.
"""
import numpy as np, math
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
def primes(n):
    s=np.ones(n+1,bool); s[:2]=False
    for i in range(2,int(n**.5)+1):
        if s[i]: s[i*i::i]=False
    return [int(x) for x in np.nonzero(s)[0]]
def count(p,A,B):
    # points on y^2 = x^3 + A x + B over F_p (p odd), via Legendre symbols
    x=np.arange(p,dtype=np.int64); r=(x*x%p*x+A*x+B)%p
    sq=np.zeros(p,np.int64); sq[(x*x)%p]=1
    nsol=np.where(r==0,1,2*sq[r])
    return int(nsol.sum())+1
curves={"y^2 = x^3 + 1   (j=0, CM by Z[w]; quaternionic at p = 2 mod 3)":(0,1),
        "y^2 = x^3 - x   (j=1728, CM by Z[i]; quaternionic at p = 3 mod 4)":(-1,0),
        "y^2 = x^3 + x + 1  (no CM; quaternionic only at rare primes)":(1,1)}
P=[p for p in primes(3000) if p>=5]
fig,axs=plt.subplots(1,3,figsize=(15,6.2),subplot_kw={"projection":"polar"})
summary=[]
for ax,(name,(A,B)) in zip(axs,curves.items()):
    th_ss=[];th_ord=[];hasse=True;nss=0;ss_quarter=0;ord_quarter=0
    for p in P:
        if (4*A**3+27*B**2)%p==0: continue
        a=p+1-count(p,A,B)
        hasse&= a*a<=4*p
        disc=a*a-4*p
        alpha=complex(a/2, math.sqrt(-disc)/2)
        theta=math.atan2(alpha.imag,alpha.real)
        r=abs(alpha)/math.sqrt(p)
        if a%p==0:   # supersingular
            nss+=1; th_ss.append(theta); ss_quarter+= abs(theta-math.pi/2)<1e-12
        else:
            th_ord.append(theta); ord_quarter+= abs(theta-math.pi/2)<1e-12
    ax.scatter(th_ord,[1]*len(th_ord),s=4,alpha=.35,c="#4a7bd0",label="ordinary (commutative)")
    ax.scatter([-t for t in th_ord],[1]*len(th_ord),s=4,alpha=.35,c="#4a7bd0")
    ax.scatter(th_ss+[-t for t in th_ss],[1.0]*2*len(th_ss),s=60,c="#d0502a",marker="*",label="supersingular (quaternionic)")
    ax.set_ylim(0,1.08); ax.set_yticks([]); ax.set_xticks(np.radians([0,90,180,270])); ax.set_xticklabels(["0","90 deg","180","270"]); ax.grid(alpha=.25); ax.set_title(name.split("(")[0].strip(),fontsize=12,pad=22)
    summary.append((name,len(th_ord)+nss,hasse,nss,ss_quarter,ord_quarter))
fig.legend(*axs[0].get_legend_handles_labels(),loc="lower center",ncol=2,fontsize=11,frameon=False)
fig.suptitle("Frobenius pairs, scaled by sqrt(p), for every prime from 5 to 3000: all on the unit circle",fontsize=13,y=0.98)
plt.tight_layout(rect=(0,0.07,1,0.93)); plt.savefig("polar_seam.png",dpi=130)
for name,n,h,nss,q,oq in summary:
    print(name); print(f"   primes: {n}   all pairs on the circle |alpha|=sqrt(p): {h}")
    print(f"   supersingular primes: {nss}, at exactly 90 deg: {q}   ordinary primes at 90 deg: {oq}")
ok=all(s[2] and s[4]==s[3] and s[5]==0 for s in summary)
print("\nPRE-REGISTERED TEST (quaternionic -> exact quarter turn; ordinary -> never):", "PASS" if ok else "FAIL")

print("\n=== The triad's own curve: y^2 + y = x^3 over F_2 (End = Hurwitz quaternions, Aut = 2T) ===")
# arithmetic in F_{2^k} with bit polynomials
irr={1:0b11,2:0b111,3:0b1011,4:0b10011,5:0b100101,6:0b1000011,7:0b10000011,8:0b100011011}
def mul(a,b,k):
    r=0
    while b:
        if b&1: r^=a
        b>>=1; a<<=1
        if a>>k: a^=irr[k]
    return r
for k in range(1,9):
    q=2**k; N=1
    for x in range(q):
        x3=mul(mul(x,x,k),x,k)
        N+=sum(1 for y in range(q) if mul(y,y,k)^y==x3)
    a=q+1-N; pred=round(2*((1j*math.sqrt(2))**k).real)
    print(f"   F_{q:<4d}: points {N:4d}  a = {a:4d}   predicted from alpha = i*sqrt(2): {pred:4d}  {'ok' if a==pred else 'MISMATCH'}")
print("   alpha = i*sqrt(2): angle exactly 90 deg, alpha^2 = -2 = -q. The quarter turn whose square is the sign.")
