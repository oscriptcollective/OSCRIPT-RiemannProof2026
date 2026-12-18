"""
angles.py -- Does the triad say anything about the ANGLES (the zero heights)?
One command:  py angles.py   (needs python-flint, numpy, matplotlib). Writes angles.png. ~10 min.

Background: Dyson's threefold way. Random-matrix statistics come in exactly three
kinds, matching the three number systems: real (beta=1, GOE, time reversal T^2=+1),
complex (beta=2, GUE, no time reversal), quaternion (beta=4, GSE, T^2=-1 -- the
Pin- / Q8 / triad case). Katz-Sarnak: FAMILIES of L-functions near the centre s=1/2
carry symmetry types too; the family of quadratic ('mirror', +/-1) characters is
SYMPLECTIC, USp(2N) = the quaternionic unitary group.

Predictions fixed before running:
 P1  The Riemann zeros' own spacings are COMPLEX (beta=2), not quaternionic (beta=4).
     So the triad does not set zeta's angles.
 P2  Near the seam point s=1/2, the family of mirror characters (real, +/-1-valued)
     shows quaternionic (symplectic) behaviour: its lowest zeros are pushed AWAY from
     the centre, density W(x) = 1 - sin(2 pi x)/(2 pi x), which is 0 at x=0.
     Control: complex characters mod the same primes show no push: W(x) = 1 (unitary).
 Fails if P1 shows beta=4, or if the mirror family's density near x=0 is not
     clearly below the complex family's.
"""
import numpy as np, math
from flint import acb, arb, dirichlet_char, ctx
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
ctx.prec=53
# ---------- P1 ----------
print("P1: Riemann zero spacings (20,000 zeros from #100,001)")
zs=acb.zeta_zeros(100001,20000)
g=np.array([float(z.imag) for z in zs])
u=g/(2*math.pi)*np.log(g/(2*math.pi*math.e))     # unfold: mean spacing 1
s=np.diff(u); s/=s.mean()
def wigner(beta,x):
    if beta==1: return math.pi/2*x*np.exp(-math.pi*x*x/4)
    if beta==2: return 32/math.pi**2*x*x*np.exp(-4*x*x/math.pi)
    if beta==4: return 2**18/(3**6*math.pi**3)*x**4*np.exp(-64*x*x/(9*math.pi))
xs=np.linspace(0,4,4001)
emp=np.array([np.mean(s<=x) for x in xs])
ks={}
for b in (1,2,4):
    cdf=np.cumsum(wigner(b,xs))*(xs[1]-xs[0]); ks[b]=np.max(np.abs(emp-cdf))
best=min(ks,key=ks.get)
print("   distance to each kind:", ", ".join(f"beta={b} ({['real','complex','','quaternion'][b-1]}): {ks[b]:.3f}" for b in ks))
print(f"   closest: beta={best}   small-gap fraction s<0.25: {np.mean(s<0.25):.4f}")
p1 = best==2
print(f"   P1 {'PASS' if p1 else 'FAIL'}: zeta's own spacings are {'complex' if best==2 else 'not complex'}")
# ---------- P2 ----------
print("\nP2: lowest zeros of L(s,chi) for primes q in [1000, 2700]")
def primes(a,b):
    out=[]
    for n in range(a,b):
        if n>1 and all(n%p for p in range(2,int(n**.5)+1)): out.append(n)
    return out
Q=primes(1000,2700)
def low_zeros(chi,q,xmax=2.5,step=0.05):
    L=math.log(q/(2*math.pi))           # zeros near the centre have density ~ L/(2 pi)
    ts=np.arange(step/2,xmax,step)*2*math.pi/L
    v=np.array([float(chi.hardy_z(t).real) for t in ts])
    idx=np.nonzero(np.sign(v[:-1])!=np.sign(v[1:]))[0]
    out=[]
    for i in idx:
        a,b=ts[i],ts[i+1]; fa=v[i]
        for _ in range(10):
            m=(a+b)/2; fm=float(chi.hardy_z(m).real)
            if (fm>0)==(fa>0): a,fa=m,fm
            else: b=m
        out.append((a+b)/2*L/(2*math.pi))
    return out
real_x=[];cplx_x=[]
for k,q in enumerate(Q):
    real_x+=low_zeros(dirichlet_char(q,q-1),q)
    # a complex character: index 2 has order dividing q-1, use one of order > 2
    for idx in (2,3,5,6,7):
        c=dirichlet_char(q,idx)
        if not c.is_real(): break
    cplx_x+=low_zeros(c,q)
    if k%50==0: print(f"   ...{k}/{len(Q)} conductors")
real_x=np.array(real_x); cplx_x=np.array(cplx_x); n=len(Q)
bins=np.arange(0,2.5+1e-9,0.125); w=bins[1]-bins[0]
hr,_=np.histogram(real_x,bins); hc,_=np.histogram(cplx_x,bins)
dr=hr/(n*w); dc=hc/(n*w); mid=(bins[:-1]+bins[1:])/2
sym=1-np.sin(2*math.pi*mid)/(2*math.pi*mid)
print(f"   {n} conductors. Zero density in bins of width {w} (1 = average):")
print("    x      mirror(real)  complex   symplectic prediction")
for i in range(len(mid)):
    print(f"   {mid[i]:.3f}   {dr[i]:7.3f}      {dc[i]:7.3f}     {sym[i]:.3f}")
near=slice(0,2)   # x < 0.25
r0=dr[near].mean(); c0=dc[near].mean()
p2 = r0 < 0.6*c0
print(f"   density for x < 0.25: mirror {r0:.3f}, complex {c0:.3f}, symplectic predicts {sym[near].mean():.3f}, unitary predicts 1")
print(f"   P2 {'PASS' if p2 else 'FAIL'}")
fig,ax=plt.subplots(1,2,figsize=(13,4.8))
ax[0].hist(s,bins=60,range=(0,3.5),density=True,color="#c9d6ee",label="Riemann zeros (20,000)")
for b,c,l in [(1,"#888","real, beta=1"),(2,"#2b5cb8","complex, beta=2"),(4,"#d0502a","quaternion, beta=4")]:
    xx=np.linspace(0,3.5,400); ax[0].plot(xx,wigner(b,xx),c=c,lw=2,label=l)
ax[0].set_title("Spacings of zeta's zeros: complex, not quaternionic"); ax[0].set_xlabel("spacing (mean = 1)"); ax[0].legend(frameon=False)
ax[1].step(mid,dr,where="mid",c="#d0502a",lw=2,label="mirror characters (real, +/-1)")
ax[1].step(mid,dc,where="mid",c="#2b5cb8",lw=2,label="complex characters")
xx=np.linspace(0.01,2.5,300); ax[1].plot(xx,1-np.sin(2*math.pi*xx)/(2*math.pi*xx),"--",c="#d0502a",alpha=.7,label="symplectic (quaternionic) prediction")
ax[1].axhline(1,ls="--",c="#2b5cb8",alpha=.7,label="unitary prediction")
ax[1].set_title("Lowest zeros near the seam point s = 1/2"); ax[1].set_xlabel("height above s = 1/2 (scaled)"); ax[1].set_ylabel("zero density"); ax[1].legend(frameon=False,fontsize=9)
plt.tight_layout(); plt.savefig("angles.png",dpi=130)
print("\nwrote angles.png")
