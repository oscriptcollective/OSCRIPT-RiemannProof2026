"""Step 6. (a) Can clock depth set the exponents? (b) A proof-inspired ladder:
Frobenius eigenvalues come in weights, |alpha| = p^(w/2): one base, half-integer steps.
Rule written first: all nine charged-fermion masses lie on one ladder m = (v/sqrt2) * eps^(n/2), integer n,
with one base eps. Hit if the fit beats 95% of random mass sets of the same span (control)."""
import numpy as np
rng=np.random.default_rng(3)
# running masses near the top-quark scale (GeV), approximate (Xing, Zhang, Zhou)
m=dict(u=0.00123,c=0.620,t=162.5,d=0.00267,s=0.0532,b=2.85,e=0.000485,mu=0.1024,tau=1.742)
clock=dict(u=(6,25),c=(6,25),t=(6,25),d=(63,97),s=(63,97),b=(63,97),e=(85,97),mu=(85,97),tau=(85,97))
print("(a) clock positions (left, right) by generation:")
for f in ['u','c','t']: print(f"   {f}: {clock[f]}")
print("   -> identical for all three generations: the clock cannot set a generation hierarchy.\n")
L=np.log(np.array(list(m.values()))/174.1)
def resid(logs,eps):
    n=logs/np.log(np.sqrt(eps)); return np.sqrt(np.mean((n-np.round(n))**2))
grid=np.linspace(0.02,0.6,3000)
def best(logs):
    r=[resid(logs,e) for e in grid]; i=int(np.argmin(r)); return grid[i],r[i]
e0,r0=best(L)
n=np.round(L/np.log(np.sqrt(e0))).astype(int)
print(f"(b) best base eps = {e0:.3f}, rms distance from integer steps = {r0:.3f} (perfect = 0, random ~0.29)")
print("   steps n:",dict(zip(m.keys(),n)))
ctrl=[best(rng.uniform(L.min(),L.max(),9))[1] for _ in range(400)]
print(f"   control: random mass sets reach rms <= {r0:.3f} in {np.mean(np.array(ctrl)<=r0)*100:.0f}% of trials")
