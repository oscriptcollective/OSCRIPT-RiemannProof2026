"""Do the electron, photon and neutrino set the baseline for lineation?
Their relationships give two baseline 'leaks': alpha (electron-photon) and G_F (electron-neutrino, via W).
Predictions written first:
 B1 Weak band: log10(Gamma/M) follows G_F^2 M^4 /(192 pi^3): slope 4 against log10(M), and the
    baseline line passes through the weak particles within ~2 decades (CKM and phase-space factors vary).
 B2 EM band sits near alpha^2 (two photon-electron leaks) times a modest factor.
"""
import numpy as np, math, re, sys
sys.path.insert(0,'/home/claude/time2')
src=open(''+__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','decay_angle_census.py')+'').read()
ns={}; exec(src.split('phi=lambda')[0],ns); D=ns['D']
GF=1.1663788e-11   # MeV^-2  (Fermi constant: the electron-neutrino-W relationship)
alpha=1/137.035999
w=[(n,M,Gm) for n,k,f,M,Gm in D if f=='weak']
x=np.log10([M for n,M,Gm in w]); y=np.log10([Gm/M for n,M,Gm in w])
slope,icpt=np.polyfit(x,y,1)
pred=np.log10(GF**2*np.array([M for n,M,Gm in w])**4/(192*np.pi**3))
print("B1 weak band, n =",len(w))
print(f"   fitted slope vs log10(M): {slope:.2f}   (baseline predicts 4)")
leptons=[i for i,(n,M,G) in enumerate(w) if n in('mu','tau')]
for i,(n,M,G) in enumerate(w):
    print(f"   {n:10s} M={M:9.1f}  measured {y[i]:7.2f}  baseline {pred[i]:7.2f}  diff {y[i]-pred[i]:+6.2f}")
d=y-pred; print(f"   median offset {np.median(d):+.2f} decades, spread (sd) {d.std():.2f}")
e=[(n,M,Gm) for n,k,f,M,Gm in D if f=='EM']
print("\nB2 EM band: log10(alpha^2) =",round(math.log10(alpha**2),2))
for n,M,Gm in e: print(f"   {n:8s} measured {math.log10(Gm/M):6.2f}   ratio to alpha^2: {Gm/M/alpha**2:.3g}")

print("\nB3 the neutron, lineated by its gap to the proton (not by its mass)")
me=0.51099895; Q=939.5654205-938.27208816; Vud2=0.94835; gA=1.2754; f=1.6887
G=GF**2*Vud2*(1+3*gA**2)*me**5*f/(2*np.pi**3)
print(f"   gap to proton {Q:.3f} MeV; predicted lifetime {6.582119569e-22/G:.0f} s; measured 878.4 s")
print("\nB4 neutrino mixing (NuFIT 6.0, normal ordering) against the balanced tribimaximal pattern")
s12,s13=0.307,0.02215
print(f"   sin2 th12 {s12} vs 1/3 : residue {s12-1/3:+.4f}")
print(f"   sin2 th13 {s13} vs 0   : residue {s13:+.4f}")
print(f"   sin2 th23 0.470 or 0.561 (octant unresolved) vs 1/2")
print(f"   electron neutrino's share of mass state 1, cos2 th12 cos2 th13 = {(1-s12)*(1-s13):.4f} vs 2/3")
print(f"   its share of states 2+3 = {s12*(1-s13)+s13:.4f} vs 1/3  (error on sin2 th12 is +-0.012)")
