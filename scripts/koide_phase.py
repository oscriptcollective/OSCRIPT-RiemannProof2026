"""
koide_phase.py -- Testing the OSCRIPT Koide phase against current masses and a rival.
One command: py koide_phase.py (needs numpy)
Masses: PDG 2024/2025: e 0.51099895000, mu 105.6583755(23), tau 1776.93(9) MeV.
Candidates fixed before computing:
  OSCRIPT (POLARITIES Part 13): delta = (5 + 1/11) x 2.5 deg = 12.727272... deg
  Brannen (2006): delta = 2/9 rad = 12.732395... deg
Look-elsewhere: how many simple formulas of the same family land as close by chance?
"""
import numpy as np, math, itertools
me,mmu=0.51099895,105.6583755; mtau,stau=1776.93,0.09
def koide(m):
    r=np.sqrt(m); return r.sum()**2/m.sum()   # = 3/2 x (1/Q); Q = m.sum()/r.sum()**2
def phase(me,mmu,mt):
    r=np.sqrt(np.array([mt,me,mmu])); m0=r.mean(); x=(r/m0-1)/math.sqrt(2)  # = cos(delta + 2 pi k/3)
    # least squares fit of delta to the three cosines with amplitude fixed at sqrt2
    ds=np.linspace(0,math.pi/6,2000001)
    k=np.arange(3)[:,None]
    err=((np.cos(ds[None,:]+2*math.pi*k/3)-x[:,None])**2).sum(0)
    return math.degrees(ds[err.argmin()])
Q=np.array([me,mmu,mtau]).sum()/np.sqrt([me,mmu,mtau]).sum()**2
print(f"Koide ratio Q = {Q:.7f}   (2/3 = {2/3:.7f}; difference {Q-2/3:+.2e})")
rng=np.random.default_rng(0)
tau_s=rng.normal(mtau,stau,4000)
Qs=np.array([np.array([me,mmu,t]).sum()/np.sqrt([me,mmu,t]).sum()**2 for t in tau_s])
print(f"   uncertainty from tau mass: +/- {Qs.std():.2e}  ->  Q - 2/3 = {(Q-2/3)/Qs.std():+.2f} sigma")
# exact phase solving with fixed amplitude: use the tau and electron entries consistent with Koide-free fit
def delta_from(me,mmu,mt):
    r=np.sqrt(np.array([mt,me,mmu])); m0=r.mean(); c=(r[0]/m0-1)/math.sqrt(2)   # tau entry: cos(delta)
    return math.degrees(math.acos(min(1,c)))
d=delta_from(me,mmu,mtau); ds=np.array([delta_from(me,mmu,t) for t in tau_s])
sd=ds.std()
print(f"\nKoide phase from tau entry: delta = {d:.5f} deg  +/- {sd:.5f} deg (tau-mass uncertainty)")
cands={"OSCRIPT (5+1/11) x 2.5 deg":(5+1/11)*2.5,"Brannen 2/9 rad":math.degrees(2/9)}
for n,v in cands.items():
    print(f"   {n:28s} = {v:.5f} deg   off by {v-d:+.5f} deg = {(v-d)/sd:+.2f} sigma")
print("\nLook-elsewhere, family 'a + 1/b' times 2.5 deg, a in 1..12, b in 2..30:")
hits=[(a,b,(a+1/b)*2.5) for a in range(1,13) for b in range(2,31) if abs((a+1/b)*2.5-d)<=sd]
hits3=[1 for a in range(1,13) for b in range(2,31) if abs((a+1/b)*2.5-d)<=3*sd]
print(f"   {12*29} formulas; within 1 sigma: {len(hits)} {[(a,b) for a,b,_ in hits]}; within 3 sigma: {len(hits3)}")
print("   (also allowing a - 1/b doubles the family)")
# balance statement: zero mode vs twisted mode
r=np.sqrt(np.array([me,mmu,mtau])); mean=r.mean(); osc=r-mean
print(f"\nBalance check: |still part|^2 = {3*mean**2:.4f}, |turning part|^2 = {(osc**2).sum():.4f}, ratio = {(osc**2).sum()/(3*mean**2):.6f} (Koide <=> 1)")

print("\nRefit with free amplitude B (three masses fix m0, B, delta exactly):")
def full(me,mmu,mt):
    r=np.sqrt(np.array([mt,me,mmu])); m0=r.mean()
    c=(r/m0-1)          # = B cos(delta + 2 pi k/3)
    # project onto cos and sin of the three-phase basis
    k=np.arange(3); a=(2/3)*np.sum(c*np.cos(2*np.pi*k/3)); b=-(2/3)*np.sum(c*np.sin(2*np.pi*k/3))
    return math.hypot(a,b), math.degrees(math.atan2(b,a))
B,dd=full(me,mmu,mtau); arr=np.array([full(me,mmu,t) for t in tau_s])
print(f"   B = {B:.6f} (sqrt 2 = {math.sqrt(2):.6f}) +/- {arr[:,0].std():.6f};  delta = {dd:.5f} +/- {arr[:,1].std():.5f} deg")
for n,v in cands.items():
    print(f"   {n:28s} off by {(v-dd)/arr[:,1].std():+.2f} sigma")
