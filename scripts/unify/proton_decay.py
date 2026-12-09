"""Proton lifetime (p -> e+ pi0) implied by the tetrahedron's Pati-Salam unification.
Standard dimension-six estimate (Nath and Fileviez Perez 2007 style), inputs from weak_angle.py.
One command: python proton_decay.py"""
import numpy as np
hbar_GeVs=6.582119569e-25; yr=3.156e7
mp=0.938; fpi=0.1304; alphaH=0.0112; AR=2.5; D,F=0.80,0.47; SO10=5.0   # lattice matrix element, renormalisation, SO(10) factor
def tau(MX,aU):
    k2=2*np.pi*aU/MX**2
    G=mp*alphaH**2*AR**2*(1+D+F)**2/(32*np.pi*fpi**2)*k2**2*SO10
    return hbar_GeVs/G/yr
for label,MU,aUi in [("breaking field (4,1,2)",2.4e15,45.1),("breaking field (10,1,3), seesaw",1.1e16,45.7)]:
    t=tau(MU,1/aUi); lo=tau(MU/3,1/aUi); hi=tau(MU*3,1/aUi)
    print(f"{label:34s} M_U={MU:.1e} GeV: lifetime ~{t:.1e} yr (M_U x/÷3 -> {lo:.0e} to {hi:.0e} yr)")
print("Super-Kamiokande limit (p -> e+ pi0): > 2.4e34 yr;  Hyper-Kamiokande reach: ~1e35 yr")
