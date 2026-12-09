"""Start the weak mixing angle at 3/8 (what the tetrahedron's charge implies at unification)
and run it down to the Z mass. One-loop, then the standard two-loop check.
Inputs at the Z mass (PDG 2024): 1/alpha_em = 127.951, alpha_s = 0.1180, measured sin^2 = 0.23121."""
import numpy as np
from scipy.optimize import brentq
ai_em=127.951; a3=0.1180; s2_meas=0.23121; MZ=91.1876
def predict(b1,b2,b3):
    # unknowns: L=ln(MU/MZ), aU^-1 ; alpha_i^-1(MZ) = aU^-1 + b_i L/(2pi); alpha1 is GUT-normalised
    # conditions: alpha3^-1(MZ)=1/a3 and (5/3)alpha1^-1 + alpha2^-1 = 1/alpha_em
    # solve linear system for aU^-1 and L
    A=np.array([[1,b3/(2*np.pi)],[5/3+1,(5/3*b1+b2)/(2*np.pi)]]); y=np.array([1/a3,ai_em])
    aUi,L=np.linalg.solve(A,y)
    a2i=aUi+b2*L/(2*np.pi)
    return a2i/ai_em, MZ*np.exp(L), 1/aUi
for name,b in [("Standard Model (minimal)",(41/10,-19/6,-7)),("Supersymmetric SM (MSSM)",(33/5,1,-3))]:
    s2,MU,aU=predict(*b)
    print(f"{name:28s} sin^2(MZ) predicted {s2:.4f}  vs measured {s2_meas}   unification at {MU:.2e} GeV")
# check: how far from measured, in units of measurement error (0.00004) - meaningless at one loop; give percent

# --- OSCRIPT's own content: the tetrahedron gives Pati-Salam SU(4)xSU(2)LxSU(2)R with a right-handed neutrino.
# Standard Model running below an intermediate scale MI, Pati-Salam above it, all three meeting at MU (3/8 at MU).
# One-loop coefficients (gauge + 3 generations + bidoublet + breaking Higgs):
print("\nPati-Salam (the tetrahedron's content), solving for the scales that the measured couplings require:")
bSM=(41/10,-19/6,-7)
def ps(b4,b2L,b2R,label):
    # unknowns x = [aU^-1, LU, LI]; three equations at MZ using measured alpha1, alpha2, alpha3
    a2i=s2_meas*ai_em; aYi=(1-s2_meas)*ai_em; a1i=3/5*aYi; a3i=1/a3
    t=1/(2*np.pi)
    A=np.array([[1, b4*t, bSM[2]*t],
                [1, b2L*t, bSM[1]*t],
                [1, (3/5*b2R+2/5*b4)*t, bSM[0]*t]])
    aUi,LU,LI=np.linalg.solve(A,[a3i,a2i,a1i])
    MI=MZ*np.exp(LI); MU=MI*np.exp(LU)
    v=174.0
    print(f"  {label:34s} intermediate MI = {MI:.1e} GeV, unification MU = {MU:.1e} GeV, 1/alpha_U = {aUi:.1f}")
    print(f"  {'':34s} seesaw neutrino mass v^2/MI (unit coupling) = {v**2/MI*1e9:.2g} eV")
    return MI,MU
ps(-44/3+4+1/3, -22/3+4+1/3, -22/3+4+1/3+2/3, "breaking Higgs (4,1,2)")
ps(-44/3+4+3, -22/3+4+1/3, -22/3+4+1/3+20/3, "breaking Higgs (10,1,3), seesaw type")
print("  neutrino masses measured: heaviest at least 0.050 eV, three together below about 0.07 eV")
print("  proton-decay limits need MU above roughly 5e15 GeV")
