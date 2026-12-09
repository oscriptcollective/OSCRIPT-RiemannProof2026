"""Nature's scales as seams: two costs balanced at a square root, fixed-product mirrors, and exponentials.
One command: python seams.py"""
import numpy as np
hbar=1.054571817e-34; c=2.99792458e8; G=6.67430e-11; me=9.1093837e-31; mp=1.67262192e-27
alpha=1/137.035999; eV=1.602176634e-19; Msun=1.98892e30; GeV=1e9*eV/c**2
mP=np.sqrt(hbar*c/G); lP=hbar/(mP*c)
print("1. Atom: squeeze cost hbar^2/(m r^2) against pull alpha*hbar*c/r")
a0=hbar/(me*c*alpha); E=alpha**2*me*c**2/2/eV
print(f"   balance radius {a0:.3e} m (Bohr radius 5.29e-11);  binding alpha^2 m c^2/2 = {E:.2f} eV (hydrogen 13.6)")
print("2. Planck scale: quantum size hbar/(m c) against gravitational size G m/c^2")
print(f"   they meet at m = sqrt(hbar c/G) = {mP:.3e} kg = {mP/GeV:.3e} GeV;  length {lP:.2e} m")
print(f"   (the Planck mass and length are one seam: huge mass <-> tiny length)")
print("3. Stars: degeneracy pressure against gravity")
MCh=0.77*mP**3/mp**2
print(f"   m_P^3/m_p^2 = {mP**3/mp**2/Msun:.2f} solar masses; with the standard factor -> {MCh/Msun:.2f} (Chandrasekhar limit 1.44)")
print("4. Gravity's weakness: the gap squared")
print(f"   m_P/m_p = {mP/mp:.3e};  (m_p/m_P)^2 = {(mp/mP)**2:.2e} = how much weaker gravity is between two protons")
print("5. The proton from an exponential: running the strong coupling down from the Planck scale (one loop, b3 = 7)")
a3MZ=0.1180; MZ=91.1876; MPgev=mP/GeV
aiP=1/a3MZ+7/(2*np.pi)*np.log(MPgev/MZ)
Lam=MPgev*np.exp(-2*np.pi*aiP/7)
print(f"   1/alpha_s at the Planck scale = {aiP:.1f};  Lambda = M_P exp(-2 pi/(7 alpha_s)) = {Lam*1000:.0f} MeV")
print(f"   so the 19-decade Planck-to-proton gap is e^-{2*np.pi*aiP/7:.1f}: an integer (7) and one coupling at the top")
print("6. Seam crossings and the lepton masses (v = 246 GeV)")
v=246.22; me_gev=0.000510999
print(f"   photon: no crossing -> 0;  electron: one crossing, m = y v/sqrt2, y_e = {me_gev*np.sqrt(2)/v:.2e}")
for MI in [4.2e13,5.6e11]:
    print(f"   neutrino: mirror through a partner at {MI:.1e} GeV, m = m_D^2/M (m_D = top-like 172.6) -> {172.6**2/MI*1e9:.2g} eV")
print(f"   heaviest neutrino at 0.05 eV would need M = {172.6**2/0.05e-9:.1e} GeV for a top-like m_D")
