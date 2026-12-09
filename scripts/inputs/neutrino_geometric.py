"""Step 11: neutrino masses as a geometric ladder (equal ratios, 'half-steps'): m1/m2 = m2/m3.
Given the two measured splittings (NuFIT 6.0, normal ordering), this fixes all three masses.
Predictions: normal ordering; lightest mass; sum of masses; beta-decay mass. One command."""
import numpy as np
rng=np.random.default_rng(0)
def solve(d21,d31):
    r2=d21/(d31-d21)              # from r^2/(1+r^2) = d21/d31
    m3=np.sqrt(d31/(1-r2**2)); m2=np.sqrt(r2)*m3; m1=r2*m3
    return m1,m2,m3
d21,e21=7.49e-5,0.19e-5; d31,e31=2.534e-3,0.024e-3
m1,m2,m3=solve(d21,d31)
S=[sum(solve(rng.normal(d21,e21),rng.normal(d31,e31))) for _ in range(20000)]
Ue=[0.678,0.300,0.0222]          # |U_e i|^2 from NuFIT
mb=np.sqrt(Ue[0]*m1**2+Ue[1]*m2**2+Ue[2]*m3**2)
print(f"ratio r = m2/m3 = m1/m2 = {m2/m3:.4f}")
print(f"masses: m1 = {m1*1000:.2f} meV, m2 = {m2*1000:.2f} meV, m3 = {m3*1000:.2f} meV")
print(f"sum = {np.mean(S)*1000:.1f} +- {np.std(S)*1000:.1f} meV   (minimum allowed by splittings: {(np.sqrt(d21)+np.sqrt(d31))*1000:.1f} meV)")
print(f"beta-decay mass m_beta = {mb*1000:.1f} meV (KATRIN limit 450 meV)")
print("cosmology: DESI 2025 (LCDM) sum < 64 meV at 95%")
