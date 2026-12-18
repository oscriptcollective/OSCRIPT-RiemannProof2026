"""The ratio that holds: one curve for imbalance against bond (one command, no arguments).

Two-sided rule of quantum mechanics: two states with imbalance D and bond V share as
    sharing = sin^2(2 theta),   tan(2 theta) = 2V / D,   i.e.  1 / (1 + (D / 2V)^2)
Each test uses an imbalance and a bond measured separately from the sharing.

PREDICTIONS, stated before running:
  U1 toy triad: the width w doubles when the bond g doubles (ratio 2 +/- 0.3).
  U2 solar neutrinos: with vacuum imbalance and bond from reactor/global fits, and the
     sun's core density adding to the imbalance, the curve predicts the survival
     probability Borexino measured at four energies, each within 1 sigma.
  U3 quark textures: sin(theta) = sqrt(light/heavy) holds for Cabibbo (within 2%).
"""

import sys as _sys, os as _os
class _Tee:
    def __init__(self, path):
        self.f = open(path, "w"); self.o = _sys.stdout
    def write(self, s):
        self.o.write(s); self.f.write(s)
    def flush(self):
        self.o.flush(); self.f.flush()
_sys.stdout = _Tee(_os.path.splitext(_os.path.abspath(__file__))[0].replace("_test", "") + "_results.txt")

import numpy as np
from math import sqrt, atan, sin, cos
from scipy.optimize import curve_fit

ok = {}
# ---------------- U1: toy triad (data from o_particle_imbalance_results.txt and its g=0.04 repeat)
d = np.array([0, .002, .005, .01, .02, .05, .1, .3])
shared = {0.02: [1.035, .967, .863, .733, .553, .315, .162, .044],
          0.04: [1.000, .950, .899, .810, .673, .452, .300, .107]}
lor = lambda x, S0, w: S0 / (1 + (x / w) ** 2)
widths = {}
print("U1 toy triad: sharing against detuning")
u1 = True
for g, ys in shared.items():
    ys = np.array(ys)
    (S0, w), _ = curve_fit(lor, d, ys, p0=(1, .02))
    widths[g] = abs(w)
    dev = np.abs(lor(d, S0, w) / ys - 1)
    print(f"   g={g}: width {abs(w):.4f}")
ratio = widths[0.04] / widths[0.02]
u1 &= abs(ratio - 2) < 0.3
print(f"   width ratio when bond doubles: {ratio:.2f} (predicted 2)  -> {'PASS' if u1 else 'FAIL'}")
ok["U1"] = u1

# ---------------- U2: solar neutrinos (MSW), adiabatic, 3-flavour corrected
s12, dm2, s13 = 0.307, 7.53e-5, 0.0220            # PDG 2024 (reactor + global)
th = np.arcsin(sqrt(s12))
ne_core = 100.0                                    # electrons per cm^3 in units of N_A (Standard Solar Model core)
Vcc = 7.63e-14 * ne_core                           # sqrt(2) G_F n_e in eV
def Pee(E_MeV):
    beta = 2 * Vcc * E_MeV * 1e6 / dm2             # matter imbalance / vacuum imbalance scale
    c2m = (cos(2 * th) - beta) / sqrt((cos(2 * th) - beta) ** 2 + sin(2 * th) ** 2)
    P2 = 0.5 + 0.5 * cos(2 * th) * c2m
    return (1 - s13) ** 2 * P2 + s13 ** 2
borexino = [("pp", 0.267, 0.57, 0.09), ("7Be", 0.862, 0.53, 0.05),
            ("pep", 1.44, 0.43, 0.11), ("8B", 8.1, 0.37, 0.08)]   # Borexino, Nature 2018
print("\nU2 solar neutrinos: survival probability (1 = no sharing)")
u2 = True
for name, E, P, err in borexino:
    p = Pee(E)
    beta = 2 * Vcc * E * 1e6 / dm2
    within = abs(p - P) <= err
    u2 &= within
    print(f"   {name:>4} {E:5.2f} MeV  matter/vacuum imbalance {beta:5.2f}  predicted {p:.3f}"
          f"  measured {P:.2f} +/- {err:.2f}  {'ok' if within else 'MISS'}")
print(f"   -> {'PASS' if u2 else 'FAIL'}")
ok["U2"] = u2

# ---------------- U3: quark textures
m = dict(u=2.16, c=1273, t=172570, d=4.70, s=93.5, b=4183)   # PDG, MeV (scheme caveats apply)
ms_md = 20.0
Vus, Vcb = 0.2243, 0.0408
pc = sqrt(1 / ms_md)
pb = sqrt(m["s"] / m["b"])
print("\nU3 quark mixing as sqrt(light/heavy)")
print(f"   Cabibbo: sqrt(m_d/m_s) = {pc:.4f} vs |V_us| {Vus}  ({(pc/Vus-1)*100:+.1f}%)")
ok["U3"] = abs(pc / Vus - 1) < 0.02
print(f"   -> Cabibbo {'PASS' if ok['U3'] else 'FAIL'}")

print("\nU4 perfect balance (D = 0): K0/anti-K0 and B0/anti-B0 have equal masses (CPT), so the rule")
print("   predicts complete sharing: the observed states K_S, K_L are 50/50 mixtures, and B0 mesons")
print("   oscillate fully into anti-B0. Known; listed as the balance end of the curve.")
print("\nSummary:", ok)
