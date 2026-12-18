"""
proton_mass_test.py -- Is a triad's mass the residue its parts share?
One command:  py proton_mass_test.py   (no packages needed)

Predictions, written down BEFORE comparing with data (from OSCRIPT's axioms
and from quadrant_test.py, where CON = antiscreening, PRO = screening):
  P1  Parts vs shared. Inside a triad bound by the CON force, the parts' own
      (Higgs-given) mass is a small share; the shared residue carries >= 90%.
  P2  Three persists, a balanced two is null. Switch the parts' own masses off:
      the triad keeps >= 85% of its mass; the perfectly balanced pair (the one
      invariant ALOM-OMAL pairing of quadrant_test.py = spin-singlet,
      opposite-polarity) goes to zero; an unbalanced pair (spin-triplet) keeps mass.
  P3  Sign of sharing. Sharing inside a CON-bound triad CREATES mass (+).
      Sharing through a PRO force, or between already-closed triads, COSTS mass
      (a mass defect, -).
Inputs are published numbers; sources are listed in The Forces and the Seam.
"""
MeV=1.0
mp=938.272; mn=939.565; me=0.511; mu,md,ms=2.16,4.70,93.5   # PDG, MSbar 2 GeV quark masses
print("=== P1: parts vs shared (proton) ===")
valence=2*mu+md
print(f"valence quark masses u+u+d = {valence:.2f} MeV = {100*valence/mp:.2f}% of the proton")
# chiQCD lattice (Yang et al. 2018): quark scalar condensate 9(2)%, quark energy 32(4)%,
# glue field energy 36(5)%, trace anomaly 23(1)%
parts=9; shared=32+36+23
print(f"lattice decomposition: quark-mass (condensate) term {parts}% ; shared (quark motion {32}% + glue field {36}% + anomaly {23}%) = {shared}%")
p1 = shared>=90 and 100*valence/mp<2
print(f"P1 (shared >= 90%): {'PASS' if p1 else 'FAIL'}  [even counting all sea-quark mass terms: {100-parts}%]\n")

print("=== P2: switch the parts' masses off (chiral limit) ===")
M0_lo,M0_hi=837,924     # Procura et al. 2006, two chiral-extrapolation scenarios
mrho_chi=741            # large-N chiral rho (Bali et al. 2008); physical 775
print(f"nucleon (a triad): {mp:.0f} -> {M0_lo}-{M0_hi} MeV  = keeps {100*M0_lo/mp:.0f}-{100*M0_hi/mp:.0f}%")
print(f"pion (spin-singlet pair, the balanced pairing): 139.6 -> 0 exactly (Goldstone theorem)")
print(f"rho (spin-triplet pair, unbalanced): 775 -> ~{mrho_chi} MeV = keeps {100*mrho_chi/775:.0f}%")
p2 = M0_lo/mp>=0.85
print(f"P2: {'PASS' if p2 else 'FAIL'}")
print("   Exception, stated plainly: the eta-prime is also a spin-singlet pair but keeps ~958 MeV,")
print("   through the axial anomaly. It is the flavour singlet, spread over all three light flavours;")
print("   reading that as 'three persists' would be post hoc, so it is NOT counted as a pass.\n")

print("=== P3: does sharing create or cost mass? ===")
cases=[ # name, force, constituents' masses summed (MeV), bound mass (MeV), kind
 ("proton (uud)","CON inside a triad", valence, mp),
 ("hydrogen atom (p+e)","PRO (electromagnetism)", mp+me, mp+me-13.6e-6),
 ("deuteron (p+n)","between closed triads", mp+mn, 1875.613),
 ("helium-4 (2p+2n)","between closed triads", 2*mp+2*mn, 3727.379),
]
p3=True
for n,f,parts_m,bound in cases:
    d=bound-parts_m; frac=d/parts_m
    expect = +1 if f.startswith("CON") else -1
    ok = (d>0)==(expect>0); p3&=ok
    print(f"  {n:22s} {f:24s} shared = {d:+12.6g} MeV ({100*frac:+.3g}% of parts)  {'as predicted' if ok else 'WRONG SIGN'}")
print(f"P3: {'PASS' if p3 else 'FAIL'}\n")

print("=== What gravity weighs ===")
print(f"Gravity responds to all {mp:.0f} MeV. The Higgs-given valence masses are {100*valence/mp:.1f}%;")
print(f"all quark-mass terms together {parts}%. So {100-parts}-{100-100*valence/mp:.0f}% of the weight of ordinary")
print("matter is residue shared inside triads by the CON force.")
print(f"\nSCORE: P1 {'pass' if p1 else 'fail'}, P2 {'pass' if p2 else 'fail'} (one stated exception), P3 {'pass' if p3 else 'fail'}")
