# One Mirror: reproduction scripts

Sarah Appel (oscriptcollective), with computational collaboration from Claude (Anthropic), December 2026.

## Install once

    py -m pip install python-flint mpmath numpy scipy sympy matplotlib

## Run

| Command | What it does | Time |
|---|---|---|
| `py lattice_mirror.py` | The preregistered horizon test (P1–P4) on the square and hexagonal lattices, 20,000 zeta zeros each. Writes results files and figures. | 10–30 min |
| `py run_quick_checks.py` | Runs every other script below and saves all output to QUICK_CHECKS_RESULTS.txt | a few min |

No arguments or settings anywhere.

## What each script checks

| Script | Result | Paper section |
|---|---|---|
| `lattice_mirror.py` (`bh_mirror.py` = square lattice only) | The horizon's two mirror sheets are statistically independent | One Mirror §4.2; Horizon's Triad §2 |
| `lat.py` | Square lattice = 4ζβ, hexagonal lattice = 6ζL(χ₋₃) | One Mirror §3.5 |
| `tri.py` | Threefold map scrambles the horizon energy; only orders 2 and 4 respect the dilation flow; χ₋₃ vs χ₋₄ differ by a cell rescaling | One Mirror §4.2 |
| `sixfold.py`, `wind.py` | The period-q odd-sheet model; zero counts off the critical line | Horizon's Triad §3.3 |
| `triad_sign.py` | Triad axes are perpendicular; the tethered sign (Klein four-group → quaternions); Hurwitz units = 2T; Hurwitz lattice counts | One Mirror §3.1–3.3 |
| `quarter.py` | Horizon map squared = mirror; 360° phase-space turn = −1; the plain ring of four | One Mirror §4.2 |
| `horizon_q8.py` | Boson gives D₄, fermion gives Q₈ at the horizon | One Mirror §4.3 |
| `triads.py`, `ring.py`, `phased_ring2.py` | Linked triads: full sheet impossible, odd rings frustrated, phased ring forces four | One Mirror §3.4 |
| `group_lift.py` | The seam as the centre of 2T × S₃; the threefold cycles the triad; mirror-distinguishable classes | One Mirror §3.3 |
| `ihara_clock.py`, `cayley_G.py` | Graph Riemann hypothesis: never on the cyclic clock, often on the triad's group | One Mirror §3.3 |
| `modular_time.py` | Time from a mirror: no modular time at perfect balance; rate = log of the imbalance; S = JΔ^½ and KMS checked | The Residue at the Horizon §1 |
| `horizon_residue.py` | One mode at a horizon: the mirror is modular; the one-sided residue is exactly Bose–Einstein / Fermi–Dirac; the zero-point ½ inside the glow | The Residue at the Horizon §§2–3 |
| `evaporation.py` | Two evaporating toy black holes; the Page curve; the ½-nat shortfall at the halfway point. Writes evaporation_page_curve.png | The Residue at the Horizon §4 |
| `z6.py` | The Standard Model's Z6; the chirality gate is the Q+T3 denominator; the O-bit tilt rule is colour triality | Charge, Colour and the Seam §§1–3 |
| `which_su2.py` | Two SU(2)s in the quaternions; spin sign = left × right; spin is not a Standard Model gauge symmetry; Pati–Salam; the 24-cell (288) | Left, Right and the Seam §§1–3 |
| `generation_test.py` | One Standard Model generation (16 states with ν_R) from the tetrahedron's four vertices and the two sides; anomalies, Z6, controls | Left, Right and the Seam §4 |
| `horizon_pin.py` | Which fermions the glued horizon (RP²) allows: topology forbids Pin+, allows only Pin−, whose reflections generate Q8, matching the horizon calculation | The Forces and the Seam §3 |
| `graviweak_test.py` | Weak force and gravity as the two sides of a quaternion: one doublet = one quaternion; the one-switch rule passes for the tetrahedron generation, fails for the minimal SM | The Forces and the Seam §4 |
| `quadrant_test.py` | ALOM/OMAL as sides, PRO/CON as signs: the interaction rule is the only invariant pairing; force polarity vs sign of the running (4/4, control 2/4); Higgs running | The Forces and the Seam §7 |
| `proton_mass_test.py` | Mass as shared residue: proton parts vs shared, chiral limit (triad persists, balanced pair null), sign of shared energy across four systems | The Forces and the Seam §8 |
| `quaternion_gas.py` | Primon gas from the Pin+ and Pin- algebras: state counts, Bose vs Fermi factor, zeros on the mirror line Re 1 (needs mpmath) | The Forces and the Seam §9 |
| `polar_seam.py` | Frobenius pairs of three curves on the circle (primes 5–3000); quaternionic primes at exactly 90°; the triad curve y²+y=x³ over fields of size 2–256; writes polar_seam.png | The Circle and the Seam §2, §4 |
| `balance.py` | The two-cost balance m + p/m; how close real curves come to 2√p | The Circle and the Seam §2, §3 |
| `control_toll.py` | Control: growth exponents of six ±1 sequences to 10^7 (no mirror 1, locked 0, free ½, primes ½); the 51:49 crossover; the prime-squares √x toll | The Circle and the Seam §6 |
| `engine_primes.py` | The proof's engine primes: inert = p-adic slopes ½,½ = angle 90° = proof weight 2 = no p-torsion ever; split = none of these | The Circle and the Seam (next section) |
| `abc_multiplicity.py` | abc as a multiplicity bound: Mason–Stothers and the Wronskian for polynomials; all coprime integer triples to 30,000 (needs sympy) | The Circle and the Seam §9 |
| `zipper_control.py` | Proper control for the Quaternionic Zipper (OSCRIPT.3 §8): 924-split null, unit change, harmonic-matched prime/composite sets (reconstruction of the model) | OSCRIPT.3 §8 correction |
| `koide_phase.py` | Koide ratio, amplitude and phase from PDG 2024 masses; POLARITIES phase vs Brannen 2/9 rad; look-elsewhere count | The Forces and the Seam §8.6 |
| `evert_twice.py` | Can the clock's mirrors (lanes mod 12) be everted into Q8? Witt test with Hilbert symbols; controls and a census of 1,079 fields | The Circle and the Seam §10 |
| `time_from_imbalance.py` | A state's own time flow: none at 50:50, rate log(51/49) at the gap, ln 2 for two-against-one, the sign after one full turn | Time from Imbalance |
| `decay_angle_census.py` | Angle off the line, arctan(Γ/2M), for 48 particles from PDG 2025: sorting by force, stability of pairs vs triads; writes decay_angles.png | Time from Imbalance |
| `unpairable.py` | Observation B: maximum matchings of the gap-2, 4 and 6 reflection networks vs the mod-12 race imbalance at x = 10⁴, 3·10⁴, 10⁵ (needs networkx) | Balanced at Both Places, B |
| `angles.py` | The angles: ζ spacings vs the three Dyson classes; mirror vs complex characters near s = ½ (quaternionic repulsion). Slow (~10 min), not in the quick checks | The Circle and the Seam §7 |
| `angles_large.py` | FOR YOUR COMPUTER: the full angles test over every prime conductor 1,000–20,000 on all cores; resumes if stopped; writes ANGLES_LARGE_RESULTS.txt and angles_large.png | The Circle and the Seam §7 |
- higgs/higgs_seam.py: runs the Higgs self-coupling to the Planck scale (benchmark check, then today's masses); writes higgs_seam.png
- olindrome/olindrome.py: olindromic lines, mirrors, residue n^2-n+1, nesting chains
- olindrome/nest_test.py: two-alike-one-odd rule for baryon charge and mass
- time2/baseline_leak.py: electron-photon-neutrino baseline for decay bands; neutron by its gap; neutrino mixing vs tribimaximal
- unify/weak_angle.py: weak angle from 3/8; SM, MSSM and Pati-Salam unification scales; seesaw neutrino mass
- unify/seams.py: atom, Planck, star, gravity's weakness, proton from running, lepton seam crossings
- unify/proton_decay.py: proton lifetime implied by the Pati-Salam unification scale
- branes/two_branes.py: supersingular (definite quaternion) graph spectrum = modular-form Hecke eigenvalues, p = 11, 23, 43, 47
- inputs/: 'A Search for the Inputs' (seam rest, tbtau, gj, ladder, modular_gen, seam_rest_and_deltacp)
- inputs/neutrino_geometric.py, inputs/neutrino_matrix.py: neutrino mass ladder; one mixing structure for delta_CP and theta23
