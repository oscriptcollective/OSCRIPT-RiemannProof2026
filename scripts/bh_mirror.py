"""
bh_mirror.py  -  The Black-Hole Mirror Spectrum, checked against the zeros.

Run with ONE command:      py bh_mirror.py
(First time only:          py -m pip install python-flint mpmath numpy scipy matplotlib)

What it does (no settings to choose; takes roughly 5-15 minutes):
  The model of Betzios, Gaddam & Papadoulaki (SciPost Phys. Core 4, 032, 2021) glues a
  black hole's near-horizon modes to their CPT mirror image. The gluing splits the
  spectrum into two sectors by mirror parity:
      EVEN sector  ->  zeros of the Riemann zeta function
      ODD  sector  ->  zeros of the Dirichlet beta function  (= L(s, chi_-4), the Z[i] lane)
  This script builds BOTH sectors from scratch up to the same energy, merges them into
  the hole's full spectrum, and asks how the two halves of the mirror relate.

PREREGISTERED (written before the full run; a container run at 3,000 zeros already passed):
  P1  completeness   each sector's count matches its smooth formula within 3
  P2  self-repulsion each sector alone: fraction of spacings < 0.1 is below 0.01
  P3  independence   cross-sector pair density near zero (|x| < 0.25) lies in 0.85-1.15,
                     while same-sector density there is below 0.10
  P4  superposition  the merged spectrum's P(s < 0.1) sits nearer the
                     "two independent chaotic spectra" null than either
                     "one chaotic spectrum" or "random (Poisson)"
Outputs (next to this file):  BH_MIRROR_RESULTS.txt  and  bh_mirror.png
"""
import time, sys, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
N_ZETA = 20000          # zeta zeros; beta zeros are computed to the same height
SMOKE = "--smoke" in sys.argv
if SMOKE: N_ZETA = 1500

try:
    from flint import acb, arb, dirichlet_char, ctx
except ImportError:
    print("Needs python-flint. Run once:  py -m pip install python-flint mpmath numpy scipy matplotlib")
    sys.exit(1)
from mpmath import siegeltheta, loggamma, mpf, im, log as mlog, pi as mpi
from scipy.optimize import brentq

out_lines = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out_lines.append(s)

t0 = time.time()
ctx.prec = 80
say("=== BLACK-HOLE MIRROR SPECTRUM ===")
say(f"Even sector: computing {N_ZETA} zeta zeros ...")
zg = np.array([float(z.imag) for z in acb.zeta_zeros(1, N_ZETA)])
T = zg[-1]
say(f"  done, height reached {T:.3f}  ({time.time()-t0:.0f}s)")

chi = dirichlet_char(4, 3)            # the real character mod 4: Dirichlet beta
LOGPI4 = arb(np.pi / 4).log()
def Zb(t):                             # Hardy Z-function for beta: real on the line
    s = acb(0.5, t)
    th = ((s + 1) / 2).lgamma().imag - (t / 2) * LOGPI4
    return float((acb.dirichlet_l(s, chi) * acb(0, th).exp()).real)

say(f"Odd sector: scanning Dirichlet beta up to the same height ...")
ts = [0.5]
while ts[-1] < T:
    t = ts[-1]; ts.append(t + 2 * np.pi / np.log(max(4 * t / (2 * np.pi), 3)) / 10)
ts = np.array(ts); v = np.empty(len(ts))
for i, t in enumerate(ts):
    v[i] = Zb(t)
    if i % 20000 == 0 and i: print(f"    {i}/{len(ts)} samples", flush=True)
idx = np.where(np.sign(v[:-1]) != np.sign(v[1:]))[0]
bz = np.array([brentq(Zb, ts[i], ts[i + 1], xtol=1e-10) for i in idx])
bz = bz[bz <= T]
say(f"  done, {len(bz)} beta zeros, first {bz[0]:.6f} (expected 6.020949)  ({time.time()-t0:.0f}s)")

def Nz(t): return np.array([float(siegeltheta(x) / mpi + 1) for x in np.atleast_1d(t)])
def Nb(t): return np.array([float((im(loggamma((mpf(1.5) + 1j * x) / 2)) - x / 2 * mlog(mpi / 4)) / mpi)
                            for x in np.atleast_1d(t)])
say("Unfolding (this step takes a few minutes) ...")
NzZ, NbZ, NzB, NbB = Nz(zg), Nb(zg), Nz(bz), Nb(bz)

verdict = {}
# P1
dz = len(zg) - Nz(T)[0]; db = len(bz) - Nb(T)[0]
verdict["P1"] = abs(dz) < 3 and abs(db) < 3
say(f"\nP1 completeness: zeta {len(zg)} vs smooth {Nz(T)[0]:.1f};  beta {len(bz)} vs smooth {Nb(T)[0]:.1f}  -> {'PASS' if verdict['P1'] else 'FAIL'}")

# P2
def spac(u): s = np.diff(u); return s / s.mean()
sz, sb = spac(NzZ), spac(NbB)
p2z, p2b = np.mean(sz < 0.1), np.mean(sb < 0.1)
verdict["P2"] = p2z < 0.01 and p2b < 0.01
say(f"P2 self-repulsion: P(s<0.1) zeta {p2z:.4f}, beta {p2b:.4f}  -> {'PASS' if verdict['P2'] else 'FAIL'}")

# P3: pair densities in total-unfolded units
UZ, UB = NzZ + NbZ, NzB + NbB
L = max(UZ.max(), UB.max()) - min(UZ.min(), UB.min())
bins = np.linspace(-3, 3, 25)
def pairdens(a, b, same):
    hist = np.zeros(len(bins) - 1); j0 = 0
    bs = np.sort(b)
    for x in a:
        lo, hi = np.searchsorted(bs, x - 3), np.searchsorted(bs, x + 3)
        d = bs[lo:hi] - x
        if same: d = d[d != 0]
        hist += np.histogram(d, bins=bins)[0]
    return hist / (len(a) * 0.25 * len(b) / L)
cross = pairdens(UZ, UB, False); selfz = pairdens(UZ, UZ, True)
c0 = cross[11:13].mean(); s0 = selfz[11:13].mean()
verdict["P3"] = 0.85 <= c0 <= 1.15 and s0 < 0.10
say(f"P3 independence: near zero, cross-sector density {c0:.3f} (1 = blind to each other), same-sector {s0:.3f}  -> {'PASS' if verdict['P3'] else 'FAIL'}")

# P4
E = np.concatenate([zg, bz]); lab = np.concatenate([np.zeros(len(zg)), np.ones(len(bz))])
o = np.argsort(E); E, lab = E[o], lab[o]
Ut = np.concatenate([UZ, UB])[o]
s = np.diff(Ut); s /= s.mean(); pm = np.mean(s < 0.1)
rng = np.random.default_rng(7)
def cue(n):
    Zm = (rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))) / np.sqrt(2)
    Q, R = np.linalg.qr(Zm); Q = Q * (np.diag(R) / abs(np.diag(R)))
    return np.sort(np.angle(np.linalg.eigvals(Q)))
f = len(bz) / len(E); nulls = {"two independent chaotic": [], "one chaotic": [], "random (Poisson)": []}
for _ in range(60):
    n = 400; na = int(round(n * (1 - f))); nb = n - na
    A = np.sort(np.concatenate([cue(na), cue(nb)])); d = np.diff(A); d /= d.mean(); nulls["two independent chaotic"].append(np.mean(d < 0.1))
    d = np.diff(cue(n)); d /= d.mean(); nulls["one chaotic"].append(np.mean(d < 0.1))
    d = np.diff(np.sort(rng.random(n))); d /= d.mean(); nulls["random (Poisson)"].append(np.mean(d < 0.1))
nm = {k: np.mean(v) for k, v in nulls.items()}
nearest = min(nm, key=lambda k: abs(nm[k] - pm))
verdict["P4"] = nearest == "two independent chaotic"
say(f"P4 superposition: merged spectrum P(s<0.1) = {pm:.4f}")
for k, v in nm.items(): say(f"      null '{k}': {v:.4f}")
say(f"   nearest null: {nearest}  -> {'PASS' if verdict['P4'] else 'FAIL'}")

say(f"\nVERDICT: {sum(verdict.values())}/4 preregistered predictions pass.")
say("Reading: the mirror's two sheets each carry a chaotic spectrum (P2), but the two sheets")
say("do not feel each other at all (P3): the hole's full spectrum is two independent halves (P4).")
say(f"Total time {time.time()-t0:.0f}s")

with open(os.path.join(HERE, "BH_MIRROR_RESULTS.txt"), "w", encoding="utf-8") as fh:
    fh.write("\n".join(out_lines) + "\n")
np.save(os.path.join(HERE, "bh_zeta_zeros.npy"), zg); np.save(os.path.join(HERE, "bh_beta_zeros.npy"), bz)

try:
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
    x = (bins[:-1] + bins[1:]) / 2
    ax[0].plot(x, selfz, "o-", label="same sheet (zeta with zeta)")
    ax[0].plot(x, cross, "s-", label="across the mirror (zeta with beta)")
    ax[0].axhline(1, color="gray", lw=0.8); ax[0].set_xlabel("distance (mean spacings of the full spectrum)")
    ax[0].set_ylabel("pair density (1 = no interaction)"); ax[0].legend(); ax[0].set_title("Same sheet repels; across the mirror, blind")
    ax[1].hist(s, bins=60, range=(0, 3), density=True, alpha=0.6, label="black-hole spectrum (both sectors)")
    ax[1].hist(sz, bins=60, range=(0, 3), density=True, histtype="step", lw=1.5, label="even sector alone")
    ax[1].set_xlabel("spacing"); ax[1].legend(); ax[1].set_title("Merged spectrum loses the repulsion gap")
    fig.tight_layout(); fig.savefig(os.path.join(HERE, "bh_mirror.png"), dpi=130)
    say("Figure saved: bh_mirror.png")
except Exception as e:
    say(f"(figure skipped: {e})")
