"""Toy O particle, part 2 (one command, no arguments).
Three quantum oscillators, coupling g * x1^2 x2^2 x3^2 (three-way only) or pairwise control.

PREDICTIONS, stated before running:
  A (vacuum shimmer): in the lowest-energy state of the coupled triad, each oscillator
    holds a nonzero number of quanta: the vacuum itself shimmers. Grows as g^2 at small g.
  B (third law, "three in slight imbalance hold"): give oscillator 3 frequency 1 + d.
    Start with 3 quanta in oscillators 1 and 2. Measure how much energy oscillator 3 shares
    (time-average of n3) and how steady that sharing is (swing / average).
    Prediction: the steadiest sharing (smallest swing/average) occurs at a small NONZERO
    imbalance d, not at perfect balance d = 0 and not at large d.
    Fails if steadiness is best at d = 0, or simply improves as d grows.
  C (patterns vs smear, rerun with a much larger basis): level-spacing ratio <r>.
    Poisson (patterned) 0.386, GOE (chaotic) 0.531; values near 1 mean an evenly spaced
    ladder (even more regular). Prediction: three-way stays closer to Poisson than pairwise.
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
from itertools import permutations, combinations_with_replacement
from scipy.linalg import eigh


def x2(n, m):
    """<n| x^2 |m> for one oscillator, x = (a + a^dag)/sqrt 2."""
    if n == m:
        return n + 0.5
    if abs(n - m) == 2:
        k = min(n, m)
        return 0.5 * np.sqrt((k + 1) * (k + 2))
    return 0.0


# ---------- sector Hamiltonian for given parities (exact time evolution by diagonalising) ----------
def sector(par, N, w, g, which=3):
    lv = [list(range(p, N, 2)) for p in par]
    states = [(a, b, c) for a in lv[0] for b in lv[1] for c in lv[2]]
    idx = {s: i for i, s in enumerate(states)}
    H = np.zeros((len(states), len(states)))
    for i, s in enumerate(states):
        H[i, i] += sum(w[k] * (s[k] + 0.5) for k in range(3))
        for d in product3():
            t = tuple(s[k] + d[k] for k in range(3))
            if t not in idx:
                continue
            e = [x2(s[k], t[k]) for k in range(3)]
            if which == 3:
                v = e[0] * e[1] * e[2]
            else:
                same = [s[k] == t[k] for k in range(3)]
                v = 0.0
                for a, b in ((0, 1), (1, 2), (0, 2)):
                    c = 3 - a - b
                    if same[c]:
                        v += e[a] * e[b]
            H[i, idx[t]] += g * v
    return states, H


def product3():
    r = (-2, 0, 2)
    return [(a, b, c) for a in r for b in r for c in r]


N = 24
print("A: the vacuum shimmer (lowest-energy state of the coupled triad)")
gsA, occA = [0.01, 0.02, 0.04, 0.08, 0.16], []
for g in gsA:
    st, H = sector((0, 0, 0), N, (1, 1, 1), g)
    E, V = eigh(H)
    n3 = np.array([s[2] for s in st])
    occ = (V[:, 0] ** 2) @ n3
    occA.append(occ)
    print(f"   g={g:<5} quanta in each oscillator at rest-state: {occ:.3e}")
pA = np.polyfit(np.log(gsA), np.log(occA), 1)[0]
print(f"   nonzero at every g: {all(o > 0 for o in occA)};  growth power {pA:.2f} (predicted 2)")

print("\nB: slight imbalance. Oscillator 3 frequency = 1 + d; start |3,3,0>; g = 0.02; times 0..2000")
g = 0.02
ts = np.linspace(0, 2000, 4001)
rowsB = []
for d in (0.0, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.3):
    st, H = sector((1, 1, 0), N, (1, 1, 1 + d), g)
    E, V = eigh(H)
    i0 = st.index((3, 3, 0))
    c = V[i0, :]                                  # overlaps with eigenstates
    n3 = np.array([s[2] for s in st], float)
    A = V.T @ (n3[:, None] * V)                   # n3 in eigenbasis
    phases = np.exp(-1j * np.outer(ts, E))        # (T, M)
    amp = phases * c                               # coefficient of each eigenstate at time t
    occ = np.real(np.einsum("ti,ij,tj->t", amp.conj(), A, amp))
    late = occ[len(ts) // 4:]
    mean, swing = late.mean(), late.std()
    rowsB.append((d, mean, swing, swing / mean))
    print(f"   d={d:<6} shared with osc 3: avg {mean:.3f} quanta, swing {swing:.3f}, swing/avg {swing/mean:.3f}")
best = min(rowsB, key=lambda r: r[3])
print(f"   steadiest sharing at d = {best[0]}  ->  "
      f"{'PASS (small nonzero imbalance)' if 0 < best[0] <= 0.05 else 'FAIL'}")


# ---------- C: level statistics, fully symmetric even sector, built directly ----------
def sym_H(K, g, which):
    basis = list(combinations_with_replacement(range(0, 2 * K + 1, 2), 3))
    idx = {b: i for i, b in enumerate(basis)}
    nperm = {b: len(set(permutations(b))) for b in basis}
    H = np.zeros((len(basis), len(basis)))
    for b in basis:
        i = idx[b]
        for p in set(permutations(b)):
            for d in product3():
                q = tuple(p[k] + d[k] for k in range(3))
                if min(q) < 0 or max(q) > 2 * K:
                    continue
                e = [x2(p[k], q[k]) for k in range(3)]
                if which == 3:
                    v = e[0] * e[1] * e[2]
                else:
                    v = sum(e[a] * e[b2] for a, b2 in ((0, 1), (1, 2), (0, 2)) if p[3 - a - b2] == q[3 - a - b2])
                v *= g
                if d == (0, 0, 0):
                    v += sum(x + 0.5 for x in p)
                if v:
                    j = idx[tuple(sorted(q))]
                    H[i, j] += v / np.sqrt(nperm[b] * nperm[tuple(sorted(q))])
    return eigh(H, eigvals_only=True)


def mean_r(E):
    s = np.diff(E)
    s = s[s > 1e-9]
    r = np.minimum(s[1:], s[:-1]) / np.maximum(s[1:], s[:-1])
    return r.mean(), r.std() / np.sqrt(len(r)), len(E)


print("\nC: patterns vs smear, larger basis (Poisson 0.386, GOE 0.531, even ladder -> 1)")
resC = {}
for which, label in ((3, "three-way"), (2, "pairwise ")):
    for g in (0.3, 1.0, 3.0):
        Ea, Eb = sym_H(26, g, which), sym_H(32, g, which)
        m = min(len(Ea), len(Eb))
        good = np.abs(Ea[:m] - Eb[:m]) < 1e-4 * np.maximum(1, np.abs(Eb[:m]))
        cut = m if good.all() else int(np.argmin(good))
        E = Eb[:cut][cut // 5:]
        r, err, n = mean_r(E)
        resC[(which, g)] = (r, n)
        print(f"   {label} g={g:<4} <r> = {r:.3f} +/- {err:.3f}  from {n} converged levels")
