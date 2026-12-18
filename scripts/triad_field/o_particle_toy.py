"""Toy O particle: three quantum oscillators joined only by a three-way coupling.
One command, no arguments.  H = sum_i (n_i + 1/2) + g * V
  three-way ("Borromean") coupling: V3 = x1^2 x2^2 x3^2   (no pair terms at all)
  pairwise control:                 V2 = x1^2 x2^2 + x2^2 x3^2 + x3^2 x1^2

PREDICTIONS, stated before running:
  P1 (pairs cannot move the third, classically): with V3, energy in oscillators 1 and 2
     can never reach oscillator 3 if it starts exactly at rest (force on x3 is proportional to x3).
  P2 (the seam is never at rest): quantum mechanically, oscillator 3 has zero-point motion,
     so energy DOES reach it.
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
from itertools import combinations_with_replacement, permutations
from scipy.sparse import lil_matrix, csr_matrix, kron, identity, diags
from scipy.sparse.linalg import expm_multiply
from scipy.linalg import eigh


def x2_op(N):
    """x^2 = (a + a^dag)^2 / 2 on Fock states 0..N-1."""
    m = lil_matrix((N, N))
    for n in range(N):
        m[n, n] = n + 0.5
        if n + 2 < N:
            v = 0.5 * np.sqrt((n + 1) * (n + 2))
            m[n, n + 2] = m[n + 2, n] = v
    return csr_matrix(m)


def build(N, which):
    X = x2_op(N)
    I = identity(N, format="csr")
    num = diags(np.arange(N) + 0.5)
    H0 = kron(kron(num, I), I) + kron(kron(I, num), I) + kron(kron(I, I), num)
    X1, X2, X3 = kron(kron(X, I), I), kron(kron(I, X), I), kron(kron(I, I), X)
    V = (X1 @ X2 @ X3) if which == 3 else (X1 @ X2 + X2 @ X3 + X3 @ X1)
    return csr_matrix(H0), csr_matrix(V)


# ---------- P1: classical, exact ----------
print("P1 (classical): force on x3 from V3 is -2 g x1^2 x2^2 x3, which is 0 whenever x3 = 0 and")
print("    its velocity is 0, so oscillator 3 stays exactly at rest forever.  PASS by exact algebra.")

# ---------- P2: quantum transfer into a resting oscillator ----------
N = 22
H0, V3 = build(N, 3)
idx = lambda a, b, c: (a * N + b) * N + c
psi0 = np.zeros(N ** 3, complex); psi0[idx(3, 3, 0)] = 1
n3 = np.tile(np.arange(N), N * N).astype(float)
ts = np.linspace(0, 60, 241)
print("\nP2 (quantum): start with 3 quanta in oscillators 1 and 2, oscillator 3 in its ground state.")
gs, peaks = [0.005, 0.01, 0.02, 0.04], []
for g in gs:
    H = (H0 + g * V3).tocsc()
    states = expm_multiply(-1j * H, psi0, start=0, stop=60, num=241, endpoint=True)
    occ = (np.abs(states) ** 2) @ n3
    peaks.append(occ.max())
    print(f"   g={g:<6} largest energy reaching oscillator 3: <n3> = {occ.max():.3e} quanta")
print(f"   energy reaches the resting oscillator at every coupling: {all(p > 0.01 for p in peaks)}")

