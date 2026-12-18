"""Triad networks: does the odd strand reach out, and do triads bind where pairs do not?
(one command, no arguments)

Each strand is a quantum spin-1/2. Inside a group every pair of strands is coupled (strength J = 1,
antiferromagnetic: opposite orientations are favoured, a PRO/CON pull). Two groups are linked by one
bond of strength K between one strand of each.

PREDICTIONS, stated before running:
  N1 (residue): an isolated triad cannot cancel; its lowest state keeps net spin 1/2.
     An isolated pair cancels completely: net spin 0.
  N2 (two pair, one reaches out): in two linked triads, inside each triad the two strands NOT on the
     link form the strongest bond, and the linked strand's strongest bond is across the link.
  N3 (binding): linking two triads lowers the energy at least 5 times more per link than linking
     two pairs the same way, at K = 0.5 and K = 1.
  N4 (monogamy): the linked strand is more entangled (concurrence) with its partner across the link
     than with either strand inside its own triad.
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
from itertools import combinations

sx = np.array([[0, 1], [1, 0]]) / 2; sy = np.array([[0, -1j], [1j, 0]]) / 2; sz = np.array([[1, 0], [0, -1]]) / 2

def op(o, i, n):
    m = np.array([[1]])
    for k in range(n):
        m = np.kron(m, o if k == i else np.eye(2))
    return m

def SS(i, j, n):
    return sum(op(o, i, n) @ op(o, j, n) for o in (sx, sy, sz)).real

def ham(groups, links, K, n):
    H = np.zeros((2 ** n, 2 ** n))
    for g in groups:
        for i, j in combinations(g, 2):
            H += SS(i, j, n)
    for i, j in links:
        H += K * SS(i, j, n)
    return H

def ground(H):
    E, V = np.linalg.eigh(H)
    deg = np.abs(E - E[0]) < 1e-9
    rho = V[:, deg] @ V[:, deg].conj().T / deg.sum()   # equal mixture of the lowest states
    return E[0], int(deg.sum()), rho

def corr(rho, i, j, n):
    return float(np.trace(rho @ SS(i, j, n)).real)      # -0.75 = perfect singlet pair

def reduced(rho, i, j, n):
    r = rho.reshape([2] * (2 * n))
    keep = [i, j]
    others = [k for k in range(n) if k not in keep]
    for k in sorted(others, reverse=True):
        r = np.trace(r, axis1=k, axis2=k + r.ndim // 2)
    return r.reshape(4, 4)

def concurrence(r):
    Y = np.kron(np.array([[0, -1j], [1j, 0]]), np.array([[0, -1j], [1j, 0]]))
    R = r @ Y @ r.conj() @ Y
    ev = np.sqrt(np.abs(np.sort(np.linalg.eigvals(R).real)[::-1]))
    return max(0.0, ev[0] - ev[1] - ev[2] - ev[3])

def total_spin(rho, n):
    S2 = sum((sum(op(o, i, n) for i in range(n))) @ (sum(op(o, i, n) for i in range(n))) for o in (sx, sy, sz))
    s2 = float(np.trace(rho @ S2).real)
    return (-1 + np.sqrt(1 + 4 * s2)) / 2

# N1
E3, d3, r3 = ground(ham([(0, 1, 2)], [], 0, 3))
E2, d2, r2 = ground(ham([(0, 1)], [], 0, 2))
print(f"N1: lone triad: lowest energy {E3:.3f}, {d3} lowest states, net spin {total_spin(r3,3):.2f}")
print(f"    lone pair:  lowest energy {E2:.3f}, {d2} lowest state,  net spin {total_spin(r2,2):.2f}")
n1 = abs(total_spin(r3, 3) - 0.5) < 1e-6 and abs(total_spin(r2, 2)) < 1e-6
print(f"    -> {'PASS' if n1 else 'FAIL'}")

ok2 = ok3 = ok4 = True
for K in (0.5, 1.0):
    # two triads: strands 0,1,2 and 3,4,5; link 2-3
    n = 6
    E, d, rho = ground(ham([(0, 1, 2), (3, 4, 5)], [(2, 3)], K, n))
    bind_t = 2 * E3 - E
    inside_free = corr(rho, 0, 1, n); inside_link = [corr(rho, 0, 2, n), corr(rho, 1, 2, n)]
    across = corr(rho, 2, 3, n)
    c_across = concurrence(reduced(rho, 2, 3, n))
    c_inside = [concurrence(reduced(rho, 0, 2, n)), concurrence(reduced(rho, 1, 2, n))]
    c_free = concurrence(reduced(rho, 0, 1, n))
    # two pairs: strands 0,1 and 2,3; link 1-2
    Ep, dp, rp = ground(ham([(0, 1), (2, 3)], [(1, 2)], K, 4))
    bind_p = 2 * E2 - Ep
    print(f"\nK = {K}: two linked triads ({d} lowest states)")
    print(f"   bond strength (spin correlation, -0.75 = perfect pair):")
    print(f"     the two unlinked strands of a triad: {inside_free:+.3f}")
    print(f"     linked strand with its own triad:     {inside_link[0]:+.3f}, {inside_link[1]:+.3f}")
    print(f"     linked strand across the link:        {across:+.3f}")
    print(f"   entanglement (concurrence, 1 = maximal): unlinked pair {c_free:.3f}; "
          f"linked strand inside {c_inside[0]:.3f}, {c_inside[1]:.3f}; across {c_across:.3f}")
    print(f"   binding per link: triads {bind_t:.4f}   pairs {bind_p:.4f}   ratio {bind_t/max(bind_p,1e-12):.1f}")
    ok2 &= inside_free < min(inside_link) and across < min(inside_link)
    ok3 &= bind_t >= 5 * bind_p
    ok4 &= c_across > max(c_inside)

print(f"\nN2 two pair, one reaches out: {'PASS' if ok2 else 'FAIL'}")
print(f"N3 triads bind, pairs barely: {'PASS' if ok3 else 'FAIL'}")
print(f"N4 monogamy, linked strand entangled outward: {'PASS' if ok4 else 'FAIL'}")

# a ring of four triads, each joined to the next by one strand: does the network hold together?
n = 12
groups = [(0, 1, 2), (3, 4, 5), (6, 7, 8), (9, 10, 11)]
links = [(2, 3), (5, 6), (8, 9), (11, 0)]   # each triad gives one strand forward, receives one backward
E, d, rho = ground(ham(groups, links, 1.0, n))
print(f"\nRing of four triads (each linked to both neighbours, K = 1): {d} lowest states, "
      f"binding per link {(4*E3 - E)/4:.4f}")
print(f"   in each triad, strands 0 and 2 carry links and strand 1 is free. Bonds: (0,1) {corr(rho,0,1,n):+.3f}, (1,2) {corr(rho,1,2,n):+.3f}, (0,2) {corr(rho,0,2,n):+.3f}, "
      f"across (2,3) {corr(rho,2,3,n):+.3f}")
