"""Prime races: is each race decided by one ratio, imbalance over shimmer? (one command)

Two teams of primes, by remainder mod q: team a against team b. They mirror each other.
Normalised gap E(x) = phi(q) * (pi(x;q,a) - pi(x;q,b)) * ln(x) / sqrt(x).
  imbalance  mu  = average of E: theory (Rubinstein-Sarnak, under GRH, now proved)
                   says mu = c(b) - c(a), where c(r) = number of square roots of r mod q.
  shimmer    sigma = spread of E, which comes from the zeros.
PREDICTIONS, stated before running:
  R2: the share of the time team a leads (logarithmic measure) is set by mu/sigma alone:
      within 0.05 of Phi(mu/sigma) (the bell-curve rule) in every race.
  R3: races between two square classes have mu = 0 and split close to 50/50 (within 0.15).
Then a physics check of the same "two sides" ratio: the Cabibbo angle against
the down/strange mass ratio (Gatto-Sartori-Tonin, 1968).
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
from math import gcd, erf, sqrt, log

X = 10 ** 8
sieve = np.ones(X + 1, bool); sieve[:2] = False
for i in range(2, int(X ** 0.5) + 1):
    if sieve[i]:
        sieve[i * i::i] = False
P = np.nonzero(sieve)[0]
print(f"primes up to {X:.0e}: {len(P)}")


def phi(q):
    return sum(1 for k in range(1, q + 1) if gcd(k, q) == 1)


def c(q, r):
    return sum(1 for x in range(q) if (x * x - r) % q == 0)


Phi = lambda z: 0.5 * (1 + erf(z / sqrt(2)))

races = [(3, 2, 1), (4, 3, 1), (5, 2, 1), (5, 3, 4), (5, 2, 4), (8, 3, 1), (8, 5, 1), (8, 7, 1),
         (12, 5, 1), (12, 11, 1), (7, 3, 1), (7, 5, 2), (5, 4, 1), (8, 7, 3), (12, 7, 5)]
grid = np.exp(np.linspace(log(1e3), log(X), 4000))
pos = np.searchsorted(P, grid, side="right")       # number of primes <= x
w = np.log(P[1:] / P[:-1])                         # log-measure between consecutive primes
mask = P[:-1] >= 1e3
print(f"\n{'race':>12} | {'mu theory':>9} {'mu meas':>8} {'sigma':>6} | {'a leads':>8} {'Phi(mu/s)':>9}")
r2 = r3 = True
rows = []
for q, a, b in races:
    ca = np.cumsum(P % q == a); cb = np.cumsum(P % q == b)
    d = ca - cb
    Eg = np.where(pos > 0, d[np.maximum(pos - 1, 0)], 0) * phi(q) * np.log(grid) / np.sqrt(grid)
    mu_t, mu_m, s = c(q, b) - c(q, a), Eg.mean(), Eg.std()
    lead = (w[mask] * (d[:-1][mask] > 0)).sum() / w[mask].sum()
    pred = Phi(mu_m / s)
    rows.append((q, a, b, mu_t, mu_m, s, lead, pred))
    print(f"{f'mod {q}: {a} v {b}':>12} | {mu_t:>9} {mu_m:>8.2f} {s:>6.2f} | {lead:>8.4f} {pred:>9.4f}")
    if abs(lead - pred) > 0.05:
        r2 = False
    if mu_t == 0 and abs(lead - 0.5) > 0.15:
        r3 = False

print()
print(f"R2 one ratio decides each race:  {'PASS' if r2 else 'FAIL'}")
print(f"R3 square-vs-square races even:  {'PASS' if r3 else 'FAIL'}")

zs = np.array([r[4] / r[5] for r in rows]); ls = np.array([r[6] for r in rows])
order = np.argsort(zs)
print("\nraces sorted by ratio mu/sigma (imbalance over shimmer):")
for i in order:
    q, a, b = rows[i][:3]
    print(f"   mod {q}: {a} v {b}   ratio {zs[i]:+.2f}   team a leads {ls[i]*100:6.2f}% of the time")

# ---- physics: same two-sided ratio in quark mixing ----
ms_md = 20.0      # PDG/FLAG: m_s / m_ud = 27.2-27.4 and m_u/m_d = 0.47  =>  m_s/m_d ~ 20.0
Vus = 0.2243      # PDG
print(f"\nCabibbo check: sqrt(m_d/m_s) = {sqrt(1/ms_md):.4f}  vs  |V_us| = {Vus}  "
      f"({(sqrt(1/ms_md)/Vus - 1)*100:+.1f}%)")
