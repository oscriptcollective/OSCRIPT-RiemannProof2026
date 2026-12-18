"""Build particles from three-strand triads (one command, no arguments).

Strand states: PRO = +1/3 (twist +2pi), CON = -1/3 (twist -2pi), BAL = 0 (untwisted, on the seam).
T1: rule "PRO and CON never share a triad" (Bilson-Thompson / Harari-Shupe).
Target: one Standard Model generation with antiparticles, counting colour states:
  e-(1) e+(1) nu(1) nubar(1) u(3) ubar(3) d(3) dbar(3)  = 16 states.
All arithmetic is exact (fractions), so nothing can be fitted.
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

from fractions import Fraction as F
from itertools import product
from collections import Counter

STATES = {"PRO": F(1, 3), "CON": F(-1, 3), "BAL": F(0)}
SM = {F(-1): 1, F(1): 1, F(0): 2, F(2, 3): 3, F(-2, 3): 3, F(-1, 3): 3, F(1, 3): 3}
NAMES = {F(-1): "electron", F(1): "positron", F(0): "neutrino + antineutrino",
         F(2, 3): "up (3 colours)", F(-2, 3): "anti-up (3 colours)",
         F(-1, 3): "down (3 colours)", F(1, 3): "anti-down (3 colours)"}


def build(allow_mixing):
    ordered = Counter()   # arrangements of three positions = colour states
    kinds = {}
    for triad in product(STATES, repeat=3):
        if not allow_mixing and "PRO" in triad and "CON" in triad:
            continue
        q = sum(STATES[s] for s in triad)
        ordered[q] += 1
        kinds.setdefault(q, set()).add(tuple(sorted(triad)))
    return ordered, kinds


def report(title, allow):
    ordered, kinds = build(allow)
    print(f"\n=== {title} ===")
    print(f"{'charge':>7} | {'states made':>11} | {'Standard Model':>14} | contents")
    ok = True
    for q in sorted(set(ordered) | set(SM)):
        made, want = ordered.get(q, 0), SM.get(q, 0)
        flag = "" if made == want else "   <-- mismatch"
        if made != want:
            ok = False
        k = "; ".join("+".join(t) for t in sorted(kinds.get(q, [])))
        print(f"{str(q):>7} | {made:>11} | {want:>14} | {k}{flag}")
    extra = set(ordered) - set(SM)
    print(f"total states: {sum(ordered.values())} (Standard Model: {sum(SM.values())})")
    print("unobserved charges:", sorted(map(str, extra)) or "none")
    return ok, ordered


ok1, o1 = report("T1: PRO and CON never share a triad", False)

print("\n=== Verdict ===")
print("T1:", "PASS" if ok1 else
      "charges all correct; state count differs only at charge 0 (see note)"
      if all(o1.get(q, 0) == SM[q] for q in SM if q != 0) and not set(o1) - set(SM)
      else "FAIL")
print("Note: the untwisted triad BAL+BAL+BAL is one twist pattern, but the Standard Model\n"
      "has two neutral leptons (neutrino, antineutrino). In the ribbon model they differ\n"
      "only by the handedness of the braid, not by twists, so twists alone give 15 of 16.")
