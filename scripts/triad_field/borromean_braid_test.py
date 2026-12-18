"""T3: the Borromean braid and its powers (one command, no arguments).

The Borromean rings are the closure of the 3-strand braid b = s1 * s2^-1, cubed.
This script computes, for b^k (k = 1..5) and controls, exactly:
  components, pairwise linking numbers, writhe (PRO crossings minus CON crossings),
  the Jones polynomial, whether it is its own mirror (no handedness),
  and its crossing number (span of the Jones polynomial; exact for these alternating closures).

PREDICTIONS, stated before running:
  P1 (two equals cancel, three hold): b^3 has 3 components, every pairwise linking
     number is 0, yet the link is not the unlink (Jones differs from the unlink's).
  P2 (the 16th state): the neutrino and antineutrino are supposed to differ only by
     braid handedness. If every closure in the b^k family is its own mirror, this
     family cannot carry that handedness, and the 16th state must come from elsewhere.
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

from math import log
from itertools import product


# ---------- Laurent polynomials in A ----------
def padd(p, q, s=1):
    r = dict(p)
    for e, c in q.items():
        r[e] = r.get(e, 0) + s * c
    return {e: c for e, c in r.items() if c}


def pmul(p, q):
    r = {}
    for e1, c1 in p.items():
        for e2, c2 in q.items():
            r[e1 + e2] = r.get(e1 + e2, 0) + c1 * c2
    return {e: c for e, c in r.items() if c}


def ppow(p, n):
    r = {0: 1}
    for _ in range(n):
        r = pmul(r, p)
    return r


DELTA = {2: -1, -2: -1}          # -A^2 - A^-2


def bracket(word, n=3, conv=1):
    """Kauffman bracket of the closure of a braid word (list of +-i, i = 1..n-1)."""
    L = len(word)
    idx = lambda pos, lev: pos * (L + 1) + (lev % L if L else 0)
    total = {}
    for state in product((0, 1), repeat=L):
        parent = list(range(n * (L + 1)))

        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        def union(a, b):
            parent[find(a)] = find(b)

        nA = 0
        for t, g in enumerate(word):
            i, s = abs(g) - 1, (1 if g > 0 else -1)
            for j in range(n):
                if j not in (i, i + 1):
                    union(idx(j, t), idx(j, t + 1))
            a, b, c, d = idx(i, t), idx(i + 1, t), idx(i, t + 1), idx(i + 1, t + 1)
            horizontal_is_A = (s * conv == 1)
            choose_A = state[t] == 0
            if choose_A == horizontal_is_A:
                union(a, b); union(c, d)
            else:
                union(a, c); union(b, d)
            nA += choose_A
        used = {find(idx(p, t)) for p in range(n) for t in range(L)} if L else set(range(n))
        loops = len(used)
        term = pmul({nA - (L - nA): 1}, ppow(DELTA, loops - 1))
        total = padd(total, term)
    return total


def jones(word, conv=1):
    w = sum(1 if g > 0 else -1 for g in word)
    f = {3 * (-w): (-1) ** w}    # (-A^3)^(-w)
    return pmul(f, bracket(word, conv=conv))


# pick the sign convention that makes known unknots give V = 1
for CONV in (1, -1):
    if jones([1, 2], CONV) == {0: 1} and jones([-1, -2], CONV) == {0: 1}:
        break
else:
    raise SystemExit("convention check failed")


def mirror(p):
    return {-e: c for e, c in p.items()}


def t_form(p):
    """Express a Laurent polynomial in A (exponents divisible by 4 for knots) as one in t = A^-4."""
    out = {}
    for e, c in p.items():
        out[-e / 4] = c
    return dict(sorted(out.items()))


def components(word, n=3):
    perm = list(range(n))
    for g in word:
        i = abs(g) - 1
        perm[i], perm[i + 1] = perm[i + 1], perm[i]
    # perm[pos] = original strand now at pos; cycles of the permutation = components
    step = {perm[p]: p for p in range(n)}
    seen, comps = set(), []
    for s in range(n):
        if s in seen:
            continue
        c, x = [], s
        while x not in seen:
            seen.add(x); c.append(x); x = step[x]
        comps.append(c)
    return comps


def linking(word, n=3):
    comps = components(word, n)
    comp_of = {s: k for k, c in enumerate(comps) for s in c}
    pos = list(range(n))          # pos[p] = strand at position p
    lk = {}
    for g in word:
        i, s = abs(g) - 1, (1 if g > 0 else -1)
        a, b = comp_of[pos[i]], comp_of[pos[i + 1]]
        if a != b:
            key = tuple(sorted((a, b)))
            lk[key] = lk.get(key, 0) + s
        pos[i], pos[i + 1] = pos[i + 1], pos[i]
    return len(comps), {k: v / 2 for k, v in lk.items()}


def describe(name, word):
    V = jones(word, CONV)
    ncomp, lk = linking(word)
    w = sum(1 if g > 0 else -1 for g in word)
    T = t_form(V)
    span = (max(T) - min(T)) if T else 0
    amph = V == mirror(V)
    unlink = jones([], CONV)  # 3-component unlink
    print(f"\n{name}: word={word}")
    print(f"  components={ncomp}  writhe={w}  pairwise linking={lk or 'none (single component)'}")
    print(f"  Jones (in t): {T}")
    print(f"  crossing number (Jones span) = {span:g}   own mirror (no handedness) = {amph}")
    return dict(V=V, ncomp=ncomp, lk=lk, w=w, span=span, amph=amph, unlink=unlink)


b = [1, -2]
print("Controls")
describe("unknot s1 s2", [1, 2])
tre = describe("trefoil (s1 s2)^2, a knot with handedness", [1, 2, 1, 2])
describe("3-component unlink (empty braid)", [])

print("\nThe Borromean family (s1 s2^-1)^k")
res = {k: describe(f"k={k}", b * k) for k in range(1, 6)}

print("\n=== Predictions ===")
r3 = res[3]
p1 = r3["ncomp"] == 3 and all(v == 0 for v in r3["lk"].values()) and r3["V"] != r3["unlink"]
print(f"P1 two cancel, three hold: {'PASS' if p1 else 'FAIL'}"
      f"  (pairwise linking {list(r3['lk'].values()) or [0,0,0]}, linked as three: {r3['V'] != r3['unlink']})")
all_amph = all(r["amph"] for r in res.values())
print(f"P2 family carries no handedness: {all_amph} (control trefoil own mirror: {tre['amph']})"
      f" -> {'the 16th state cannot come from this family' if all_amph else 'handedness available'}")
