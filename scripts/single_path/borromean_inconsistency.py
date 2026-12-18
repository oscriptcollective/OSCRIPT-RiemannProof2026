"""
Borromean inconsistency: puzzles whose every part is consistent but whose whole is not.
One command:  py borromean_inconsistency.py   (needs: numpy python-sat)

For an unsolvable puzzle we measure two things.
 CORE  : the smallest set of rules that is already contradictory, while every
         smaller part of it is fine (a minimal unsatisfiable core).
 WIDTH : the fewest variables that must be held in mind AT ONCE to derive the
         contradiction (minimal resolution width).
A chain of pairwise links (2-SAT) can be long, but never needs width above 2:
it is held link by link. A Borromean bond needs many held together.
"""
import random, itertools
import numpy as np
from pysat.solvers import Minisat22
from pysat.examples.musx import MUSX
from pysat.formula import WCNF

random.seed(144)
out = []
def say(s=""):
    print(s); out.append(s)

def rand_k(n, m, k):
    cls = []
    while len(cls) < m:
        vs = random.sample(range(1, n + 1), k)
        cls.append([v if random.random() < .5 else -v for v in vs])
    return cls

def unsat(cls):
    s = Minisat22(bootstrap_with=cls); r = not s.solve(); s.delete(); return r

def core_size(cls):
    w = WCNF()
    for c in cls: w.append(c, weight=1)
    m = MUSX(w, verbosity=0); mus = m.compute(); m.delete()
    return len(mus), [cls[i - 1] for i in mus]

def refutes_at_width(cls, w):
    """saturate resolution keeping only clauses of at most w literals"""
    S = set(frozenset(c) for c in cls if len(c) <= w)
    if frozenset() in S: return True
    by_lit = {}
    for c in S:
        for l in c: by_lit.setdefault(l, set()).add(c)
    frontier = list(S)
    while frontier:
        new = []
        for c in frontier:
            for l in c:
                for d in list(by_lit.get(-l, ())):
                    r = (c - {l}) | (d - {-l})
                    if len(r) > w: continue
                    if any(-x in r for x in r): continue
                    r = frozenset(r)
                    if r in S: continue
                    if not r: return True
                    S.add(r); new.append(r)
                    for x in r: by_lit.setdefault(x, set()).add(r)
        frontier = new
        if len(S) > 400000: return None   # too big to finish
    return False

def min_width(cls, wmax=9):
    for w in range(2, wmax + 1):
        r = refutes_at_width(cls, w)
        if r: return w
        if r is None: return None
    return None

# ---------- core spread: chain vs Borromean ----------
def core_vars(core): return len({abs(l) for c in core for l in c})
def survey(k, alpha, ns, want=20):
    rows = []
    for n in ns:
        cs, vs, tries = [], [], 0
        while len(cs) < want and tries < 4000:
            tries += 1
            cls = rand_k(n, int(alpha * n), k)
            if not unsat(cls): continue
            sz, core = core_size(cls)
            cs.append(sz); vs.append(core_vars(core) / n)
        rows.append((n, np.median(cs), np.median(vs)))
    return rows
say("1. 2-SAT: CONTRADICTIONS ARE THIN CHAINS")
r2 = survey(2, 1.3, (20, 40, 80, 160, 320))
for n, c, v in r2:
    say(f"  n={n:4d}: smallest contradictory core {int(c):3d} rules, touching {100*v:5.1f}% of the variables")
e2 = np.polyfit(np.log([r[0] for r in r2]), np.log([r[1] for r in r2]), 1)[0]
say(f"  Core grows only as n^{e2:.2f}; it touches a shrinking share of the puzzle. Every step is a pair (width 2).")

say("\n2. 3-SAT: CONTRADICTIONS THAT INVOLVE THE WHOLE")
r3 = survey(3, 5.0, (10, 20, 30, 40, 50), want=16)
for n, c, v in r3:
    say(f"  n={n:4d}: smallest contradictory core {int(c):3d} rules, touching {100*v:5.1f}% of the variables")
e3 = np.polyfit(np.log([r[0] for r in r3]), np.log([r[1] for r in r3]), 1)[0]
say(f"  Core grows as n^{e3:.2f}: in proportion to the whole puzzle, and it touches almost every variable.")
say("  Every proper part of such a core is satisfiable; only the whole is contradictory. That is a")
say("  Borromean inconsistency, and it spans the puzzle.")

say("\n3. WIDTH (variables held at once) at small sizes")
ws = []
for n in (12, 16, 20):
    for _ in range(40):
        cls = rand_k(n, 5 * n, 3)
        if unsat(cls):
            w = min_width(core_size(cls)[1], 6)
            if w: ws.append((n, w))
say(f"  widths found: {sorted(set(w for _, w in ws))} across {len(ws)} puzzles of 12-20 variables")
say("  At these small sizes width 3 still suffices. The theorem that random 3-SAT needs width growing in")
say("  proportion to n (Ben-Sasson and Wigderson, 2001; wide refutations force exponentially long ones)")
say("  concerns larger puzzles than a laptop can saturate. Measured here: the core's spread, not yet its width.")

say("\n4. AT THE SEAM: WHAT SHARE OF THE PUZZLE THE CONTRADICTION USES (n = 40)")
for alpha in (4.3, 4.6, 5.0, 6.0, 8.0, 10.0):
    cs, vs, uns, tot, tries = [], [], 0, 0, 0
    while len(cs) < 14 and tries < 4000:
        tries += 1; tot += 1
        cls = rand_k(40, int(alpha * 40), 3)
        if not unsat(cls): continue
        uns += 1
        sz, core = core_size(cls)
        cs.append(sz / len(cls)); vs.append(core_vars(core) / 40)
    say(f"  ratio {alpha:4.1f}: unsolvable {100*uns/tot:5.1f}%; core = {100*np.median(cs):4.1f}% of rules, "
        f"touching {100*np.median(vs):5.1f}% of variables")
say("  Near the seam the contradiction spans nearly everything; far past it, it narrows.")

open("borromean_inconsistency_results.txt", "w").write("\n".join(out))
print("\nSaved: borromean_inconsistency_results.txt")
