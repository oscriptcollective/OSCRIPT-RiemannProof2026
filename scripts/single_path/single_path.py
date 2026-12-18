"""
The Single Path: Set Infinity, the arrow of time and P vs NP.
One command:  py single_path.py   (needs: numpy sympy python-sat)

Six measurements:
 A. Doubling the digits: does prime density halve, and do gaps double?
 B. Square-root balance in the primes (Mertens function and psi(x) - x).
 C. The cliff from two to three: 2-SAT vs 3-SAT, plain search vs learning.
 D. The seam: 3-SAT hardness peaks at the 4.27 threshold.
 E. Cancellation makes three easy again: 3-XOR-SAT by mirror (algebra) vs by path.
 F. "All at once": quantum (Grover) search gains exactly a square root.
"""
import math, random, time, sys
import numpy as np
from sympy import isprime, primerange
from pysat.solvers import Minisat22

random.seed(144); np.random.seed(144)
out = []
def say(s=""):
    print(s); out.append(s)

def fit_growth(ns, ys):
    """fit y ~ C * b^n ; return b"""
    ns, ys = np.array(ns, float), np.log(np.maximum(np.array(ys, float), 1e-9))
    s = np.polyfit(ns, ys, 1)[0]
    return math.exp(s)

def fit_power(xs, ys):
    xs, ys = np.log(np.array(xs, float)), np.log(np.array(ys, float))
    return np.polyfit(xs, ys, 1)[0]

# ---------------- A. doubling the digits ----------------
say("A. DOUBLING THE DIGITS")
def window_stats(d, W):
    start = 10**d
    ps = [x for x in range(start, start + W) if isprime(x)]
    dens = len(ps) / W
    gaps = np.diff(ps)
    return dens, gaps.mean() if len(gaps) else float('nan')
rows = []
for d, W in [(3, 2000), (6, 60000), (12, 60000), (24, 60000)]:
    dens, g = window_stats(d, W)
    rows.append((d, dens, g, 1 / math.log(10**d), math.log(10**d)))
    say(f"  {d:>2} digits: prime density {dens:.5f} (theory 1/ln x = {1/math.log(10**d):.5f}),"
        f" mean gap {g:6.2f} (theory ln x = {math.log(10**d):6.2f})")
for (d1, a1, g1, *_), (d2, a2, g2, *_) in zip(rows, rows[1:]):
    say(f"  {d1}->{d2} digits: density ratio {a2/a1:.3f}, gap ratio {g2/g1:.3f}")
say("  Doubling the digits halves the chance of being prime and doubles the gaps.")

# ---------------- B. square-root balance ----------------
say("\nB. SQUARE-ROOT BALANCE (primes 'as random as possible')")
X = 10**7
mu = np.ones(X + 1, dtype=np.int8); mu[0] = 0
is_p = np.ones(X + 1, bool); is_p[:2] = False
for p in range(2, int(X**0.5) + 1):
    if is_p[p]:
        is_p[p*p::p] = False
primes = np.nonzero(is_p)[0]
for p in primes:
    mu[p::p] *= -1
    if p * p <= X:
        mu[p*p::p*p] = 0
M = np.cumsum(mu.astype(np.int64))
xs = np.arange(1, X + 1)
ratio = np.abs(M[1:]) / np.sqrt(xs)
say(f"  Mertens M(x) = sum of mu(n): max |M(x)|/sqrt(x) for 1e3 < x < 1e7 = {ratio[1000:].max():.3f}")
# coin-flip comparison on the same squarefree positions
sq = np.nonzero(mu[1:])[0]
coins = np.zeros(X, np.int64); coins[sq] = np.random.choice([-1, 1], size=len(sq))
C = np.cumsum(coins)
say(f"  Same positions, fair coin flips: max |S(x)|/sqrt(x) = {(np.abs(C[1000:])/np.sqrt(xs[1000:])).max():.3f}")
logp = np.zeros(X + 1); logp[primes] = np.log(primes)
# prime powers for psi
for p in primes[primes <= int(X**0.5)]:
    pk = p * p
    while pk <= X:
        logp[pk] += math.log(p); pk *= p
psi = np.cumsum(logp)[1:]
r2 = np.abs(psi - xs) / np.sqrt(xs)
say(f"  |psi(x) - x| / sqrt(x): max for 1e3 < x < 1e7 = {r2[1000:].max():.3f}  (RH: stays below about log^2 x)")
say("  The primes' leftover grows like the square root, the size of a random walk.")

# ---------------- SAT tools ----------------
def rand_ksat(n, m, k):
    cls = []
    for _ in range(m):
        vs = random.sample(range(1, n + 1), k)
        cls.append([v if random.random() < 0.5 else -v for v in vs])
    return cls

def dpll_nodes(n, clauses, cap=2_000_000):
    """plain search with unit propagation, no learning: counts lamps lit (decisions)"""
    nodes = [0]
    sys.setrecursionlimit(10000)
    def simplify(cls, lit):
        new = []
        for c in cls:
            if lit in c: continue
            if -lit in c:
                c2 = [x for x in c if x != -lit]
                if not c2: return None
                new.append(c2)
            else:
                new.append(c)
        return new
    def solve(cls):
        if nodes[0] > cap: return None
        while True:
            unit = next((c[0] for c in cls if len(c) == 1), None)
            if unit is None: break
            cls = simplify(cls, unit)
            if cls is None: return False
        if not cls: return True
        nodes[0] += 1
        # most frequent variable
        cnt = {}
        for c in cls:
            for x in c: cnt[x] = cnt.get(x, 0) + 1
        lit = max(cnt, key=cnt.get)
        for l in (lit, -lit):
            s = simplify(cls, l)
            if s is not None:
                r = solve(s)
                if r: return True
                if r is None: return None
        return False
    solve([list(c) for c in clauses])
    return nodes[0]

def cdcl_conflicts(clauses):
    s = Minisat22(bootstrap_with=clauses)
    sat = s.solve(); st = s.accum_stats(); s.delete()
    return st['conflicts'] + st['decisions'] * 0, sat, st['decisions']

# ---------------- C. the cliff from two to three ----------------
say("\nC. THE CLIFF FROM TWO TO THREE (at each problem's own critical ratio)")
T = 24
res = {}
for k, alpha, ns in [(2, 1.0, [20, 40, 60, 80, 100]), (3, 4.26, [20, 30, 40, 50, 60])]:
    med = []
    for n in ns:
        vals = [dpll_nodes(n, rand_ksat(n, int(alpha * n), k)) for _ in range(T)]
        med.append(np.median(vals))
    b = fit_growth(ns, med)
    res[k] = (ns, med, b)
    say(f"  {k}-SAT, plain search (no memory): median lamps lit by n = " +
        ", ".join(f"{n}:{int(v)}" for n, v in zip(ns, med)) + f"   growth per variable x{b:.3f}")
say(f"  2-SAT grows like a polynomial; 3-SAT multiplies by about x{res[3][2]:.3f} per added variable.")

say("\n   Path memory (learning from past lamps; CDCL / MiniSat)")
for k, alpha, ns in [(2, 1.0, [100, 200, 400, 800]), (3, 4.26, [50, 100, 150, 200, 250])]:
    med = []
    for n in ns:
        vals = [cdcl_conflicts(rand_ksat(n, int(alpha * n), k))[0] for _ in range(T)]
        med.append(np.median(vals) + 1)
    b = fit_growth(ns, med)
    say(f"  {k}-SAT with learning: median conflicts by n = " +
        ", ".join(f"{n}:{int(v)-1}" for n, v in zip(ns, med)) + f"   growth per variable x{b:.4f}")
say("  Learning from past choices cuts the cost enormously, but for three it still grows exponentially.")

# ---------------- D. the seam at 4.27 ----------------
say("\nD. THE SEAM: 3-SAT HARDNESS AGAINST CLAUSES PER VARIABLE (n = 150, with learning)")
n = 150
best = (0, 0)
for alpha in np.arange(2.0, 7.01, 0.5).tolist() + [4.25]:
    alpha = round(alpha, 2)
    st = [cdcl_conflicts(rand_ksat(n, int(alpha * n), 3)) for _ in range(30)]
    med = np.median([s[0] for s in st]); fs = np.mean([s[1] for s in st])
    if med > best[0]: best = (med, alpha)
    say(f"  ratio {alpha:4.2f}: solvable {fs*100:5.1f}%   median conflicts {int(med)}")
say(f"  Hardness peaks near ratio {best[1]}, where solvable and unsolvable meet (theory: 4.27).")

# ---------------- E. cancellation: 3-XOR-SAT ----------------
say("\nE. WHERE PAIRS CANCEL, THREE IS EASY AGAIN: 3-XOR-SAT")
def rand_xor(n, m):
    rows = []
    for _ in range(m):
        vs = random.sample(range(n), 3); rows.append((vs, random.randint(0, 1)))
    return rows
def gauss_solve(n, rows):
    A = np.zeros((len(rows), n + 1), np.uint8)
    for i, (vs, b) in enumerate(rows):
        A[i, vs] = 1; A[i, n] = b
    r = 0
    for c in range(n):
        piv = next((i for i in range(r, len(A)) if A[i, c]), None)
        if piv is None: continue
        A[[r, piv]] = A[[piv, r]]
        for i in range(len(A)):
            if i != r and A[i, c]: A[i] ^= A[r]
        r += 1
    return not any((A[i, :n].sum() == 0 and A[i, n]) for i in range(len(A)))
def xor_cnf(rows):
    cls = []
    for vs, b in rows:
        a, c, d = (v + 1 for v in vs)
        for sa in (1, -1):
            for sc in (1, -1):
                for sd in (1, -1):
                    # forbid assignments with wrong parity
                    neg = (sa < 0) + (sc < 0) + (sd < 0)   # number of vars set True in forbidden pattern
                    if neg % 2 != b:
                        cls.append([sa * a, sc * c, sd * d])
    return cls
for n in [100, 200, 300, 400, 500]:
    rows_list = [rand_xor(n, int(0.9 * n)) for _ in range(8)]
    t0 = time.time(); [gauss_solve(n, r) for r in rows_list]; tg = (time.time() - t0) / 8
    conf = np.median([cdcl_conflicts(xor_cnf(r))[0] for r in rows_list])
    say(f"  n={n:3d}: by mirror (parity algebra) {tg*1000:6.1f} ms   by path (search with learning) {int(conf)} conflicts")
say("  The same problem is easy when its cancellation is used, and hard when walked lamp by lamp.")

# ---------------- F. Grover ----------------
say("\nF. 'ALL AT ONCE': QUANTUM SEARCH (two mirrors make a turn)")
Ns, its = [], []
for q in range(4, 19, 2):
    N = 2**q; target = random.randrange(N)
    psi = np.full(N, 1 / math.sqrt(N))
    best_p, best_i = 0, 0
    for i in range(1, int(2 * math.sqrt(N)) + 2):
        psi[target] *= -1                 # mirror 1: mark the target
        psi = 2 * psi.mean() - psi        # mirror 2: reflect about the average
        p = psi[target] ** 2
        if p > best_p: best_p, best_i = p, i
        elif p < best_p: break            # first peak reached
    Ns.append(N); its.append(best_i)
    say(f"  N = {N:6d} lamps: quantum finds it in {best_i:4d} steps (success {best_p:.4f});"
        f" one-path search needs about {N//2} on average")
say(f"  Quantum steps grow as N^{fit_power(Ns, its):.3f}: exactly the square root. 'All at once' meets the search halfway.")

open("single_path_results.txt", "w").write("\n".join(out))
print("\nSaved: single_path_results.txt")
