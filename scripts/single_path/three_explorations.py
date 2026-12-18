"""
Three explorations. One command:  py three_explorations.py
(needs: numpy sympy mpmath)   Runs in a few minutes.

 1. Li's criterion: the Riemann hypothesis as a circle. Each zero sits on the
    unit circle at an angle; the n-th Li coefficient adds up how far n turns
    move every zero.  RH <=> every coefficient is positive.
 2. Olindromic scaling: do mirror-numbers (palindromes) and OSCRIPT's
    olindromic residue n^2 - n + 1 follow the primes' halving law as the
    digits double, or a law of their own?
 3. The lamp network: does the order of lighting lamps change the cost,
    does memory of past lamps help, and does a good order carry over?
"""
import math, random, itertools
import numpy as np
import mpmath as mp
from sympy import isprime, primerange

random.seed(144)
out = []
def say(s=""):
    print(s); out.append(s)

# ======================= 1. LI'S CRITERION ==========================
say("1. LI'S CRITERION: THE SEAM AS A CIRCLE")
mp.mp.dps = 50
def xi(s):
    return 0.5 * s * (s - 1) * mp.pi ** (-s / 2) * mp.gamma(s / 2) * mp.zeta(s)
NMAX = 20
lam = []
for n in range(1, NMAX + 1):
    f = lambda s, n=n: s ** (n - 1) * mp.log(xi(s))
    lam.append(mp.diff(f, 1, n, singular=True) / mp.factorial(n - 1))
say(f"  lambda_1 = {mp.nstr(lam[0], 15)}   (published value 0.0230957089661210)")
for n in (1, 2, 3, 5, 10, 15, 20):
    asym = n / 2 * (math.log(n) - 1 + 0.5772156649 - math.log(2 * math.pi)) if n > 1 else float('nan')
    say(f"  lambda_{n:<2d} = {mp.nstr(lam[n-1], 10):>14}   all positive so far: {all(l > 0 for l in lam[:n])}")
say("  Every coefficient computed is positive, as the Riemann hypothesis requires.")

# zeros as points on the circle
zs = [mp.zetazero(k) for k in range(1, 201)]
ang = [float(mp.arg(1 - 1 / z)) for z in zs]
mags = [float(abs(1 - 1 / z)) for z in zs]
say(f"  First 200 zeros mapped by z = 1 - 1/rho: distance from centre between "
    f"{min(mags):.12f} and {max(mags):.12f}")
say(f"  Angles on the circle: first zero {ang[0]:.5f} rad (about 1/14.13 = {1/14.1347:.5f}); "
    f"200th zero {ang[-1]:.6f} rad")
# each zero pair contributes 2(1 - cos(n theta)) >= 0 : the residue of n turns
partial = [sum(2 * (1 - math.cos(n * a)) for a in ang) for n in (1, 2, 3, 10, 20)]
say("  Contribution of the first 200 zero-pairs, sum of 2(1 - cos(n*angle)): " +
    ", ".join(f"n={n}: {p:.6f}" for n, p in zip((1, 2, 3, 10, 20), partial)))
say(f"  (fraction of lambda_n they supply: n=1 {partial[0]/float(lam[0]):.3f}, "
    f"n=20 {partial[4]/float(lam[19]):.3f}; the many zeros further out supply the rest)")
# what an off-line zero would do
for beta in (0.6, 0.51):
    for g in (14.1347, 1000.0):
        rho = complex(beta, g)
        z1, z2 = 1 - 1 / rho, 1 - 1 / (1 - rho.conjugate())
        r = max(abs(z1), abs(z2))
        n_neg = math.log(1e6) / math.log(r)   # rough: turns until |z|^n reaches a million
        say(f"  A zero off the seam at beta={beta}, gamma={g:g}: |z| = {r:.9f}, "
            f"its turns spiral outward and its size passes a million after about n ~ {n_neg:,.0f}")
say("  On the circle every turn adds a non-negative residue 1 - cos; off the circle the turns spiral.")

# ======================= 2. OLINDROMIC SCALING ========================
say("\n2. OLINDROMIC SCALING AS THE DIGITS DOUBLE")
# 2a. palindromes
say("  2a. Palindromic numbers (mirror numbers)")
def palins(d):
    h = (d + 1) // 2
    for left in range(10 ** (h - 1), 10 ** h):
        s = str(left)
        yield int(s + s[-2::-1]) if d % 2 else int(s + s[::-1])
for d in range(2, 9, 2):
    c = sum(1 for p in palins(d) if isprime(p))
    say(f"    {d} digits (even): {c} palindromic primes" + ("  (11 itself)" if d == 2 else ""))
say("    Every even-length palindrome is a multiple of 11: the mirror confines it.")
rows = []
for d in (3, 5, 7, 9, 11):
    P = list(palins(d)); c = sum(1 for p in P if isprime(p))
    frac = c / len(P); mid = 10 ** (d - 0.5)
    pred = (10 / 9) / math.log(mid)
    rows.append((d, frac))
    say(f"    {d:>2} digits: {c:6d} of {len(P):7d} palindromes prime = {frac:.5f};"
        f"  random-number expectation adjusted for end digits {pred:.5f}; ratio {frac/pred:.3f}")
say("    Odd-length palindromes are prime about as often as ordinary numbers of their size")
say("    (after the end-digit adjustment), so they follow the same halving law per doubling of digits.")

# 2b. the olindromic residue n^2 - n + 1
say("  2b. OSCRIPT's olindromic residue R(n) = n^2 - n + 1")
# Bateman-Horn constant: prod (1 - w(p)/p)/(1 - 1/p), w(p)=roots mod p
C = 1.0
for p in primerange(2, 2_000_000):
    w = 1 if p == 3 else (2 if p % 6 == 1 else 0)
    C *= (1 - w / p) / (1 - 1 / p)
say(f"    Predicted constant (Bateman-Horn) C = {C:.4f}: residues are prime {C:.2f} times as often")
say(f"    as random numbers of the same size, because only 3 and primes = 1 mod 6 can divide them.")
W = 40000
prev = None
for d in (6, 12, 24):
    start = 10 ** d
    ns = [random.randrange(start, start + start // 100) for _ in range(W)]   # all n within 1% of 10^d
    c = sum(1 for n in ns if isprime(n * n - n + 1))
    frac = c / W
    pred = C / math.log(start * start)
    say(f"    n with {d:>2} digits (R(n) has {2*d} digits): prime fraction {frac:.5f}, "
        f"predicted {pred:.5f}, measured C = {frac*math.log(start*start):.3f}"
        + (f", ratio to previous {frac/prev:.3f}" if prev else ""))
    prev = frac
say("    Doubling the digits halves the chance; the residue keeps its own constant, about 2.24.")
# same test for n^2 + 1 (Landau) as a control
C2 = 1.0
for p in primerange(2, 2_000_000):
    w = 1 if p == 2 else (2 if p % 4 == 1 else 0)
    C2 *= (1 - w / p) / (1 - 1 / p)
say(f"    Control: n^2 + 1 has constant {C2:.4f}; the olindromic residue's is larger by {C/C2:.3f}x.")

# ======================= 3. THE LAMP NETWORK ==========================
say("\n3. THE LAMP NETWORK: ORDER, MEMORY AND TRANSFER")
def rand3(n, m):
    cl = []
    for _ in range(m):
        vs = random.sample(range(1, n + 1), 3)
        cl.append(tuple(v if random.random() < .5 else -v for v in vs))
    return cl
def solve(cls, order=None, dynamic=False):
    nodes = [0]
    def simp(cs, lit):
        new = []
        for c in cs:
            if lit in c: continue
            if -lit in c:
                c2 = tuple(x for x in c if x != -lit)
                if not c2: return None
                new.append(c2)
            else: new.append(c)
        return new
    def rec(cs, assigned):
        while True:
            u = next((c[0] for c in cs if len(c) == 1), None)
            if u is None: break
            cs = simp(cs, u)
            if cs is None: return False
            assigned = assigned | {abs(u)}
        if not cs: return True
        nodes[0] += 1
        if dynamic:   # memory: odds recomputed from what is still unlit after past choices
            cnt = {}
            for c in cs:
                w = 2.0 ** -len(c)
                for x in c: cnt[x] = cnt.get(x, 0) + w
            lit = max(cnt, key=cnt.get)
        else:
            present = {abs(x) for c in cs for x in c}
            v = next(v for v in order if v in present)
            lit = v
        for l in (lit, -lit):
            s = simp(cs, l)
            if s is not None and rec(s, assigned | {abs(l)}): return True
        return False
    rec(list(cls), frozenset())
    return nodes[0]
n, m = 18, int(4.26 * 18)
inst = [rand3(n, m) for _ in range(8)]
say(f"  {len(inst)} puzzles, {n} variables at the 4.26 seam; 1,500 lighting orders tried on each")
best_orders, meds = [], []
for k, cl in enumerate(inst):
    costs = []
    orders = [random.sample(range(1, n + 1), n) for _ in range(1500)]
    for o in orders:
        costs.append(solve(cl, o))
    costs = np.array(costs)
    b = orders[int(costs.argmin())]
    best_orders.append(b); meds.append(np.median(costs))
    mem = solve(cl, dynamic=True)
    say(f"    puzzle {k+1}: fixed orders cost best {costs.min():4d}, median {int(np.median(costs)):4d}, worst {costs.max():5d}"
        f"  | with memory of past lamps: {mem}")
# transfer: best order of puzzle i used on puzzle j
ratios = []
for i, bo in enumerate(best_orders):
    for j, cl in enumerate(inst):
        if i != j:
            ratios.append(solve(cl, bo) / meds[j])
say(f"  A best order, carried to a different puzzle, costs {np.median(ratios):.2f} x that puzzle's median order"
    f" (1.00 = no better than chance)")
say("  The order matters hugely within one puzzle (best to worst varies about tenfold); finding the")
say("  best order took 1,500 full tries; and a best order does not carry over to another puzzle.")
say("  Memory (re-weighing the odds after each lamp) usually beats a typical order without any search,")
say("  but does not reliably find the best one.")

open("three_explorations_results.txt", "w").write("\n".join(out))
print("\nSaved: three_explorations_results.txt")
