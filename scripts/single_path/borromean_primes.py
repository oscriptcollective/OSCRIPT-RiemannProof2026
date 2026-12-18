"""
Borromean primes: three primes that are pairwise unlinked but linked as three.
One command:  py borromean_primes.py   (needs: sympy)

In arithmetic topology primes behave like knots in a 3-sphere. For primes
p = 1 mod 4, the Legendre symbol (p/q) plays the role of the linking number of
two knots (mod 2), and the Redei symbol [p1,p2,p3] plays the role of the
triple linking number (Milnor's mu(123)): it can be -1 even when every pair is
unlinked, exactly like the Borromean rings.

Self-checks: the symbol must give -1 for the published triple (13, 61, 937) and
must be the same in every order of the three primes.

OSCRIPT questions: how common are Borromean triples, and do they favour any
position on the 144-clock (including 6k+1 vs 6k+5)?
"""
import math, itertools, random
from collections import Counter
from sympy import primerange, legendre_symbol, sqrt_mod
from sympy.ntheory import factorint

out = []
def say(s=""):
    print(s); out.append(s)

def find_solution(p1, p2, bound=4000):
    """primitive x^2 = p1 y^2 + p2 z^2 with y even, z odd (x odd), x,y,z > 0"""
    for z in range(1, bound, 2):
        pz = p2 * z * z
        for y in range(2, bound, 2):
            v = p1 * y * y + pz
            x = math.isqrt(v)
            if x * x == v and math.gcd(math.gcd(x, y), z) == 1:
                return x, y, z
    return None

def redei(p1, p2, p3):
    """Redei symbol for primes = 1 mod 4 with all pairwise Legendre symbols = 1.
    alpha = x + y*sqrt(p1), normalised so that x - y = 1 (mod 4);
    [p1,p2,p3] = Legendre symbol of alpha modulo a prime of Q(sqrt p1) above p3."""
    sol = find_solution(p1, p2)
    if sol is None: return None
    x, y, z = sol
    if (x - y) % 4 != 1: x = -x          # normalisation
    s = sqrt_mod(p1, p3)                 # sqrt(p1) mod p3 (p1 is a square mod p3)
    a = (x + y * s) % p3
    if a == 0: return None
    return legendre_symbol(a, p3)

# ---------- self-checks ----------
say("SELF-CHECKS")
r = redei(13, 61, 937)
say(f"  [13, 61, 937] = {r}   (published: -1, the 'mod 2 Borromean primes')")
P = [p for p in primerange(5, 400) if p % 4 == 1]
triples = []
for a, b, c in itertools.combinations(P, 3):
    if legendre_symbol(a, b) == 1 and legendre_symbol(a, c) == 1 and legendre_symbol(b, c) == 1:
        triples.append((a, b, c))
random.seed(144)
checks = random.sample(triples, min(60, len(triples)))
agree = 0; tested = 0
for t in checks:
    vals = {redei(*perm) for perm in itertools.permutations(t)}
    vals.discard(None)
    if vals:
        tested += 1; agree += (len(vals) == 1)
say(f"  symmetric in all 6 orders for {agree} of {tested} triples tested")

# ---------- census ----------
say("\nCENSUS: primes = 1 mod 4 below 400, triples that are pairwise unlinked")
res = {}
for t in triples:
    v = redei(*t)
    if v is not None: res[t] = v
bor = [t for t, v in res.items() if v == -1]
say(f"  pairwise-unlinked triples: {len(res)};  Borromean (linked as three): {len(bor)}  ({100*len(bor)/len(res):.1f}%)")
say(f"  smallest Borromean triples: {sorted(bor, key=lambda t: t[2])[:6]}")

# ---------- OSCRIPT tests ----------
say("\nOSCRIPT TESTS")
def lane(p): return '6k+1' if p % 6 == 1 else '6k+5'
for name, key in [("lanes mod 6 (count of 6k+1 primes in the triple)", lambda t: sum(p % 6 == 1 for p in t)),
                  ("sum of the three primes mod 3", lambda t: sum(t) % 3)]:
    allc = Counter(key(t) for t in res); bc = Counter(key(t) for t in bor)
    say(f"  {name}:")
    for k in sorted(allc):
        say(f"    {k}: {bc[k]:4d} Borromean of {allc[k]:5d}  = {100*bc[k]/allc[k]:5.1f}%")
# clock positions
pos_all = Counter(p % 144 for t in res for p in t)
pos_bor = Counter(p % 144 for t in bor for p in t)
rate = len(bor) / len(res)
dev = sorted(((pos_bor[k] / pos_all[k] - rate) for k in pos_all if pos_all[k] >= 30), key=abs)
say(f"  144-clock: Borromean share by clock position ranges {min(pos_bor[k]/pos_all[k] for k in pos_all if pos_all[k]>=30)*100:.1f}%"
    f" to {max(pos_bor[k]/pos_all[k] for k in pos_all if pos_all[k]>=30)*100:.1f}% (overall {rate*100:.1f}%)")
# chi-square style check by shuffling labels
obs = sum((pos_bor[k] - pos_all[k] * rate) ** 2 / (pos_all[k] * rate) for k in pos_all)
keys = list(res); vals = [res[t] for t in keys]
exceed = 0
for _ in range(500):
    random.shuffle(vals)
    pb = Counter(p % 144 for t, v in zip(keys, vals) if v == -1 for p in t)
    s = sum((pb[k] - pos_all[k] * rate) ** 2 / (pos_all[k] * rate) for k in pos_all)
    exceed += s >= obs
say(f"  Is the clock pattern more uneven than chance? shuffle test p = {exceed/500:.2f}")
say("  (p well above 0.05 means the Borromean triples are spread over the clock as chance would spread them)")

open("borromean_primes_results.txt", "w").write("\n".join(out))
print("\nSaved: borromean_primes_results.txt")
