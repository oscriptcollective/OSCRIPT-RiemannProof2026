"""Braids to the clock's group (one command, no arguments).

The three-strand braid group B3 maps onto SL(2,Z):  s1 -> [[1,1],[0,1]],  s2 -> [[1,0],[-1,1]].
Reducing mod 3 gives SL(2,3), the binary tetrahedral group 2T (order 24), the clock's spinor factor.
Each braid also permutes its three strands, giving S3. Together: a map B3 -> 2T x S3.

PREDICTIONS (H = worked out by hand before running; O = open before running):
  Q1 (H) The map onto 2T is onto (24 elements); the full twist (s1 s2)^3 goes to -1, two full
         twists to +1: three twisting strands behave as a spinor.
  Q2 (H) The ribbon model's fermion braid s1 s2^-1 lands on a quaternion unit (order 4, square -1),
         inside the quaternion group Q8 of 2T.
  Q3 (O) Handedness: the mirror braid s1^-1 s2 (the antiparticle / opposite handedness) lands on a
         DIFFERENT element of 2T, but in the same conjugacy class. That would mean handedness exists
         for open braids and disappears when the braid is closed, as T3 found.
  Q4 (O) The combined map B3 -> 2T x S3 reaches all 144 elements: the clock's group is exactly what
         three strands look like, counted mod 3 together with how they are permuted.
"""
import sys as _sys, os as _os
class _Tee:
    def __init__(self, path):
        self.f = open(path, "w"); self.o = _sys.stdout
    def write(self, s):
        self.o.write(s); self.f.write(s)
    def flush(self):
        self.o.flush(); self.f.flush()
_sys.stdout = _Tee(_os.path.splitext(_os.path.abspath(__file__))[0] + "_results.txt")

from itertools import permutations

def mul(X, Y, m=3):
    return tuple(tuple(sum(X[i][k] * Y[k][j] for k in range(2)) % m for j in range(2)) for i in range(2))

I = ((1, 0), (0, 1)); NEG = ((2, 0), (0, 2))
A = ((1, 1), (0, 1)); Ai = ((1, 2), (0, 1))
B = ((1, 0), (2, 1)); Bi = ((1, 0), (1, 1))
GEN = {1: A, -1: Ai, 2: B, -2: Bi}

def img(word):
    M = I
    for g in word:
        M = mul(M, GEN[g])
    return M

def perm(word):
    p = [0, 1, 2]
    for g in word:
        i = abs(g) - 1
        p[i], p[i + 1] = p[i + 1], p[i]
    return tuple(p)

def order(M):
    k, X = 1, M
    while X != I:
        X = mul(X, M); k += 1
    return k

# closure of the image in SL(2,3)
G = {I}; frontier = [I]
while frontier:
    nxt = []
    for X in frontier:
        for g in (A, B):
            Y = mul(X, g)
            if Y not in G:
                G.add(Y); nxt.append(Y)
    frontier = nxt
inv = lambda M: next(Y for Y in G if mul(M, Y) == I)
conj_class = lambda M: {mul(mul(g, M), inv(g)) for g in G}

print(f"braid relation s1 s2 s1 = s2 s1 s2 holds: {img([1,2,1]) == img([2,1,2])}")
full = img([1, 2] * 3)
print(f"Q1: image size {len(G)} (2T has 24); full twist -> {'-1' if full == NEG else full}; "
      f"two full twists -> {'+1' if img([1,2]*6) == I else 'not 1'}  "
      f"-> {'PASS' if len(G) == 24 and full == NEG and img([1,2]*6) == I else 'FAIL'}")

Q8 = {M for M in G if order(M) in (1, 2, 4)}
f, fm = img([1, -2]), img([-1, 2])
print(f"\n2T has {len(Q8)} elements of order 1, 2 or 4 (the quaternion group Q8 = {{+-1, +-i, +-j, +-k}})")
print(f"Q2: fermion braid s1 s2^-1 -> order {order(f)}, square = -1: {mul(f, f) == NEG}, in Q8: {f in Q8}  "
      f"-> {'PASS' if order(f) == 4 and mul(f, f) == NEG else 'FAIL'}")
print(f"Q3: mirror braid s1^-1 s2 -> order {order(fm)}; different element: {fm != f}; "
      f"the inverse (simply reversed): {fm == inv(f)}; same conjugacy class: {fm in conj_class(f)}")
print(f"    -> {'PASS' if fm != f and fm in conj_class(f) else 'FAIL'}")

print("\nThe Borromean family (s1 s2^-1)^k in 2T:")
names = {I: "+1", NEG: "-1"}
for k in range(1, 7):
    M = img([1, -2] * k)
    print(f"   k={k}: {names.get(M, 'quaternion unit' if order(M) == 4 else f'order {order(M)}')}"
          f"{'  (Borromean rings)' if k == 3 else ''}{'  (figure-eight knot)' if k == 2 else ''}")

# Q4: combined image in 2T x S3
H = {(I, (0, 1, 2))}; frontier = list(H)
gens = [(A, perm([1])), (B, perm([2]))]
def pmul(p, q):  # apply p then q
    return tuple(p[q[i]] for i in range(3))
while frontier:
    nxt = []
    for (X, p) in frontier:
        for (g, q) in gens:
            Y = (mul(X, g), pmul(p, q))
            if Y not in H:
                H.add(Y); nxt.append(Y)
    frontier = nxt
print(f"\nQ4: combined image in 2T x S3 has {len(H)} elements (the product has 144)  "
      f"-> {'PASS' if len(H) == 144 else 'FAIL'}")
print("    (Group theory, Goursat's lemma: 2T and S3 share no nontrivial quotient, so any image that")
print("     covers both factors must be the whole product. The count confirms it.)")
print("\nNote: 2T x S3 has 144 elements but is not the cyclic group Z/144 of clock positions;")
print("its largest element order is", max(order(X) * 1 for X in G), "in 2T and 3 in S3, so no single position-step generates it.")
