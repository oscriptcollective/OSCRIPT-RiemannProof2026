"""
horizon_pin.py  --  Which kind of fermion can live on the glued horizon (RP^2)?
One command:  py horizon_pin.py   (needs numpy)

Test: the CPT-glued black hole's horizon is RP^2. Topology decides which pin
structure (Pin+ or Pin-) a surface allows. Pin+ : reflections square to +1.
Pin- : reflections square to -1. Our horizon calculation found D4 for bosons
and Q8 for fermions. Prediction: RP^2 must forbid the type that would give
fermions D4 and allow only the type that gives Q8. If it came out the other
way, the triad result and the topology would contradict each other.
"""
import numpy as np, itertools
from math import comb

print("=== Part 1: Stiefel-Whitney classes and pin obstructions ===")
print("Pin+ exists iff w2 = 0 ; Pin- exists iff w2 + w1^2 = 0 (Kirby-Taylor)\n")
def rpn(n):
    # w(RP^n) = (1+a)^(n+1), a^(n+1)=0, coefficients mod 2
    w=[comb(n+1,k)%2 for k in range(n+1)]
    w1=w[1] if n>=1 else 0
    w2=w[2] if n>=2 else 0
    w1sq = w1 if n>=2 else 0            # w1^2 = a^2 if w1=a
    return w1,w2,(w2+w1sq)%2
for n in [1,2,3,4,5,6]:
    w1,w2,m=rpn(n)
    print(f"RP^{n}: w1={'a' if w1 else 0}  w2={'a^2' if w2 else 0}  "
          f"Pin+ {'YES' if w2==0 else 'no '}  Pin- {'YES' if m==0 else 'no '}")
print("\nSurfaces (Wu: w2 = w1^2 always, and w2 = Euler char mod 2):")
for name,chi in [("sphere S^2",2),("torus",2-2),("RP^2 (horizon)",1),("Klein bottle",0),("RP^2 # RP^2 # RP^2",-1)]:
    w2=chi%2
    print(f"  {name:22s} chi={chi:3d}  Pin+ {'YES' if w2==0 else 'no '}  Pin- YES")
print("-> RP^2 is the simplest surface that FORBIDS Pin+. Only Pin- survives.\n")

print("=== Part 2: what each pin type does to a pair of perpendicular reflections ===")
# Build 2D Clifford algebras as 2x2 matrices.
I2=np.eye(2)
# Pin+(2): e1^2=e2^2=+1  (real 2x2)
Pp=[np.array([[1,0],[0,-1]],complex), np.array([[0,1],[1,0]],complex)]
# Pin-(2): e1^2=e2^2=-1  (quaternions i, j as 2x2 complex)
Pm=[np.array([[1j,0],[0,-1j]]), np.array([[0,1],[-1,0]],complex)]
def gen_group(gens):
    G=[np.eye(2,dtype=complex)]
    frontier=list(G)
    while frontier:
        new=[]
        for g in frontier:
            for h in gens:
                x=g@h
                if not any(np.allclose(x,y) for y in G):
                    G.append(x); new.append(x)
        frontier=new
    return G
def order(g):
    x=g.copy()
    for k in range(1,50):
        if np.allclose(x,np.eye(2)): return k
        x=x@g
def describe(G):
    orders=sorted(order(g) for g in G)
    n2=orders.count(2)
    name={(8,5):"D4 (dihedral, square's symmetries)",(8,1):"Q8 (quaternion group)"}.get((len(G),n2),"?")
    return len(G),orders,name
for lab,g in [("Pin+ (reflection^2=+1)",Pp),("Pin- (reflection^2=-1)",Pm)]:
    sq=[np.allclose(e@e,I2) for e in g]
    n,o,name=describe(gen_group(g))
    print(f"{lab}: e1^2={'+1' if sq[0] else '-1'}, e2^2={'+1' if sq[1] else '-1'};"
          f" group of order {n}, element orders {o} -> {name}")
# product e1 e2 = rotation by 90 deg in the cover: check its 4th power
for lab,g in [("Pin+",Pp),("Pin-",Pm)]:
    r=g[0]@g[1]
    print(f"  {lab}: quarter turn r=e1e2, r^2 = {'-1' if np.allclose(r@r,-I2) else '+1'}, r^4 = +1"
          f" -> r has order {order(r)}")
print("\nPin-(2) generators i, j satisfy the quaternion rules: the algebra of Pin- in 2D is the quaternions.")
i,j=Pm; k=i@j
print("  i^2=j^2=k^2=ijk=-1 :", all(np.allclose(x,-I2) for x in [i@i,j@j,k@k,i@j@k]))

print("\n=== Part 3: compare with the horizon calculation (horizon_q8.py) ===")
print("Horizon result: bosons see D4, fermions on the odd sheet see Q8.")
print("Topology result: RP^2 allows only Pin-, whose reflections generate Q8.")
print("Bosons don't need a pin structure; their reflections live in O(2), giving D4.")
ok = rpn(2)[1]!=0 and rpn(2)[2]==0 and describe(gen_group(Pm))[2].startswith("Q8")
print(f"\nVERDICT: topology and the triad calculation agree -> {ok}")
print("Control: on a Klein bottle (chi=0) both Pin+ and Pin- are allowed, so D4 fermions")
print("would be possible there. The agreement is specific to the odd-Euler gluing RP^2.")
