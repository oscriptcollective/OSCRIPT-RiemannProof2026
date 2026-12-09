"""
which_su2.py  -  the fork: two SU(2)s in the quaternions; spin sign = left x right; the Standard Model scan; Pati-Salam; the 24-cell.   py which_su2.py
"""
import numpy as np, itertools
from fractions import Fraction as F
print("=== 1. Standard Model: is the spin sign (-1)^F one of the gauge symmetries? ===")
# g = omega^a (colour centre) x (-1)^b (weak centre) x exp(2 pi i theta Y/2). Need: -1 on every fermion, +1 on the Higgs.
fields=[("Q_L",1,1,F(1,6),"f"),("u_R",1,0,F(2,3),"f"),("d_R",1,0,F(-1,3),"f"),("L_L",0,1,F(-1,2),"f"),("e_R",0,0,F(-1),"f"),("Higgs",0,1,F(1,2),"b")]
best=None
for a in range(3):
    for b in range(2):
        for th in np.linspace(0,6,60001):
            err=0
            for n,t,d,y,kind in fields:
                ph=np.exp(2j*np.pi*(a*t/3+b*d/2+th*float(y)))
                err+=abs(ph-(-1 if kind=="f" else 1))
            if best is None or err<best[0]: best=(err,a,b,th)
print(f"  best attempt over all centre elements and hypercharge phases: total mismatch {best[0]:.3f} (0 would mean yes)")
print("  -> the spin sign is NOT a Standard Model gauge symmetry: spin and the gauge group's centres are independent there")
print("\n=== 2. Quaternions carry two commuting SU(2)s: left and right multiplication ===")
def qm(a,b):
    w1,x1,y1,z1=a; w2,x2,y2,z2=b
    return np.array([w1*w2-x1*x2-y1*y2-z1*z2, w1*x2+x1*w2+y1*z2-z1*y2, w1*y2-x1*z2+y1*w2+z1*x2, w1*z2+x1*y2-y1*x2+z1*w2])
conj=lambda q: q*np.array([1,-1,-1,-1])
act=lambda a,b,x: qm(qm(a,x),conj(b))           # x -> a x b-bar   (SU(2)_L x SU(2)_R acting on H = R^4)
rng=np.random.default_rng(0); X=rng.normal(size=4); I=np.array([0,1.,0,0]); J=np.array([0,0,1.,0])
one=np.array([1.,0,0,0]); m1=-one
print("  left and right actions commute:", np.allclose(act(I,one,act(one,J,X)), act(one,J,act(I,one,X))))
print("  (-1, 1) on a quaternion:", np.allclose(act(m1,one,X),-X), "-> -1    (1,-1):", np.allclose(act(one,m1,X),-X), "-> -1    (-1,-1):", np.allclose(act(m1,m1,X),X), "-> +1")
v=np.array([0,0.3,-1.2,0.7])   # an imaginary quaternion = a vector in 3D space
th=1.1; a=np.array([np.cos(th/2),np.sin(th/2),0,0])
print("  diagonal (a, a) keeps vectors imaginary and preserves length -> 3D rotations:", abs(act(a,a,v)[0])<1e-12, np.isclose(np.linalg.norm(act(a,a,v)),np.linalg.norm(v)))
print("  a 360-degree rotation is the diagonal path from (1,1) to (-1,-1):")
a360=np.array([np.cos(np.pi),np.sin(np.pi),0,0])
print("     on a left spinor (feels a only): ", np.round(a360,6), "-> -1")
print("     on a right spinor (feels a only on the right): -1;  on a vector: (-1)v(-1) =", np.allclose(act(a360,a360,v),v), "-> +1")
print("  => the spin sign = (left -1) x (right -1)")
print("\n=== 3. Left-right symmetric matter (Pati-Salam: SU(4) x SU(2)_L x SU(2)_R) ===")
reps=[("fermions (4,2,1): left quarks+leptons",1,0,"f"),("fermions (4bar,1,2): right quarks+leptons incl. nu_R",0,1,"f"),
      ("Higgs bidoublet (1,2,2)",1,1,"b"),("gauge bosons (adjoints)",0,0,"b")]
for n,dL,dR,kind in reps:
    zLzR=(-1)**(dL+dR); zL=(-1)**dL
    print(f"  {n:52s} left centre {zL:+d} | left x right {zLzR:+d} | spin sign {(-1 if kind=='f' else 1):+d}  match: {zLzR==(-1 if kind=='f' else 1)}")
print("  -> with both sides present, spin sign = (left centre) x (right centre) on every field; the weak force alone is the left factor")

print("\n=== 4. The Hurwitz lattice (the triad's 2T) carries both sides at once ===")
U=[np.array(u,float) for u in itertools.product([0,1,-1],repeat=4) if sum(x*x for x in u)==1]+[np.array(u)/2 for u in itertools.product([1,-1],repeat=4)]
key=lambda q: tuple(np.round(q,6)+0.0)
S=set(key(u) for u in U)
maps=set()
for a in U:
    for b in U:
        img=tuple(key(act(a,b,u)) for u in U)
        assert all(x in S for x in img)
        maps.add(img)
print(f"  left 2T x right 2T acting x -> a x b-bar: {len(U)*len(U)} pairs, all preserve the 24 units (the 24-cell), giving {len(maps)} distinct symmetries")
print("  = 576/2: the only pair acting trivially besides (1,1) is (-1,-1), the spin sign")
