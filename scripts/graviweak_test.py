"""
graviweak_test.py  --  Can gravity be one side of the quaternion and the weak force the other?
One command:  py graviweak_test.py   (needs numpy)

Graviweak idea (Nesti-Percacci 2007; Alexander-Marciano-Smolin 2012): spacetime's
rotations split into two chiral SU(2) halves (self-dual 'sd', anti-self-dual 'asd').
Left-handed fermions feel only sd, right-handed only asd. Put the weak force on
one side of a quaternion and gravity's half on the other:  x -> a x conj(b).

Part 1: a left-handed weak doublet of 2-component spinors has 2x2 = 4 components
        = one quaternion. Check that weak (left) and sd-gravity (right) act on it
        as the two commuting sides, and that the element (-1,-1) acts trivially.
Part 2: Consistency rule. If gravity's 2pi rotation is to be the same thing as
        the weak centres (spin sign = left sign x right sign), every field must
        sit where (-1)_wL (-1)_wR (-1)_sd (-1)_asd = +1. Test it on:
          A) the generation built from the tetrahedron (Left, Right and the Seam)
          B) the minimal Standard Model (right-handed singlets, no nu_R, one Higgs doublet)
        plus all force carriers and the graviton.
"""
import numpy as np, itertools
rng=np.random.default_rng(1)
def qm(a,b):
    a0,a1,a2,a3=a; b0,b1,b2,b3=b
    return np.array([a0*b0-a1*b1-a2*b2-a3*b3, a0*b1+a1*b0+a2*b3-a3*b2,
                     a0*b2-a1*b3+a2*b0+a3*b1, a0*b3+a1*b2-a2*b1+a3*b0])
conj=lambda q: q*np.array([1,-1,-1,-1])
unit=lambda: (lambda v: v/np.linalg.norm(v))(rng.normal(size=4))
act=lambda a,b,x: qm(qm(a,x),conj(b))   # weak on the left, gravity on the right

print("=== Part 1: one left-handed doublet = one quaternion ===")
ok_comm=ok_norm=True
for _ in range(200):
    a,a2,b,b2,x=unit(),unit(),unit(),unit(),rng.normal(size=4)
    # the two sides commute: weak then gravity == gravity then weak
    ok_comm &= np.allclose(act(a,np.array([1,0,0,0]),act(np.array([1,0,0,0]),b,x)),
                           act(np.array([1,0,0,0]),b,act(a,np.array([1,0,0,0]),x)))
    ok_norm &= np.isclose(np.linalg.norm(act(a,b,x)),np.linalg.norm(x))
m1=np.array([-1.,0,0,0]); x=rng.normal(size=4)
print("weak side and gravity side commute:", ok_comm)
print("together they are rotations of 4-space (length kept):", ok_norm)
print("weak centre alone flips the doublet:", np.allclose(act(m1,np.array([1,0,0,0]),x),-x))
print("gravity's 2pi turn alone flips it:  ", np.allclose(act(np.array([1,0,0,0]),m1,x),-x))
print("both together do nothing:           ", np.allclose(act(m1,m1,x),x))
print("-> on a left doublet, 'fermion sign' and 'weak sign' are the same switch.\n")

print("=== Part 2: does every field obey  (-1)_wL (-1)_wR (-1)_sd (-1)_asd = +1 ? ===")
# each field: (jL_weak, jR_weak, j_sd, j_asd) ; sign = (-1)^(2*sum)
def sign(j): return 1 if round(2*sum(j))%2==0 else -1
A = {  # tetrahedron generation (left-right symmetric), plus forces and graviton
 "Q_L  quark doublet (x3 colours)":(.5,0,.5,0), "L_L  lepton doublet":(.5,0,.5,0),
 "Q_R  quark doublet (x3 colours)":(0,.5,0,.5), "L_R  lepton doublet (e_R, nu_R)":(0,.5,0,.5),
 "Higgs bidoublet":(.5,.5,0,0),
 "W_L bosons":(1,0,.5,.5), "W_R bosons":(0,1,.5,.5), "gluon / photon / B":(0,0,.5,.5),
 "graviton (sd+asd parts)":(0,0,1,1)}
B = {  # minimal Standard Model
 "Q_L quark doublet":(.5,0,.5,0), "L_L lepton doublet":(.5,0,.5,0),
 "u_R singlet":(0,0,0,.5), "d_R singlet":(0,0,0,.5), "e_R singlet":(0,0,0,.5),
 "Higgs doublet":(.5,0,0,0),
 "W bosons":(1,0,.5,.5), "gluon / photon / B":(0,0,.5,.5), "graviton":(0,0,1,1)}
def run(name,D):
    print(name); allok=True
    for f,j in D.items():
        s=sign(j); allok&= s==1
        print(f"   {f:34s} {'+1  ok' if s==1 else '-1  FAILS'}")
    print(f"   -> all fields obey the rule: {allok}\n"); return allok
a=run("A) Tetrahedron generation (left-right, nu_R, bidoublet Higgs):",A)
b=run("B) Minimal Standard Model:",B)
print("VERDICT:")
print(f"  tetrahedron generation compatible with gravity-as-one-side: {a}")
print(f"  minimal Standard Model compatible:                          {b}")
print("  The rule picks out exactly the left-right content the tetrahedron produced:")
print("  right-handed fermions must come in doublets (so nu_R must exist), and the")
print("  Higgs must be a bidoublet. Then 'fermion' is not a separate label: it is the")
print("  product of the weak signs, and gravity's 2pi turn is the same switch.")
