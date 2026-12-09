"""
generation_test.py  -  does the triad's tetrahedron, with left and right 2T doublets, produce one Standard Model generation?
    py generation_test.py
Inputs (geometry only): 4 tetrahedron vertices; the threefold axis through one vertex splits them 1 + 3;
a left doublet (T3L = +-1/2) and a right doublet (T3R = +-1/2) from left and right multiplication of the quaternions;
one charge on the vertices that is invariant under the threefold axis and sums to zero over all four (balanced).
Then Q = T3L + T3R + charge/2, the only combination built from these pieces with each doublet entering at unit weight.
"""
from fractions import Fraction as F
import itertools, numpy as np
# --- 1. the vertex charge: invariant under the threefold (equal on the 3 cycled vertices), summing to zero
#        f = (y, x, x, x), y + 3x = 0 ; normalise the axis vertex to -1  ->  x = 1/3
x=F(1,3); y=-3*x
verts=[("axis vertex",y)]+[(f"cycled vertex {c}",x) for c in (1,2,3)]
print("1) vertex charge (balanced, threefold-symmetric):",[str(v[1]) for v in verts], " sum =",sum(v[1] for v in verts))
# --- 2. build 16 states
states=[]
for vname,bl in verts:
    for side in ("L","R"):
        for t3 in (F(1,2),F(-1,2)):
            T3L=t3 if side=="L" else F(0); T3R=t3 if side=="R" else F(0)
            Q=T3L+T3R+bl/2; Yh=T3R+bl/2           # hypercharge Y/2
            states.append((vname,side,t3,bl,Q,Yh))
names={ (True,"L",F(1,2)):"u_L",(True,"L",F(-1,2)):"d_L",(True,"R",F(1,2)):"u_R",(True,"R",F(-1,2)):"d_R",
        (False,"L",F(1,2)):"nu_L",(False,"L",F(-1,2)):"e_L",(False,"R",F(1,2)):"nu_R",(False,"R",F(-1,2)):"e_R"}
expected={"u_L":(F(2,3),F(1,6)),"d_L":(F(-1,3),F(1,6)),"u_R":(F(2,3),F(2,3)),"d_R":(F(-1,3),F(-1,3)),
          "nu_L":(F(0),F(-1,2)),"e_L":(F(-1),F(-1,2)),"nu_R":(F(0),F(0)),"e_R":(F(-1),F(-1))}
print("\n2) the 16 states: charge Q and hypercharge Y/2, against the Standard Model (+ right-handed neutrino)")
ok=True
for v,side,t3,bl,Q,Yh in states:
    nm=names[(v!="axis vertex",side,t3)]; eQ,eY=expected[nm]; good=(Q==eQ and Yh==eY); ok&=good
    print(f"   {v:16s} {side} T3={str(t3):5s}  Q={str(Q):5s} Y/2={str(Yh):5s}  -> {nm:5s} {'matches' if good else 'MISMATCH'}")
print("   all 16 match the Standard Model generation:",ok)
# --- 3. gauge anomalies of the resulting hypercharges (left-handed Weyl convention: right-handed fields enter with -Y)
Y=lambda s:(s[5] if s[1]=="L" else -s[5])
col=lambda s:s[0]!="axis vertex"
A_grav=sum(Y(s) for s in states); A_Y3=sum(Y(s)**3 for s in states)
A_SU2=sum(Y(s) for s in states if s[1]=="L")
A_SU3=sum(Y(s) for s in states if col(s))
print(f"\n3) anomaly sums (all must vanish): gravity-U(1) {A_grav}, U(1)^3 {A_Y3}, SU(2)^2-U(1) {A_SU2}, SU(3)^2-U(1) {A_SU3}")
# --- 4. the Z6 condition emerges
print("\n4) Z6 condition Y/2 + t/3 + d/2 integer, with t = 1 on cycled vertices, d = 1 on left doublets:",
      all((s[5]+(F(1,3) if col(s) else 0)+(F(1,2) if s[1]=="L" else 0)).denominator==1 for s in states))
# --- 5. what if the charge were not balanced, or the split not 1+3?
print("\n5) controls")
for lab,vc in [("unbalanced: axis -1, others 0",[F(-1),0,0,0]),("unbalanced: axis -1, others 1",[F(-1),1,1,1]),("2+2 split, balanced",[F(-1),F(-1),F(1),F(1)])]:
    Qs=sorted(set(t3l+t3r+c/2 for c in vc for (t3l,t3r) in [(F(1,2),0),(F(-1,2),0),(0,F(1,2)),(0,F(-1,2))]))
    print(f"   {lab:32s} charges produced: {[str(q) for q in Qs]}")
