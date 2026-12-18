"""
z6.py  -  the Standard Model Z6; the chirality gate as Q+T3 denominators; the O-bit tilt rule as colour triality.   py z6.py
"""
from fractions import Fraction as F
from math import lcm
# Standard Model Weyl fields: (name, colour triality t, SU(2) doublet d, hypercharge Y/2, T3 values with charge labels)
fields=[("Q_L (uL,dL)",1,1,F(1,6),[("uL",F(1,2)),("dL",F(-1,2))]),
        ("u_R",1,0,F(2,3),[("uR",0)]),("d_R",1,0,F(-1,3),[("dR",0)]),
        ("L_L (nu,eL)",0,1,F(-1,2),[("nuL",F(1,2)),("eL",F(-1,2))]),
        ("e_R",0,0,F(-1),[("eR",0)]),("Higgs",0,1,F(1,2),[("H+",F(1,2)),("H0",F(-1,2))])]
print("1) The Z6 condition  Y/2 + t/3 + d/2 is an integer  (the Standard Model's gauge group is [SU3 x SU2 x U1]/Z6):")
for n,t,d,y,_ in fields:
    v=y+F(t,3)+F(d,2); print(f"   {n:13s} t={t} d={d} Y/2={str(y):5s} -> {v}  integer: {v.denominator==1}")
print("\n2) MATTER's chirality gate: denominator of Q+T3, against which centres the field feels")
for n,t,d,y,comps in fields[:5]:
    for c,t3 in comps:
        Q=t3+y; x=Q+t3
        feels=("colour AND weak" if t and d else "colour only" if t else "weak only" if d else "neither")
        print(f"   {c:4s} Q={str(Q):5s} Q+T3={str(x):5s} denominator {x.denominator}   feels: {feels:15s}  gripped (denominator 6): {x.denominator==6}")
print("   -> denominator 6 exactly when a field feels both centres; dR (Q+T3=-1/3) and eR (-1) are told apart by the fractional part")
print("\n3) POLARITIES' tilt rule: 9 O-bits, each s in {-1,+2}, charge (e/9)*sum s. With a PRO (s=+2) O-bits:")
for a in range(10):
    q=F(3*a-9,9)
    print(f"   a={a}: charge {str(q):5s}  a mod 3 = {a%3}", end="")
    tag={F(2,3):"u",F(-1,3):"d",F(-1):"e",F(0):"nu"}.get(q,"")
    print(f"   {tag}")
print("   SM relation Q = 2t/3 (mod 1): quarks (t=1) have Q = 2/3 mod 1, leptons (t=0) integer, antiquarks (t=2) 1/3 mod 1")
print("   tilt rule: Q mod 1 = a/3 mod 1, so the number of PRO O-bits mod 3 IS colour triality (t = 2a mod 3 ... check):",
      all(((F(3*a-9,9))-F(2*((2*a)%3),3)).denominator==1 for a in range(10)))
