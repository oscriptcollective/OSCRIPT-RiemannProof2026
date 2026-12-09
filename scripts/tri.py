import numpy as np, itertools, mpmath as mp
h=1.0
# Paper's square map (Eq.16 form): V -> -h/V, U -> V^2 U/h   (point map V->f(V), canonical lift U -> U/f'(V))
def lift(f,fp):
    return lambda U,V:(U/fp(V), f(V))
S =lift(lambda V:-h/V, lambda V:h/V**2)
# Triangular map: the modular group's order-3 element  V -> -h/(V+sqrt h)
c=np.sqrt(h)
T3=lift(lambda V:-h/(V+c), lambda V:h/(V+c)**2)
rng=np.random.default_rng(0)
pts=[(rng.normal(),rng.normal()) for _ in range(5)]
def it(m,p,k):
    for _ in range(k): p=m(*p)
    return p
print("orders: S^2 back?",all(np.allclose(it(S,p,2),p) for p in pts),
      "| T3^3 back?",all(np.allclose(it(T3,p,3),p) for p in pts))
# Jacobian (area preservation)
def jac(m,p,e=1e-6):
    U,V=p; a=np.array(m(U+e,V))-np.array(m(U-e,V)); b=np.array(m(U,V+e))-np.array(m(U,V-e))
    return np.linalg.det(np.column_stack([a,b])/(2*e))
print("Jacobian S:",round(jac(S,pts[0]),6)," T3:",round(jac(T3,pts[0]),6))
# Does it respect the black-hole Hamiltonian H = UV (energy level sets)?
for name,m in [("S",S),("T3",T3)]:
    r=[ (m(*p)[0]*m(*p)[1])/(p[0]*p[1]) for p in pts]
    print(f"{name}: H_after/H_before over 5 random points:",np.round(r,4))
# Exhaustive: elements of SL(2,Z), entries |.|<=6, of finite order >1 that carry dilations to dilations
# (i.e. g D g^-1 is diagonal for D=diag(k,1/k)) -- these are the only gluings compatible with the horizon
D=np.diag([2.0,0.5]); found={}
for a,b,c_,d in itertools.product(range(-6,7),repeat=4):
    if a*d-b*c_!=1: continue
    g=np.array([[a,b],[c_,d]],float)
    o=next((k for k in range(1,13) if np.allclose(np.linalg.matrix_power(g,k),np.eye(2))),None)
    if o is None or o==1: continue
    M=g@D@np.linalg.inv(g)
    diag=abs(M[0,1])<1e-9 and abs(M[1,0])<1e-9
    found.setdefault(o,[0,0]); found[o][0]+=1; found[o][1]+=diag
for o in sorted(found): print(f"finite-order elements of order {o}: {found[o][0]:3d} found, {found[o][1]:2d} compatible with the dilation (horizon) flow")
# Conductor = cell scale: completed odd L-functions differ only by (q/pi)^(s/2)
mp.mp.dps=20
def Lq(q,s):
    ch={3:[0,1,-1],4:[0,1,0,-1]}[q]
    return mp.power(q,-s)*mp.fsum(ch[a]*mp.zeta(s,mp.mpf(a)/q) for a in range(1,q))
for E in [5.0,17.3]:
    s=mp.mpc(.5,E)
    r4=Lq(4,s)/Lq(4,1-s); r3=Lq(3,s)/Lq(3,1-s)
    print(f"E={E}: [L3(s)/L3(1-s)] / [L4(s)/L4(1-s)] =",mp.nstr(r3/r4,10)," vs (4/3)^(iE) =",mp.nstr(mp.power(mp.mpf(4)/3,1j*E),10))
