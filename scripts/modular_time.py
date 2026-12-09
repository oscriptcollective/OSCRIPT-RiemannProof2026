"""
modular_time.py  -  time from a mirror, in the smallest example.   py modular_time.py

A PRO/CON state rho = diag(p, 1-p), purified into two copies. Tomita-Takesaki: the mirror S (A|Psi> -> A^dag|Psi>)
factors as S = J Delta^(1/2). Delta = rho (x) rho^-1 generates the state's own flow ("modular time").
Prints, for several imbalances, Delta's eigenvalues and the rate of modular time, and checks the KMS condition.
"""
import numpy as np, scipy.linalg as la
sx=np.array([[0,1],[1,0]],complex)
print("imbalance   Delta eigenvalues                 rate log(p/(1-p))   how far sigma_x moves in unit time")
for p,label in [(0.5,"50:50"),(0.51,"51:49"),(0.6,"60:40"),(0.9,"90:10")]:
    rho=np.diag([p,1-p]).astype(complex)
    Delta=np.kron(rho,la.inv(rho))
    U=la.expm(1j*la.logm(rho)); moved=np.linalg.norm(U@sx@U.conj().T-sx)
    print(f"{label:9s}   {np.round(np.sort(np.diag(Delta).real),6)}   {abs(np.log(p/(1-p))):.4f}              {moved:.4f}")
# check S = J Delta^(1/2) directly on the purification, J = swap of the two copies + complex conjugation
p=0.51; rho=np.diag([p,1-p]).astype(complex); psi=np.array([np.sqrt(p),0,0,np.sqrt(1-p)],complex)
SW=np.zeros((4,4)); [SW.__setitem__((b*2+a,a*2+b),1) for a in range(2) for b in range(2)]
Delta=np.kron(la.inv(rho),rho)          # ordering: copy 1 (x) copy 2, operators act on copy 2
A=np.array([[0.3,1+0.2j],[0.5,-0.7]]); A2=np.kron(np.eye(2),A)
print("\nmirror = (swap copies, conjugate) x Delta^(1/2):", np.allclose(SW@np.conj(la.sqrtm(Delta)@(A2@psi)), np.kron(np.eye(2),A.conj().T)@psi))
B=np.array([[1,-0.4j],[0.9,0.2]]); sig=lambda t,X: la.expm(1j*t*la.logm(rho))@X@la.expm(-1j*t*la.logm(rho))
print("KMS condition at 51:49  <A sigma_(-i)(B)> = <B A>:", np.isclose(np.trace(rho@A@sig(-1j,B)), np.trace(rho@B@A)))
