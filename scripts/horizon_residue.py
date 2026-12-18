"""
horizon_residue.py  -  one field mode at a horizon: the mirror is modular theory, and the one-sided residue is thermal.   py horizon_residue.py
"""
# One field mode of frequency w at a horizon, in units where the horizon's boost (dilation) generates time.
# The global vacuum pairs each mode on the right with a partner on the left (across the mirror):
#   |0> = sum_n sqrt(p_n) |n>_L |n>_R ,  a two-mode squeezed state.
# Question: what is left over when only the right side can be seen?
import numpy as np, scipy.linalg as la, warnings
warnings.filterwarnings('ignore')
w=0.3
def build(kind,N=60):
    if kind=="boson": n=np.arange(N); p=np.exp(-2*np.pi*w*n); p/=p.sum()
    else:             n=np.arange(2);  p=np.exp(-2*np.pi*w*n); p/=p.sum()
    return n,p
for kind in ["boson","fermion"]:
    n,p=build(kind); d=len(p)
    psi=np.zeros(d*d); 
    for k in range(d): psi[k*d+k]=np.sqrt(p[k])       # |k>_L|k>_R paired across the mirror
    rho_R=np.diag(p)                                   # trace out the left side
    occ=float((n*p).sum())
    S=-float((p*np.log(p)).sum())
    pred = 1/(np.exp(2*np.pi*w)-1) if kind=="boson" else 1/(np.exp(2*np.pi*w)+1)
    print(f"\n{kind.upper()}: global state pure: {np.isclose(np.linalg.norm(psi),1)} | right side alone mixed, entropy {S:.4f} nats")
    print(f"  right-side occupation {occ:.6f} vs {'Bose-Einstein' if kind=='boson' else 'Fermi-Dirac'} at T = 1/2pi: {pred:.6f}  -> thermal: {np.isclose(occ,pred,rtol=1e-6)}")
    print(f"  level ratio p(n+1)/p(n) = {p[1]/p[0]:.6f} = exp(-2 pi w) = {np.exp(-2*np.pi*w):.6f}")
    # modular theory of the pair: Delta = rho_R (x) rho_L^{-1}, J = swap + complex conjugation (the mirror)
    if d<=60:
        I=np.eye(d); rhoL=np.diag(p)
        # operators acting on the right factor: |L>|R> ordering, index L*d+R
        Delta=np.kron(la.inv(rhoL),rho_R)
        SW=np.zeros((d*d,d*d))
        for a in range(d):
            for b in range(d): SW[b*d+a,a*d+b]=1
        rng=np.random.default_rng(0)
        A=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)); AR=np.kron(I,A)
        lhs=SW@np.conj(la.sqrtm(Delta)@(AR@psi))        # J Delta^(1/2) (A psi), J = swap o conj
        rhs=np.kron(I,A.conj().T)@psi                    # A^dagger psi
        print(f"  mirror = swap-sides x conjugation, times Delta^(1/2):  J Delta^1/2 A|0> = A^dag|0>: {np.allclose(lhs,rhs,atol=1e-8)}")
        # log Delta = log rho_R - log rho_L = -(2 pi w)(n_R - n_L): the boost (by construction of the paired state)
    # the vacuum's zero-point residue, seen from one side
    if kind=="boson":
        print(f"  zero-point residue: <n>+1/2 = {occ+0.5:.6f} = 1/2 coth(pi w) = {0.5/np.tanh(np.pi*w):.6f}")
    else:
        print(f"  zero-point residue: 1/2-<n> = {0.5-occ:.6f} = 1/2 tanh(pi w) = {0.5*np.tanh(np.pi*w):.6f}")
# balanced vs imbalanced: what if the two sides were weighted equally (no horizon temperature)?
print("\nIf every level were equally weighted (perfect balance), Delta = 1: no modular time, and no single side is 'the hot one'.")
print("The thermal ratio exp(-2 pi w) is the horizon's imbalance between level n and level n+1.")
