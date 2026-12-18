import mpmath as mp
mp.mp.dps=20
def F(q,s): # sum_n sin(2 pi n/q) n^-s : the mirror-odd standing wave of period q, sampled on the cell lattice
    return mp.power(q,-s)*mp.fsum(mp.sin(2*mp.pi*a/q)*mp.zeta(s,mp.mpf(a)/q) for a in range(1,q))
def chi3(n): return [0,1,-1][n%3]
def L(chiq,s,q): return mp.power(q,-s)*mp.fsum(chiq(a)*mp.zeta(s,mp.mpf(a)/q) for a in range(1,q))
chi4=lambda n:[0,1,0,-1][n%4]
# identities
for s in [mp.mpc(0.5,10),mp.mpc(0.7,33.3),mp.mpc(2,1)]:
    print("q=4: F/beta =",mp.nstr(F(4,s)/L(chi4,s,4),12),"  q=3: F/L(chi-3) =",mp.nstr(F(3,s)/L(chi3,s,3),12),
          "  q=6: F/[L(chi-3)(1+2^(1-s))*sqrt3/2] =",mp.nstr(F(6,s)/(L(chi3,s,3)*(1+mp.power(2,1-s))*mp.sqrt(3)/2),12))
# DFT self-duality of the sampled wave mod q
import numpy as np
for q in range(3,13):
    a=np.array([np.sin(2*np.pi*n/q) for n in range(q)]); A=np.fft.fft(a)
    # self-dual iff A proportional to a
    c=np.vdot(a,A)/np.vdot(a,a); sd=np.allclose(A,c*a,atol=1e-9)
    print(f"q={q:2d} sampled odd wave is its own Fourier image: {sd}")
