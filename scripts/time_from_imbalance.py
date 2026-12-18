"""
time_from_imbalance.py -- A state's own flow of time (Tomita-Takesaki modular flow).
One command: py time_from_imbalance.py  (needs numpy, scipy)
For a state rho, the modular flow is sigma_t(A) = rho^{it} A rho^{-it}; its generator is K = -log rho.
Claims checked:
 1. Perfect balance (rho = identity/n, a 'trace'): the flow is trivial. No time.
 2. Two states p : 1-p: the flow turns at rate log(p/(1-p)). At 51:49 that is ~0.04 = ~2 x gap.
 3. Triads: 2-against-1 weightings give a flow; 1:1:1 gives none.
 4. For a spin, the flow is a rotation; after one full period it returns with a minus sign
    (the double cover), and only after two periods to the start.
"""
import numpy as np
from scipy.linalg import expm, logm
def flow_rate(weights):
    w=np.array(weights,float); w/=w.sum(); K=-np.log(w)
    return K.max()-K.min()           # fastest relative frequency in the flow
def moves(weights,t=1.0):
    w=np.array(weights,float); w/=w.sum(); n=len(w)
    U=np.diag(w**(1j*t)); A=np.ones((n,n))      # a test observable that connects all states
    return np.abs(U@A@U.conj().T - A).max()
print("1-3. Does the state generate time?")
for name,wts in [("50:50 (perfect balance)",[50,50]),("51:49 (the gap)",[51,49]),("60:40",[60,40]),
                 ("1:1:1 triad, balanced",[1,1,1]),("51:49:51 PCP triad",[51,49,51]),("2:1 two-against-one",[2,1])]:
    r=flow_rate(wts); m=moves(wts,t=5.0)
    print(f"   {name:28s} flow rate {r:.5f}   observable changes by {m:.2e} at t=5  -> {'NO TIME' if m<1e-12 else 'time flows'}")
print(f"   51:49: log(51/49) = {np.log(51/49):.5f};  twice the 2% gap = {2*0.02:.5f}")
print("\n4. Spin: the flow is a rotation. Where does it return?")
p=0.51; theta_rate=np.log(p/(1-p))
sz=np.diag([0.5,-0.5])
T=2*np.pi/theta_rate                       # one full rotation of the spin's angle
U=lambda t: expm(-1j*theta_rate*t*sz)      # SU(2) form of the modular flow (traceless part)
print(f"   period of one full turn at 51:49: {T:.1f} time units")
print(f"   after one full turn the spin's state is multiplied by: {np.round(U(T)[0,0],6)} (the sign)")
print(f"   after two full turns: {np.round(U(2*T)[0,0],6)} (back to the start)")
