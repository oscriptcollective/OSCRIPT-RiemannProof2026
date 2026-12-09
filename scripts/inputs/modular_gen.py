"""Step 7: three generations as three powers of the distance from the modular mirror's fixed point.
Level-3 modular forms (the group is SL(2,3) = 2T, the clock's group) form a triplet
Y = (Y1, Y2, Y3) ~ (1, -6 q^(1/3), -18 q^(2/3)), q = exp(2 pi i tau) (Feruglio 2017).
Rule set first: one tau for all charged fermions; generations weighted 1 : eps : eps^2 with
eps = |q|^(1/3); coefficients allowed within a factor of 3. Hit if one eps serves all three sectors.
(The ratios are simple enough that I had estimated them by hand, so treat this as exploratory.)"""
import numpy as np
def Y(tau,N=40):
    q=np.exp(2j*np.pi*tau)
    # q-expansions to modest order (Feruglio 2017, eq. for weight-2 level-3 triplet)
    Y1=1+12*q+36*q**2+12*q**3+84*q**4+72*q**5
    Y2=-6*q**(1/3)*(1+7*q+8*q**2+18*q**3+14*q**4)
    Y3=-18*q**(2/3)*(1+2*q+5*q**2+4*q**3+8*q**4)
    return Y1,Y2,Y3
m={'charged leptons':(0.000485,0.1024,1.742),'down quarks':(0.00267,0.0532,2.85),'up quarks':(0.00123,0.620,162.5)}
win={}
for s,(m1,m2,m3) in m.items():
    r2,r1=m2/m3,m1/m3
    lo=max(r2/3,np.sqrt(r1/3)); hi=min(3*r2,np.sqrt(3*r1))
    win[s]=(lo,hi); print(f"{s:16s} m2/m3={r2:.4f} m1/m3={r1:.2e}  -> eps allowed {lo:.4f} to {hi:.4f}" + ("" if lo<hi else "  (none)"))
lo=max(w[0] for w in win.values()); hi=min(w[1] for w in win.values())
print("one eps for all three sectors:", f"{lo:.4f}-{hi:.4f}" if lo<hi else "NONE")
lo2=max(win['charged leptons'][0],win['down quarks'][0]); hi2=min(win['charged leptons'][1],win['down quarks'][1])
print(f"leptons and down quarks together: eps {lo2:.4f}-{hi2:.4f}")
e=np.sqrt(lo2*hi2); im=-3*np.log(e)/(2*np.pi)
y=Y(1j*im); print(f"e.g. eps={e:.4f} <-> tau = {im:.2f} i; triplet magnitudes {abs(y[0]):.3f}, {abs(y[1]):.4f}, {abs(y[2]):.6f}")
