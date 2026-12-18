"""Step 4: one bidoublet -> two Higgs doublets below the switch-on scale, with top = bottom = tau
coupling at switch-on. One free number (tan beta). Fix it from top/bottom, then PREDICT bottom/tau.
One-loop type-II two-Higgs-doublet running. Prediction written first: bottom/tau unification lands within 10%."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
k=1/(16*np.pi**2); v=246.22
def beta(t,y):
    gY,g2,g3,yt,yb,ytau=y
    return [k*7*gY**3, k*-3*g2**3, k*-7*g3**3,
            k*yt*(4.5*yt**2+0.5*yb**2-8*g3**2-2.25*g2**2-17/12*gY**2),
            k*yb*(4.5*yb**2+0.5*yt**2+ytau**2-8*g3**2-2.25*g2**2-5/12*gY**2),
            k*ytau*(2.5*ytau**2+3*yb**2-2.25*g2**2-15/4*gY**2)]
mt=172.57; gY,g2,g3=0.3583,0.6478,1.1645
yt_sm=0.9369; mb_mt=2.75; mtau_mt=1.746
def at_MI(tb,MI):
    sb,cb=tb/np.sqrt(1+tb**2),1/np.sqrt(1+tb**2)
    y0=[gY,g2,g3,yt_sm/sb,np.sqrt(2)*mb_mt/(v*cb),np.sqrt(2)*mtau_mt/(v*cb)]
    s=solve_ivp(beta,[0,np.log(MI/mt)],y0,rtol=1e-9,atol=1e-12)
    return s.y[:,-1]
for MI in [5.6e11,4.2e13]:
    f=lambda tb: (lambda y: y[3]-y[4])(at_MI(tb,MI))
    tbs=np.linspace(2,90,400); vals=[f(x) for x in tbs]
    roots=[brentq(f,tbs[i],tbs[i+1]) for i in range(len(tbs)-1) if np.sign(vals[i])!=np.sign(vals[i+1])]
    for tb in roots:
        y=at_MI(tb,MI)
        print(f"switch-on {MI:.1e}: top = bottom at tan beta = {tb:.1f};  there bottom/tau = {y[4]/y[5]:.3f}  (unification needs 1.000)")
    # what bottom mass would make bottom = tau exactly, at that tan beta
    if roots:
        tb=roots[0]
        g=lambda mb: (lambda y: y[4]/y[5]-1)( (lambda mbm: (lambda sb,cb: solve_ivp(beta,[0,np.log(MI/mt)],[gY,g2,g3,yt_sm/sb,np.sqrt(2)*mbm/(v*cb),np.sqrt(2)*mtau_mt/(v*cb)],rtol=1e-9).y[:,-1])(tb/np.sqrt(1+tb**2),1/np.sqrt(1+tb**2)))(mb) )
        mb_pred=brentq(g,1.0,6.0)
        print(f"   -> predicted bottom mass at the top scale {mb_pred:.2f} GeV (measured {mb_mt}); at its own scale about {mb_pred*1.46:.2f} GeV (measured 4.18)")
