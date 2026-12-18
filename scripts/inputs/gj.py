"""Step 5: the tetrahedron's charge (-1 : 1/3) gives the factor 3 between leptons and quarks
(Georgi-Jarlskog): at switch-on, muon = 3 x strange and electron = down / 3. Bottom = tau as in step 4.
Prediction written first: each low-energy ratio within 10% of measurement."""
import numpy as np
from scipy.integrate import solve_ivp
k=1/(16*np.pi**2); mt=172.57
def gauge(t,y):
    gY,g2,g3,lnE=y
    return [k*7*gY**3,k*-3*g2**3,k*-7*g3**3,k*(-8*g3**2+10/3*gY**2)]
MI=5.6e11
s=solve_ivp(gauge,[np.log(MI/mt),0],[0.,0.,0.,0.],rtol=1e-10)  # placeholder to get shape
# run gauge couplings up first, then integrate lnE downward
up=solve_ivp(lambda t,y: gauge(t,y+[0])[:3] if False else [k*7*y[0]**3,k*-3*y[1]**3,k*-7*y[2]**3],[0,np.log(MI/mt)],[0.3583,0.6478,1.1645],rtol=1e-10).y[:,-1]
dn=solve_ivp(gauge,[np.log(MI/mt),0],list(up)+[0.],rtol=1e-10).y[:,-1]
E=np.exp(dn[3])
q=0.595                         # quark mass at the top scale / at 2 GeV (QCD running)
mmu,me=0.1027,0.000496          # lepton running masses at the top scale (GeV, approx.)
ms_meas,md_meas=0.0935*q,0.00470*q
ms_pred=mmu*E/3; md_pred=3*me*E
print(f"running factor quark/lepton from switch-on to the top mass: {E:.3f}")
print(f"strange at 2 GeV: predicted {ms_pred/q*1000:.1f} MeV, measured 93.5 MeV  ({(ms_pred/ms_meas-1)*100:+.0f}%)")
print(f"down at 2 GeV:    predicted {md_pred/q*1000:.2f} MeV, measured 4.70 MeV  ({(md_pred/md_meas-1)*100:+.0f}%)")
print(f"running-free check: m_s/m_d = (1/9) m_mu/m_e = {105.658/0.51100/9:.1f}, measured 19.9 ({(105.658/0.511/9/19.9-1)*100:+.0f}%)")
