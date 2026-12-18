"""Step 12: one lepton-mixing structure for both neutrino predictions.
Tribimaximal neutrino mixing (the triad's balanced pattern) times a charged-lepton 1-2 rotation
(angle theta_e, phase phi). Fix theta_e from theta13 and phi from theta12; then delta_CP and theta23 follow.
Rule set first: theta23 stays near maximal; delta_CP agrees with the sum rule. One command."""
import numpy as np
from scipy.optimize import brentq
s,c=1/np.sqrt(3),np.sqrt(2/3)
UT=np.array([[c,s,0],[-s/np.sqrt(2),s*np.sqrt(3/2)/np.sqrt(3)*np.sqrt(3)/np.sqrt(2)*np.sqrt(2/3)*np.sqrt(3/2)/np.sqrt(3/2)*1,-1/np.sqrt(2)],[-s/np.sqrt(2),s,1/np.sqrt(2)]])
UT=np.array([[np.sqrt(2/3),1/np.sqrt(3),0],[-1/np.sqrt(6),1/np.sqrt(3),-1/np.sqrt(2)],[-1/np.sqrt(6),1/np.sqrt(3),1/np.sqrt(2)]])
def pmns(te,phi):
    Ue=np.array([[np.cos(te),np.sin(te)*np.exp(-1j*phi),0],[-np.sin(te)*np.exp(1j*phi),np.cos(te),0],[0,0,1]])
    return Ue.conj().T@UT
def angles(U):
    s13=abs(U[0,2]); c13=np.sqrt(1-s13**2)
    s12=abs(U[0,1])/c13; s23=abs(U[1,2])/c13
    J=np.imag(U[0,0]*U[1,1]*np.conj(U[0,1])*np.conj(U[1,0]))
    c12,c23=np.sqrt(1-s12**2),np.sqrt(1-s23**2)
    sd=J/(s12*c12*s23*c23*s13*c13**2)
    return s12**2,s13**2,s23**2,sd
target13,target12=0.02215,0.307
te=brentq(lambda t: angles(pmns(t,0))[1]-target13,0.01,0.5)
print(f"charged-lepton angle from theta13: {np.degrees(te):.2f} deg (Cabibbo is {np.degrees(np.arcsin(0.2243)):.2f})")
for phi in np.radians(np.arange(0,360,1)):
    pass
phis=np.radians(np.linspace(0,359.9,3600))
vals=[angles(pmns(te,p))[0]-target12 for p in phis]
for i in range(len(phis)-1):
    if np.sign(vals[i])!=np.sign(vals[i+1]):
        p=brentq(lambda x: angles(pmns(te,x))[0]-target12,phis[i],phis[i+1])
        s12,s13,s23,sd=angles(pmns(te,p))
        U=pmns(te,p)
        # delta from the standard parametrisation: use cos from |U_mu1| relation
        c12,c23,c13=np.sqrt(1-s12),np.sqrt(1-s23),np.sqrt(1-s13)
        sn12,sn23,sn13=np.sqrt(s12),np.sqrt(s23),np.sqrt(s13)
        cd=(abs(U[1,0])**2-(sn12*c23)**2-(c12*sn23*sn13)**2)/(2*sn12*c23*c12*sn23*sn13)
        d=np.degrees(np.arctan2(sd,cd))%360
        print(f"phi={np.degrees(p):6.1f}: sin2_12={s12:.3f} sin2_13={s13:.4f} sin2_23={s23:.3f}  delta_CP={d:.0f} deg")
