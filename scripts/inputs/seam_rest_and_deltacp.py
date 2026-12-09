"""Steps 1-2 and 9 of 'A Search for the Inputs'. One command: python seam_rest_and_deltacp.py
Steps 1-2: couplings resting at the Planck seam (inputs: measured couplings run to the Planck scale).
Step 9: tribimaximal neutrino mixing + a Cabibbo-sized charged-lepton rotation -> theta13 and delta_CP."""
import numpy as np
k=16*np.pi**2
gY,g2,g3,yt=0.477,0.505,0.487,0.380
f_g=gY**2*(41/6)/k; G=8*g3**2+9/4*g2**2+17/12*gY**2
print(f"step 1: f_g={f_g:.5f}; shared strength gives top Yukawa {np.sqrt(2/9*(G+k*f_g)):.3f} (needed {yt}); needed f_y/f_g = {((4.5*yt**2-G)/k)/f_g:+.2f}")
print(f"step 2: yt^2 - yb^2 = gY^2/3 -> bottom at seam {np.sqrt(yt**2-gY**2/3):.3f} with measured top; top at seam {np.sqrt(gY**2/3):.3f} if bottom ~ 0")
s12,s13=0.307,0.02215
t12,t13=np.degrees(np.arcsin(np.sqrt([s12,s13]))); c=(t12-35.264)/t13
print(f"step 9: sin(theta13) predicted {np.sin(np.arcsin(0.2243)/np.sqrt(2)):.3f} vs {np.sqrt(s13):.3f};  delta_CP = {np.degrees(np.arccos(c)):.0f} or {360-np.degrees(np.arccos(c)):.0f} deg")
