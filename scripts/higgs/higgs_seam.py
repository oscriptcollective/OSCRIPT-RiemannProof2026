"""How close is the Higgs to the seam between a stable and an unstable vacuum?
Runs the Standard Model couplings up to the Planck scale (two-loop running, leading terms)
from the NNLO-matched starting values of Buttazzo et al. 2013 (arXiv:1307.3536).
Step 1 checks this code against their published benchmark; step 2 uses today's masses."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
k=1/(16*np.pi**2)
def beta(t,y):
    g1,g2,g3,yt,l=y
    b1=k*41/6*g1**3 + k*k*g1**3*(199/18*g1**2+9/2*g2**2+44/3*g3**2-17/6*yt**2)
    b2=k*-19/6*g2**3 + k*k*g2**3*(3/2*g1**2+35/6*g2**2+12*g3**2-3/2*yt**2)
    b3=k*-7*g3**3 + k*k*g3**3*(11/6*g1**2+9/2*g2**2-26*g3**2-2*yt**2)
    byt=k*yt*(9/2*yt**2-8*g3**2-9/4*g2**2-17/12*g1**2) \
        + k*k*yt*(-12*yt**4+6*l**2-12*l*yt**2+36*g3**2*yt**2-108*g3**4
                  +yt**2*(225/16*g2**2+131/16*g1**2)+9*g2**2*g3**2+19/9*g1**2*g3**2
                  -23/4*g2**4+1187/216*g1**4-3/4*g1**2*g2**2)
    bl=k*(24*l**2-6*yt**4+3/8*(2*g2**4+(g2**2+g1**2)**2)+l*(12*yt**2-9*g2**2-3*g1**2)) \
        + k*k*(-312*l**3-144*l**2*yt**2-3*l*yt**4+30*yt**6+80*l*g3**2*yt**2-32*g3**2*yt**4
               +l**2*(108*g2**2+36*g1**2)+l*yt**2*(45/2*g2**2+85/6*g1**2)
               -yt**4*(8/3*g1**2)-yt**2*(9/4*g2**4-21/2*g1**2*g2**2+19/4*g1**4))
    return [b1,b2,b3,byt,bl]
def start(Mh,Mt,als,MW=80.384):
    lam=0.12604+0.00206*(Mh-125.15)-0.00004*(Mt-173.34)
    yt=0.93690+0.00556*(Mt-173.34)-0.00042*(als-0.1184)/0.0007
    g3=1.1666+0.00314*(als-0.1184)/0.0007-0.00046*(Mt-173.34)
    g2=0.64779+0.00004*(Mt-173.34)+0.00011*(MW-80.384)/0.014
    gY=0.35830+0.00011*(Mt-173.34)-0.00020*(MW-80.384)/0.014
    return [gY,g2,g3,yt,lam]
MPl=1.22e19
def run(Mh,Mt,als,MW=80.384):
    t1=np.log(MPl/Mt)
    s=solve_ivp(beta,[0,t1],start(Mh,Mt,als,MW),dense_output=True,rtol=1e-10,atol=1e-12)
    ts=np.linspace(0,t1,4000); L=s.sol(ts)[4]
    i=L.argmin(); mu=Mt*np.exp(ts)
    cross=None
    if L.min()<0:
        j=np.where(L<0)[0][0]; cross=mu[j]
    bl_end=beta(t1,s.sol(t1))[4]
    return dict(lmin=L[i],mu_min=mu[i],cross=cross,lPl=L[-1],bPl=bl_end,curve=(mu,L))
print("STEP 1  check against Buttazzo et al. 2013 (Mh=125.15, Mt=173.34, as=0.1184)")
r=run(125.15,173.34,0.1184)
print(f"   lambda at Planck = {r['lPl']:.4f}   (published: -0.0143)")
print(f"   lambda turns negative at ~10^{np.log10(r['cross']):.1f} GeV   (published: ~10^10)")
crit=brentq(lambda m: run(125.15,m,0.1184)['lmin'],165,180)
print(f"   top mass at the edge of stability = {crit:.2f} GeV   (published: 171.53)")
print()
print("STEP 2  today's measured masses (PDG 2024: Mh=125.20+-0.11, Mt=172.57+-0.29, as=0.1180+-0.0009, MW=80.369)")
Mh,Mt,als,MW=125.20,172.57,0.1180,80.369
r=run(Mh,Mt,als,MW)
print(f"   lowest lambda   = {r['lmin']:.4f} at 10^{np.log10(r['mu_min']):.1f} GeV")
print(f"   lambda at Planck= {r['lPl']:.4f};  its running there = {r['bPl']:.5f}")
if r['cross']: print(f"   turns negative at 10^{np.log10(r['cross']):.1f} GeV")
crit=brentq(lambda m: run(Mh,m,als,MW)['lmin'],165,180)
print(f"   top mass that would put the vacuum exactly on the seam: {crit:.2f} GeV")
print(f"   measured top is {(Mt-crit):.2f} GeV above it = {(Mt-crit)/0.29:.1f} sigma (top error only)")
crit_h=brentq(lambda m: run(m,Mt,als,MW)['lmin'],110,150)
print(f"   or: Higgs mass that would sit exactly on the seam: {crit_h:.2f} GeV (measured 125.20)")
# scale: how far are we, compared with the range of Higgs masses that give a consistent SM
for mh in [115,120,125.2,130,135]:
    print(f"      Mh={mh:6.1f}: lowest lambda {run(mh,Mt,als,MW)['lmin']:+.4f}")
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig,ax=plt.subplots(figsize=(7,4))
for mt,c in [(Mt,'k'),(Mt-0.58,'0.6'),(Mt+0.58,'0.6')]:
    mu,L=run(Mh,mt,als,MW)['curve']; ax.plot(np.log10(mu),L,color=c,lw=2 if c=='k' else 1)
ax.axhline(0,color='tab:red',lw=1); ax.set_xlabel('log10(energy / GeV)'); ax.set_ylabel('Higgs self-coupling λ')
ax.set_title('The Higgs self-coupling runs to the stability seam (λ = 0)'); ax.text(3,0.005,'seam: λ = 0',color='tab:red')
fig.tight_layout(); fig.savefig('higgs_seam.png',dpi=130)
