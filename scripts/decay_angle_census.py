"""
decay_angle_census.py -- How far has each particle lineated away from timelessness?
One command: py decay_angle_census.py  (needs numpy, matplotlib). Writes decay_angles.png.

Each particle is a point M - i Gamma/2 in the complex energy plane. Its angle below the
line is phi = arctan(Gamma / 2M). phi = 0: on the line, eternal. Larger phi: faster into time.
Data: PDG 2025 summary tables (masses; full widths, or Gamma = hbar / mean life).

Predictions fixed before computing:
 P1  Angles sort by the force that unbinds the particle: strong > electromagnetic > weak
     (for particles below ~6 GeV; for W, Z, top, Higgs the weak width grows like M^3 and is
     reported separately, not counted for or against).
 P2  No pair (meson) is stable; the lightest triad (proton) is.
 P3  (null) Pair vs triad, at the same force, show no systematic difference beyond the spread.
"""
import numpy as np, math
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
hbar=6.582119569e-22  # MeV s
G=lambda tau: hbar/tau
# name, kind (pair/triad/lepton/boson), force, mass MeV, width MeV
D=[
("pi+","pair","weak",139.57039,G(2.6033e-8)),("pi0","pair","EM",134.9768,G(8.43e-17)),
("eta","pair","EM",547.862,1.31e-3),("eta'","pair","strong",957.78,0.188),
("rho","pair","strong",775.26,147.4),("omega","pair","strong",782.66,8.68),("phi","pair","strong",1019.460,4.249),
("K+","pair","weak",493.677,G(1.2380e-8)),("K0S","pair","weak",497.611,G(0.8954e-10)),("K0L","pair","weak",497.611,G(5.116e-8)),
("K*0","pair","strong",895.55,47.3),("f2(1270)","pair","strong",1275.4,186.6),
("D+","pair","weak",1869.66,G(1033e-15)),("D0","pair","weak",1864.84,G(410.3e-15)),("Ds","pair","weak",1968.35,G(501.2e-15)),
("B+","pair","weak",5279.41,G(1.638e-12)),("B0","pair","weak",5279.72,G(1.517e-12)),("Bs","pair","weak",5366.93,G(1.516e-12)),
("J/psi","pair","strong",3096.900,92.6e-3),("psi(2S)","pair","strong",3686.097,293e-3),
("p","triad","stable",938.27208816,0.0),("n","triad","weak",939.5654205,G(878.4)),
("Lambda","triad","weak",1115.683,G(2.617e-10)),("Sigma+","triad","weak",1189.37,G(0.8018e-10)),
("Sigma0","triad","EM",1192.642,G(7.4e-20)),("Sigma-","triad","weak",1197.449,G(1.479e-10)),
("Xi0","triad","weak",1314.86,G(2.90e-10)),("Xi-","triad","weak",1321.71,G(1.639e-10)),("Omega-","triad","weak",1672.45,G(0.821e-10)),
("Delta(1232)","triad","strong",1232,117),("Sigma(1385)+","triad","strong",1382.83,36.2),("Xi(1530)0","triad","strong",1531.80,9.1),
("N(1440)","triad","strong",1440,350),("N(1520)","triad","strong",1515,110),("Lambda(1405)","triad","strong",1405.1,50.5),
("Lambda(1520)","triad","strong",1519,16),("Sigma_c(2455)++","triad","strong",2453.97,1.89),
("Lambda_c+","triad","weak",2286.46,G(202.6e-15)),("Xi_c+","triad","weak",2467.71,G(453e-15)),("Omega_c0","triad","weak",2695.3,G(273e-15)),
("Lambda_b0","triad","weak",5619.57,G(1.468e-12)),
("e","lepton","stable",0.51099895,0.0),("mu","lepton","weak",105.6583755,G(2.1969811e-6)),("tau","lepton","weak",1776.93,G(290.3e-15)),
("W","boson","heavy weak",80369.2,2140),("Z","boson","heavy weak",91188.0,2495.5),("top","quark","heavy weak",172560,1420),("H","boson","heavy",125200,3.7),
]
phi=lambda M,Gm: math.atan(Gm/(2*M))
rows=[(n,k,f,M,Gm,phi(M,Gm)) for n,k,f,M,Gm in D]
print(f"{'particle':16s}{'kind':7s}{'force':12s}{'log10(Gamma/M)':>15s}   angle off the line")
for n,k,f,M,Gm,p in sorted(rows,key=lambda r:-r[5]):
    lg="   (stable)" if Gm==0 else f"{math.log10(Gm/M):15.2f}"
    print(f"{n:16s}{k:7s}{f:12s}{lg}   {math.degrees(p):.3g} deg")
def med(force,kind=None):
    v=[math.log10(Gm/M) for n,k,f,M,Gm,p in rows if f==force and Gm>0 and (kind is None or k==kind)]
    return (np.median(v),min(v),max(v),len(v)) if v else None
print("\nP1: median log10(Gamma/M) by force (below 6 GeV)")
for f in ["strong","EM","weak"]:
    m=med(f); print(f"   {f:7s} median {m[0]:7.2f}  range [{m[1]:.2f}, {m[2]:.2f}]  n={m[3]}")
s,e,w=med("strong"),med("EM"),med("weak")
print(f"   ordering strong > EM > weak: {s[0]>e[0]>w[0]};  ranges overlap: strong/EM {s[1]<e[2]}, EM/weak {e[1]<w[2]}")
print("   heavy weak (W, Z, top):", [f"{n} {math.log10(Gm/M):.2f}" for n,k,f,M,Gm,p in rows if f=='heavy weak'])
print("\nP2: stability")
print("   stable pairs (mesons):", [n for n,k,f,M,Gm,p in rows if k=='pair' and Gm==0] or "none")
print("   stable triads (baryons):", [n for n,k,f,M,Gm,p in rows if k=='triad' and Gm==0])
print("\nP3: pair vs triad at the same force (median log10(Gamma/M))")
for f in ["strong","weak"]:
    a,b=med(f,"pair"),med(f,"triad")
    print(f"   {f:7s} pairs {a[0]:6.2f} (n={a[3]})   triads {b[0]:6.2f} (n={b[3]})   difference {b[0]-a[0]:+.2f}")
# figure
col={"strong":"#d0502a","EM":"#e0a020","weak":"#2b5cb8","heavy weak":"#7a4fb0","heavy":"#777777","stable":"#2a9d55"}
fig,ax=plt.subplots(figsize=(10,6))
order=["stable","weak","EM","strong","heavy weak","heavy"]
for i,f in enumerate(order):
    pts=[(n,k,math.log10(Gm/M) if Gm>0 else -40) for n,k,ff,M,Gm,p in rows if ff==f]
    for j,(n,k,y) in enumerate(pts):
        x=i+(-0.18 if k=='pair' else 0.18 if k=='triad' else 0)
        ax.scatter(x,y,s=55,c=col[f],marker='o' if k=='pair' else '^' if k=='triad' else 's',edgecolor='k',lw=.4)
ax.set_xticks(range(len(order))); ax.set_xticklabels(["stable\n(on the line)","weak","electromagnetic","strong","heavy weak\n(W, Z, top)","Higgs"])
ax.set_ylabel("log10(width / mass): how far off the line"); ax.set_ylim(-42,1)
ax.text(0,-38.5,"proton, electron",ha="center",fontsize=9)
ax.scatter([],[],marker='o',c='w',edgecolor='k',label="pair (meson)"); ax.scatter([],[],marker='^',c='w',edgecolor='k',label="triad (baryon)"); ax.scatter([],[],marker='s',c='w',edgecolor='k',label="lepton / boson")
ax.legend(frameon=False,loc="lower right"); ax.set_title("How far each particle sits off the line, by the force that unbinds it")
plt.tight_layout(); plt.savefig("decay_angles.png",dpi=130)
