"""Two-alike-one-odd test. Prediction written first: if the triad rule carries MASS,
baryon masses should follow the residue (2a - b) better than the plain sum (2a + b)."""
import numpy as np
Q=dict(u=2/3,d=-1/3,s=-1/3,c=2/3,b=-1/3)
cur=dict(u=2.16,d=4.70,s=93.5,c=1273,b=4183)          # PDG current masses (MeV)
con=dict(u=336,d=340,s=486,c=1550,b=4730)             # typical constituent masses (MeV)
# baryons made of two alike + one odd (PDG 2024 masses, MeV)
B={'p':('u','d',938.27),'n':('d','u',939.57),'Σ+':('u','s',1189.37),'Σ−':('d','s',1197.45),
   'Ξ0':('s','u',1314.86),'Ξ−':('s','d',1321.71),'Σc++':('u','c',2453.97),'Σc0':('d','c',2453.75),
   'Ξc0? (ssc=Ωc0)':('s','c',2695.2),'Σb+':('u','b',5810.6),'Σb−':('d','b',5815.6),'Ωb−':('s','b',6045.8),
   'Ξcc++':('c','u',3621.6)}
print(f"{'baryon':16s}{'charge 2a+b':>12s}{'measured M':>12s}")
M=[];S=[];R=[];Sc=[];Rc=[]
for k,(a,b,m) in B.items():
    q=2*Q[a]+Q[b]; M.append(m)
    S.append(2*cur[a]+cur[b]); R.append(2*cur[a]-cur[b]); Sc.append(2*con[a]+con[b]); Rc.append(2*con[a]-con[b])
    print(f"{k:16s}{q:12.2f}{m:12.1f}")
c=lambda x:np.corrcoef(x,M)[0,1]
print(f"\nmass vs SUM, current quark masses:      r = {c(S):+.3f}")
print(f"mass vs RESIDUE, current quark masses:  r = {c(R):+.3f}")
print(f"mass vs SUM, constituent masses:        r = {c(Sc):+.3f}")
print(f"mass vs RESIDUE, constituent masses:    r = {c(Rc):+.3f}")
dn=(2*cur['d']-cur['u'])-(2*cur['u']-cur['d'])
print(f"\nn - p: residue rule gives {dn:.2f} MeV; quark-mass part from lattice ~2.5 MeV; measured total 1.29 MeV")
