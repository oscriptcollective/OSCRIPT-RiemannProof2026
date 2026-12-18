import numpy as np, time
from flint import acb, ctx
ctx.prec=64
def F(q,s):
    s=acb(s); tot=acb(0)
    for a in range(1,q):
        c=np.sin(2*np.pi*a/q)
        if abs(c)<1e-12: continue
        tot+= c*s.zeta(acb(a)/q)
    return complex(tot*acb(q)**(-s))
def winding(q,s0,s1,t0,t1,step=0.02):
    pts=[]
    for t in np.arange(t0,t1,step): pts.append(complex(s1,t))
    for x in np.arange(s1,s0,-0.01): pts.append(complex(x,t1))
    for t in np.arange(t1,t0,-step): pts.append(complex(s0,t))
    for x in np.arange(s0,s1,0.01): pts.append(complex(x,t0))
    pts.append(pts[0]); v=np.array([F(q,p) for p in pts])
    return round(np.sum(np.angle(v[1:]/v[:-1]))/(2*np.pi),3)
T=100
for q in [3,4,5,6,7,8,12]:
    t=time.time()
    n_right=winding(q,0.52,1.6,1.0,T)
    print(f"q={q:2d}: zeros with 0.52<Re s<1.6, 1<Im s<{T}: {n_right}   ({time.time()-t:.0f}s)",flush=True)
