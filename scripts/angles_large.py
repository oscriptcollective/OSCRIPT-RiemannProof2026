"""
angles_large.py -- The full test of 'The Circle and the Seam' section 7 at large conductors.

HOW TO RUN (one command, no questions asked):
    py angles_large.py
Needs: py -m pip install python-flint numpy scipy matplotlib
It uses every prime conductor from 1,000 to 20,000 (about 2,100), both families,
and all your computer's cores. Expect roughly 1-3 hours depending on the machine.
It saves progress after every conductor to angles_large_progress.json. If you stop it
(close the window, Ctrl+C, restart the computer), run the same command again and it
picks up where it left off.
When finished it writes:
    ANGLES_LARGE_RESULTS.txt  -- the numbers (send this to Claude)
    angles_large.png          -- the figure
Question: does the mirror (real) family stay sparser near s = 1/2 than the complex
family as conductors grow, following the quaternionic (symplectic) curve?
"""
import numpy as np, math, json, os, time
from multiprocessing import Pool, cpu_count
HERE=os.path.dirname(os.path.abspath(__file__))
PROG=os.path.join(HERE,"angles_large_progress.json")
QMIN,QMAX,XMAX,STEP=1000,20000,1.5,0.05
def isprime(n): return n>1 and all(n%p for p in range(2,int(n**.5)+1))
def low_zeros(chi,q):
    L=math.log(q/(2*math.pi)); ts=np.arange(STEP/2,XMAX,STEP)*2*math.pi/L
    v=np.array([float(chi.hardy_z(t).real) for t in ts]); out=[]
    for i in np.nonzero(np.sign(v[:-1])!=np.sign(v[1:]))[0]:
        a,b,fa=ts[i],ts[i+1],v[i]
        for _ in range(10):
            m=(a+b)/2; fm=float(chi.hardy_z(m).real)
            if (fm>0)==(fa>0): a,fa=m,fm
            else: b=m
        out.append((a+b)/2*L/(2*math.pi))
    return out
def work(q):
    from flint import dirichlet_char, ctx
    ctx.prec=53
    r=low_zeros(dirichlet_char(q,q-1),q)
    for idx in (2,3,5,6,7,10,11):
        c=dirichlet_char(q,idx)
        if not c.is_real(): break
    return q,r,low_zeros(c,q)
def report(done):
    from scipy.stats import binomtest
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    lines=[]; P=lambda s: (print(s), lines.append(s))
    qs=sorted(int(q) for q in done)
    P(f"angles_large results: {len(qs)} prime conductors from {qs[0]} to {qs[-1]}")
    for lo_q,hi_q in [(1000,5000),(5000,10000),(10000,20001)]:
        sel=[q for q in qs if lo_q<=q<hi_q]
        if not sel: continue
        R=np.array([x for q in sel for x in done[str(q)][0]]); C=np.array([x for q in sel for x in done[str(q)][1]])
        n=len(sel); r=int(np.sum(R<0.25)); c=int(np.sum(C<0.25))
        p=binomtest(r,r+c,0.5).pvalue if r+c else float("nan")
        P(f"  conductors {lo_q}-{hi_q-1} ({n}): density below 0.25  mirror {r/(n*.25):.3f}  complex {c/(n*.25):.3f}  (symplectic 0.121, unitary 1)  p = {p:.2g}")
    R=np.array([x for q in qs for x in done[str(q)][0]]); C=np.array([x for q in qs for x in done[str(q)][1]]); n=len(qs)
    bins=np.arange(0,XMAX+1e-9,0.1); mid=(bins[:-1]+bins[1:])/2
    hr,_=np.histogram(R,bins); hc,_=np.histogram(C,bins); w=bins[1]-bins[0]
    P("  x      mirror   complex   symplectic")
    for i in range(len(mid)):
        P(f"  {mid[i]:.2f}   {hr[i]/(n*w):.3f}    {hc[i]/(n*w):.3f}     {1-np.sin(2*np.pi*mid[i])/(2*np.pi*mid[i]):.3f}")
    open(os.path.join(HERE,"ANGLES_LARGE_RESULTS.txt"),"w",encoding="utf-8").write("\n".join(lines))
    fig,ax=plt.subplots(figsize=(8,5))
    ax.step(mid,hr/(n*w),where="mid",c="#d0502a",lw=2,label="mirror characters (real, +/-1)")
    ax.step(mid,hc/(n*w),where="mid",c="#2b5cb8",lw=2,label="complex characters")
    xx=np.linspace(0.01,XMAX,300); ax.plot(xx,1-np.sin(2*np.pi*xx)/(2*np.pi*xx),"--",c="#d0502a",alpha=.7,label="symplectic (quaternionic) prediction")
    ax.axhline(1,ls="--",c="#2b5cb8",alpha=.7,label="unitary prediction")
    ax.set_xlabel("height above s = 1/2 (scaled)"); ax.set_ylabel("zero density"); ax.legend(frameon=False)
    ax.set_title(f"Lowest zeros near s = 1/2, {n} conductors up to {qs[-1]}")
    plt.tight_layout(); plt.savefig(os.path.join(HERE,"angles_large.png"),dpi=130)
    print("\nSaved ANGLES_LARGE_RESULTS.txt and angles_large.png")
if __name__=="__main__":
    Q=[q for q in range(QMIN,QMAX) if isprime(q)]
    done=json.load(open(PROG)) if os.path.exists(PROG) else {}
    todo=[q for q in Q if str(q) not in done]
    print(f"{len(Q)} conductors in total, {len(done)} already done, {len(todo)} to go, using {cpu_count()} cores")
    t0=time.time()
    with Pool(cpu_count()) as pool:
        for k,(q,r,c) in enumerate(pool.imap_unordered(work,todo,chunksize=1)):
            done[str(q)]=[r,c]
            if k%10==0 or k==len(todo)-1:
                json.dump(done,open(PROG,"w"))
                el=time.time()-t0; left=el/(k+1)*(len(todo)-k-1)
                print(f"  {len(done)}/{len(Q)} done, about {left/60:.0f} min left",flush=True)
    json.dump(done,open(PROG,"w"))
    report(done)
