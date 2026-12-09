"""
zipper_control.py -- A proper control for the Quaternionic Zipper (OSCRIPT.3 s8).
One command: py zipper_control.py  (needs numpy, scipy). ~2-4 minutes.

Two problems with the original A-vs-B test:
 1) 'SHUFFLED' put composites in the numerator: that is 1/Rp, not a new experiment.
    So CONTROL/SHUFFLED = Rp^2 (3.83^2 = 14.7, as reported).
 2) A frequency's 'primality' depends on the unit (Hz vs rad/s vs a time step); only RATIOS
    (harmonic relations) are physical. 4 = 2x2 is a harmonic of 2; 6 of 2 and 3; 9 of 3, ...

Proper tests (fixed before running), on a reconstruction of the simulation as described:
 T1 Partition null: drive all 12 frequencies; compute Rp for every one of the 924 ways to
    split them 6/6. Is the true prime/composite split extreme? (If primality matters, yes.)
 T2 Unit change: multiply every frequency by 1.37 (no longer integers, no longer 'prime').
    If Rp is unchanged, the effect comes from ratios/harmonics, not prime identity.
 T3 Harmonic-matched sets: primes {17,19,23,29,31,37} vs composites {21,25,26,33,34,35}
    (no member is a small multiple of another, in either set). If primality matters, Rp > 1 still.
NOTE: this reconstructs the model from the paper's description; her own script is the definitive check.
"""
import numpy as np, itertools
from scipy.signal import welch
rng0=np.random.default_rng(0)
def qmul(a,b):
    a0,a1,a2,a3=a[...,0],a[...,1],a[...,2],a[...,3]; b0,b1,b2,b3=b[...,0],b[...,1],b[...,2],b[...,3]
    return np.stack([a0*b0-a1*b1-a2*b2-a3*b3,a0*b1+a1*b0+a2*b3-a3*b2,a0*b2-a1*b3+a2*b0+a3*b1,a0*b3+a1*b2-a2*b1+a3*b0],-1)
def simulate(freqs,N=5,steps=20000,dt=0.01,A=0.013,g=0.008,coup=1/137.035999,seed=0):
    rng=np.random.default_rng(seed)
    q=rng.normal(size=(N,4)); q/=np.linalg.norm(q,axis=1,keepdims=True); v=np.zeros((N,4))
    ax=rng.normal(size=(len(freqs),3)); ax/=np.linalg.norm(ax,axis=1,keepdims=True)
    axq=np.concatenate([np.zeros((len(freqs),1)),ax],1)
    out=np.empty(steps); f=np.array(freqs)
    for s in range(steps):
        t=s*dt; drive=(A*np.sin(2*np.pi*f*t))[:,None]*axq        # one torque axis per frequency
        torque=drive.sum(0)
        acc=qmul(np.broadcast_to(torque,(N,4)),q) + coup*(q.mean(0)-q) - g*v
        v+=dt*acc*50; q+=dt*v; q/=np.linalg.norm(q,axis=1,keepdims=True)  # project back to S^3
        out[s]=q[:,1].mean()+q[:,2].mean()+q[:,3].mean()
    return out
def band_power(sig,freqs,fs=100.0):
    fr,P=welch(sig-sig.mean(),fs=fs,nperseg=4096)
    return np.array([P[(fr>=f-0.1)&(fr<=f+0.1)].mean() for f in freqs])
def Rp(pw,idx_num): 
    m=np.zeros(len(pw),bool); m[list(idx_num)]=True
    return pw[m].mean()/pw[~m].mean()
P=[2,3,5,7,11,13]; C=[4,6,8,9,10,12]; F=P+C
res={}
for label,freqs in [("integers (as in the paper)",F),("same set x 1.37 (unit change)",[f*1.37 for f in F])]:
    sig=simulate(freqs); pw=band_power(sig,freqs)
    true=Rp(pw,range(6))
    allR=np.array([Rp(pw,c) for c in itertools.combinations(range(12),6)])
    rank=(allR>=true).mean()
    res[label]=true
    print(f"{label}: Rp(primes/composites) = {true:.3f};  1/Rp = {1/true:.3f} (this is the old 'SHUFFLED');  ratio = Rp^2 = {true**2:.2f}")
    print(f"   T1 partition null: {np.mean(allR>1):.2f} of all 924 splits also give Rp>1; true split is in the top {100*rank:.1f}%")
    # where does the power go? rank individual frequencies
    order=np.argsort(-pw); print("   power ranking of driven frequencies:", [round(freqs[i],2) for i in order])
print(f"T2 unit change: Rp {res['integers (as in the paper)']:.3f} -> {res['same set x 1.37 (unit change)']:.3f}")
P2=[17,19,23,29,31,37]; C2=[21,25,26,33,34,35]
sig=simulate(P2+C2); pw=band_power(sig,P2+C2); r=Rp(pw,range(6))
allR=np.array([Rp(pw,c) for c in itertools.combinations(range(12),6)])
print(f"T3 harmonic-matched sets: Rp = {r:.3f}; true split in top {100*(allR>=r).mean():.1f}% of 924 splits")
print("   power ranking:", [ (P2+C2)[i] for i in np.argsort(-pw)])
