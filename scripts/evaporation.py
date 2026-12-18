"""
evaporation.py  -  two toy black holes evaporating (Hawking bookkeeping vs unitary scrambling); the Page curve and the 1/2 at the seam.   py evaporation.py
"""
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
rng=np.random.default_rng(11)
def haar_state(dim):
    v=rng.normal(size=dim)+1j*rng.normal(size=dim); return v/np.linalg.norm(v)
def haar_unitary(d):
    Z=(rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)))/np.sqrt(2); Q,R=np.linalg.qr(Z); return Q*(np.diag(R)/abs(np.diag(R)))
def ent(psi,dA,dB):          # entropy (nats) of the first factor of a dA x dB pure state
    s=np.linalg.svd(psi.reshape(dA,dB),compute_uv=False); p=s**2; p=p[p>1e-15]; return float(-(p*np.log(p)).sum())
N=12; LN2=np.log(2)
# ---- unitary evaporation: hole of N qubits; each step scramble the remaining hole, then emit one qubit into the radiation
# state ordering: [radiation qubits (k)] [hole qubits (N-k)]
psi=haar_state(2**N)  # black hole formed in a pure state
S_unit=[0.0]
for k in range(1,N+1):
    dh=2**(N-k+1); dr=2**(k-1)
    U=haar_unitary(dh)
    psi=(psi.reshape(dr,dh)@U.T).reshape(-1)        # scramble the hole
    # emit: the first hole qubit joins the radiation (ordering already puts it next to the radiation)
    S_unit.append(ent(psi,2**k,2**(N-k)))
# ---- Hawking bookkeeping: each emitted qubit is paired (Bell pair) with a partner that stays inside, never released
S_hawk=[k*LN2 for k in range(N+1)]
k=np.arange(N+1); bound=np.minimum(k,N-k)*LN2
print("emitted  unitary S_R   Hawking S_R   max possible (min(k,N-k) ln2)")
for i in range(N+1): print(f"{i:5d}   {S_unit[i]:9.4f}   {S_hawk[i]:9.4f}   {bound[i]:9.4f}")
print(f"\nPage curve symmetric about the halfway point (k <-> N-k): max |S(k)-S(N-k)| = {max(abs(S_unit[i]-S_unit[N-i]) for i in range(N+1)):.2e}")
print(f"Hawking bookkeeping exceeds what the hole can hold after k = N/2 = {N//2}: at k = N it is {S_hawk[N]:.3f} nats against a remaining hole of 0 qubits")
# ---- the residue at the seam: how far short of maximal is the entanglement exactly halfway?
print("\nAt the halfway point (k = N/2): deficit = maximal - actual entanglement")
for n_q in [4,6,8,10,12,14]:
    h=n_q//2; d=2**h
    vals=[ent(haar_state(2**n_q),d,d) for _ in range(40 if n_q<14 else 10)]
    exact=sum(1/j for j in range(d+1,d*d+1))-(d-1)/(2*d)          # Page's exact average
    print(f"  N={n_q:2d}: measured deficit {h*LN2-np.mean(vals):.4f}   Page exact {h*LN2-exact:.4f}   (limit 1/2)")
# ---- after the halfway point, new radiation pairs with old radiation
early=N//2
# mutual information between early radiation (first N/2 emitted) and late radiation at the end (psi is all radiation now)
S_early=ent(psi,2**early,2**(N-early)); print(f"\nAt the end: entropy of early radiation {S_early:.4f} = entropy of late radiation; the late half pairs it completely (total radiation pure: S = {ent(psi,2**N,1):.1e})")
fig,ax=plt.subplots(figsize=(7.5,4.5))
ax.plot(k,S_hawk,"o--",color="#b55",label="Hawking bookkeeping: partners never released")
ax.plot(k,S_unit,"o-",color="#257",label="unitary: scrambled, residue paired back (Page curve)")
ax.plot(k,bound,":",color="gray",label="most the smaller side can hold")
ax.axvline(N/2,color="#a80",lw=1); ax.text(N/2+0.1,0.2,"halfway: the seam",color="#a80")
ax.set_xlabel("quanta emitted"); ax.set_ylabel("radiation entropy = residue (nats)")
ax.set_title(f"Evaporating a {N}-qubit black hole"); ax.legend(fontsize=8,loc="upper left")
fig.tight_layout(); fig.savefig("evaporation_page_curve.png",dpi=140); print("figure saved")
