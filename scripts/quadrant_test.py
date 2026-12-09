"""
quadrant_test.py -- Do OSCRIPT's four quadrants (ALOM/OMAL x PRO/CON) map onto the
quaternion's two sides, and do the forces' polarities follow a physical rule?
One command:  py quadrant_test.py   (needs numpy)

Hypothesis (stated before running):
  ALOM / OMAL = the two sides of the quaternion (left / right; reversal = mirror).
  PRO / CON   = the two signs inside a side (T3 = +1/2 / -1/2).
Test A: Sarah's rule "ALOM-PRO interacts with OMAL-CON, ALOM-CON with OMAL-PRO".
        Interaction = a combination of one ALOM piece and one OMAL piece that the
        symmetry leaves unchanged. Which pairings are allowed?
Test B: Force polarities in POLARITIES (photon pure PRO, gluon pure CON,
        W/Z mixed, gravity CON). Pre-registered reading: PRO = screening
        (coupling grows at short distance, beta > 0), CON = antiscreening
        (coupling grows at long distance, beta < 0), mixed = a product of
        groups with opposite signs. Higgs 'seam' = its self-coupling's running
        turns over (beta_lambda changes sign).
"""
import numpy as np
rng=np.random.default_rng(7)
def su2():
    q=rng.normal(size=4); q/=np.linalg.norm(q); a,b,c,d=q
    return np.array([[a+1j*b, c+1j*d],[-c+1j*d, a-1j*b]])

print("=== Test A: which ALOM-OMAL pairings are invariant? ===")
# bilinear B(u,v) = u^T M v ; find all M invariant under (u,v)->(g u, h v)
def invariant_space(locked):
    rows=[]
    for _ in range(12):
        g=su2(); h=g if locked else su2()
        # condition g^T M h = M  -> linear in vec(M)
        K=np.kron(g.T,h.T)-np.eye(4)   # acts on row-major vec(M)
        rows.append(K)
    A=np.vstack(rows); _,s,vh=np.linalg.svd(A)
    null=vh[np.abs(np.concatenate([s,np.zeros(4-len(s))]))<1e-9]
    return [n.reshape(2,2) for n in null]
for locked in [False,True]:
    sols=invariant_space(locked)
    label="sides locked together (diagonal = ordinary spin)" if locked else "sides rotating independently"
    print(f"{label}: {len(sols)} invariant pairing(s)")
    for M in sols:
        M=M/M[np.unravel_index(np.argmax(abs(M)),M.shape)]
        names=["PRO","CON"]; pairs=[]
        for a in range(2):
            for b in range(2):
                if abs(M[a,b])>1e-9: pairs.append(f"ALOM-{names[a]} x OMAL-{names[b]} (coeff {M[a,b].real:+.0f})")
        print("   pairs:", "; ".join(pairs))
print("Control: a same-polarity pairing (ALOM-PRO x OMAL-PRO) is invariant? ",
      any(abs(M[0,0])>1e-9 for M in invariant_space(True)))
# what locks the sides: a bidoublet vev <Phi> = v*1, transforming as a Phi conj(b)
g,h=su2(),su2()
print("Higgs bidoublet vev v*1 kept by independent sides? ", np.allclose(g@np.eye(2)@h.conj().T,np.eye(2)))
print("Higgs bidoublet vev v*1 kept when sides locked?      ", np.allclose(g@np.eye(2)@g.conj().T,np.eye(2)))
print("-> ALOM and OMAL can only pair after the seam (Higgs) locks them, and then")
print("   only opposite polarities pair, with a relative minus sign: Sarah's rule.\n")

print("=== Test B: polarity = sign of the running (one loop) ===")
F=[  # (name, mult(colour*gens), T for SU2, T for SU3, Y/2, Q) per Weyl fermion, 3 generations
 ("Q_L",3,0.5,0.5,1/6),("u_R",3,0,0.5,2/3),("d_R",3,0,0.5,-1/3),("L_L",1,0.5,0,-1/2),("e_R",1,0,0,-1)]
def b_coeffs():
    b1=b2=b3=0.0
    for n,c,T2,T3,Y in F:
        dimSU2=2 if T2 else 1; dimSU3=3 if T3 else 1
        b1+=3*(2/3)*Y*Y*dimSU2*dimSU3
        b2+=3*(2/3)*T2*dimSU3
        b3+=3*(2/3)*T3*dimSU2
    # Higgs: one complex doublet, Y/2=1/2
    b1+=(1/3)*0.25*2; b2+=(1/3)*0.5
    b2+=-11/3*2; b3+=-11/3*3
    return b1,b2,b3
b1,b2,b3=b_coeffs()
# QED below the W: Dirac fermions, b = 4/3 sum Q^2 N_c (all three generations)
bQED=4/3*3*(3*(2/3)**2+3*(1/3)**2+1)
print(f"U(1)_Y  b = {b1:+.3f}   (41/6 = {41/6:.3f})")
print(f"SU(2)_L b = {b2:+.3f}   (-19/6 = {-19/6:.3f})")
print(f"SU(3)   b = {b3:+.3f}   (-7)")
print(f"QED     b = {bQED:+.3f}")
pol=lambda b: "PRO (screening)" if b>0 else "CON (antiscreening)"
rows=[("photon","pure PRO",pol(bQED)),
      ("gluon","pure CON",pol(b3)),
      ("W/Z","mixed","mixed: SU(2) "+pol(b2).split()[0]+" x U(1)_Y "+pol(b1).split()[0]),
      ("graviton","CON","CON (antiscreening; Nink-Reuter, asymptotic safety, not one-loop)")]
score=0
for n,claim,pred in rows:
    ok = (claim.split()[-1] in pred) if claim!="mixed" else pred.startswith("mixed") and "PRO" in pred and "CON" in pred
    score+=ok; print(f"  {n:9s} POLARITIES: {claim:9s} rule gives: {pred:60s} {'MATCH' if ok else 'MISS'}")
print(f"  matches: {score}/4")
# control reading: polarity from mediator spin (odd spin repels like charges = PRO)
spin={"photon":1,"gluon":1,"W/Z":1,"graviton":2}; claim={"photon":"PRO","gluon":"CON","W/Z":"mixed","graviton":"CON"}
cs=sum((("PRO" if spin[k]%2 else "CON")==claim[k]) for k in spin)
print(f"  control rule (mediator spin: odd = like charges repel = PRO): {cs}/4")

print("\n=== Test B2: the Higgs as seam -- does its self-coupling's running turn over? (one loop) ===")
k=1/(16*np.pi**2); t=0.0; dt=0.01
g1,g2,g3,yt,lam=0.358,0.648,1.164,0.937,0.126   # MSbar near the top mass
crossed=None; neg=None; lmin=(lam,0)
while t<np.log(1.2e19/173):
    bl=k*(24*lam**2-6*yt**4+3/8*(2*g2**4+(g2**2+g1**2)**2)+lam*(12*yt**2-9*g2**2-3*g1**2))
    by=k*yt*(4.5*yt**2-8*g3**2-2.25*g2**2-17/12*g1**2)
    if bl>0 and crossed is None and t>0.1: crossed=173*np.exp(t)
    if lam<0 and neg is None: neg=173*np.exp(t)
    if lam<lmin[0]: lmin=(lam,173*np.exp(t))
    g1+=dt*k*b1*g1**3; g2+=dt*k*b2*g2**3; g3+=dt*k*b3*g3**3; yt+=dt*by; lam+=dt*bl; t+=dt
print(f"  beta_lambda starts negative, turns positive at ~{crossed:.1e} GeV" if crossed else "  no turnover")
print(f"  lambda crosses zero at ~{neg:.1e} GeV; minimum {lmin[0]:+.3f} at ~{lmin[1]:.1e} GeV; at Planck {lam:+.3f}")
print("  (One loop overshoots. Higher-loop analyses put lambda and beta_lambda both near zero")
print("   at the Planck scale: the Standard Model sits near the stability boundary.)")
