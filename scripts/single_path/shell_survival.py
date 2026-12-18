"""
Shell survival: one 1/log law in primes and in forces, and where mass comes from.
One command:  py shell_survival.py   (needs: numpy sympy)

Idea under test: a small survival factor at every logarithmic "shell" of scale,
compounded, gives a 1/log law. Write t = ln(scale) ("log-time").
   primes:          density ~ C / t          -> 1/density grows linearly in t, slope 1/C
   strong force:    alpha_s ~ 2pi / (b t')   -> 1/alpha_s grows linearly in t, slope b/2pi
When such a line is followed back to where 1/(strength) reaches zero, the running
"closes": for the strong force that is the scale Lambda where mass is made.
"""
import math, random
import numpy as np
from sympy import isprime, primerange

random.seed(144)
out = []
def say(s=""):
    print(s); out.append(s)
EULER = 0.5772156649015329

# ---------- 1. primes: survival over prime shells (Mertens) ----------
say("1. PRIMES: SURVIVAL COMPOUNDED OVER SHELLS")
ps = list(primerange(2, 10**7))
prod, j = 1.0, 0
for X in (10**3, 10**4, 10**5, 10**6, 10**7):
    while j < len(ps) and ps[j] <= X:
        prod *= 1 - 1 / ps[j]; j += 1
    say(f"  survive every prime up to {X:>9,}: {prod:.6f}   e^-gamma / ln x = {math.exp(-EULER)/math.log(X):.6f}")
say("  Each prime removes a share 1/p; compounded, the survivors thin as 1/ln x (Mertens, 1874).")

# ---------- 2. 1/density is a straight line in log-time ----------
say("\n2. 1/DENSITY AGAINST LOG-TIME t = ln(size)")
def sample_density(f, digits, W=20000):
    start = 10 ** digits
    hits, logs = 0, []
    for _ in range(W):
        n = random.randrange(start, start + start // 100)
        v = f(n); logs.append(math.log(v))
        hits += isprime(v)
    return hits / W, float(np.mean(logs))
for name, f, digs in [("all numbers", lambda n: n, (6, 12, 24, 48)),
                      ("olindromic residue n^2-n+1", lambda n: n*n - n + 1, (3, 6, 12, 24))]:
    ts, inv = [], []
    for d in digs:
        rho, t = sample_density(f, d)
        ts.append(t); inv.append(1 / rho)
    slope, icpt = np.polyfit(ts, inv, 1)
    say(f"  {name:28s}: 1/density = {icpt:+.2f} + {slope:.3f} t   -> constant C = 1/slope = {1/slope:.2f}")
say("  Both are straight lines in log-time. The slope is each system's shell constant.")

# ---------- 3. the strong force ----------
say("\n3. THE STRONG FORCE: THE SAME LAW, AND WHERE IT CLOSES")
aZ, MZ = 0.1180, 91.1876          # PDG world average and Z mass (GeV)
mb, mc, mt = 4.18, 1.27, 172.6   # quark masses (GeV) used as flavour thresholds
def b0(nf): return 11 - 2 * nf / 3
def inv_alpha(mu):
    """one-loop running of 1/alpha_s from MZ, matching at quark thresholds"""
    ia = 1 / aZ
    if mu >= MZ:
        if mu <= mt: return ia + b0(5) / (2 * math.pi) * math.log(mu / MZ)
        ia += b0(5) / (2 * math.pi) * math.log(mt / MZ)
        return ia + b0(6) / (2 * math.pi) * math.log(mu / mt)
    ia -= b0(5) / (2 * math.pi) * math.log(MZ / max(mu, mb))
    if mu >= mb: return ia
    ia -= b0(4) / (2 * math.pi) * math.log(mb / max(mu, mc))
    if mu >= mc: return ia
    return ia - b0(3) / (2 * math.pi) * math.log(mc / mu)
for mu in (2.0, 5.0, 10.0, 91.19, 1000.0, 1e16):
    say(f"  at {mu:10.3g} GeV: alpha_s = {1/inv_alpha(mu):.4f}   (1/alpha_s = {inv_alpha(mu):6.2f})")
say(f"  slope of 1/alpha_s per unit of ln(energy), 5 flavours: b/2pi = {b0(5)/(2*math.pi):.3f}  (b = 11 - 2nf/3 = {b0(5):.3f})")
say("  The constant b counts what the field carries: gluons add 11 (antiscreening), each quark flavour removes 2/3.")
# closing scale with 3 light flavours
ia_c = inv_alpha(mc)
Lam3 = mc * math.exp(-2 * math.pi * ia_c / b0(3))
say(f"  Followed down with 3 light flavours, 1/alpha_s reaches zero at Lambda = {Lam3*1000:.0f} MeV (one-loop).")
say(f"  Proton mass 938 MeV = {0.938/Lam3:.1f} x Lambda.  Mass appears where the logarithmic running closes.")
say("  (One-loop is approximate: two-loop running gives the standard Lambda of about 330 MeV for 3 flavours.)")

# ---------- 4. the other direction ----------
say("\n4. SCREENING CLOSES THE OTHER WAY")
a0, me = 1 / 137.036, 0.000511
L_landau = me * math.exp(3 * math.pi / (2 * a0))
say(f"  Electromagnetism screens (b < 0): 1/alpha falls as energy rises and would reach zero far ABOVE,")
say(f"  at about 10^{math.log10(L_landau):.0f} GeV with the electron alone (the Landau pole): never reached, beyond any physical scale.")
say("  Antiscreening (CON in OSCRIPT's polarity) closes downward and makes mass; screening (PRO) closes upward, out of reach.")

# ---------- 5. the scale-building formula ----------
say("\n5. THE SCALE-BUILDING FORMULA")
say("  If strength g runs as  dg/dt = -b g^2  with t = ln(scale), then  1/g(t) = 1/g0 + b (t - t0),")
say("  and the scale where 1/g reaches zero is   M = mu0 * exp( -1 / (b * g0) ).")
say("  For QCD (g = alpha_s / 2pi):              Lambda = mu * exp( -2pi / (b * alpha_s(mu)) ).")
for g0 in (0.10, 0.118, 0.13):
    L = MZ * math.exp(-2 * math.pi / (b0(5) * g0))
    say(f"  alpha_s(MZ) = {g0:.3f} -> Lambda(5 flavours, one-loop) = {L*1000:6.1f} MeV")
say("  A 10% change in the coupling moves the mass scale by a factor of about 2-3: mass is exponentially")
say("  sensitive to the shell constant and the starting strength, which is why a small coupling can make")
say("  a scale 19 decades below the Planck mass.")

open("shell_survival_results.txt", "w").write("\n".join(out))
print("\nSaved: shell_survival_results.txt")
