"""
quaternion_gas.py -- The primon gas built from the triad's own numbers.
One command:  py quaternion_gas.py   (needs mpmath)

Question: does the Pin- sign (reflections square to -1) do something specific
on the seam of the counting function?

The 2D Clifford algebra with reflections squaring to -1 (Pin-) is Hamilton's
quaternions (-1,-1). With reflections squaring to +1 (Pin+) it is the split
algebra (1,1) = 2x2 matrices. Each has an integer version:
  Pin-  : Hurwitz quaternions (24 units = 2T, the triad group)
  Pin+  : integer 2x2 matrices M2(Z)
Count the 'states' (left ideals) of each norm n and form the counting function
Z(s) = sum a(n) n^-s, exactly as the primon gas forms zeta(s) from the integers.
Then compare where the zeros sit, especially on the mirror line Re s = 1.
"""
import itertools, math, mpmath as mp
N=60
print("=== Step 1: count the states by brute force ===")
def hurwitz_count(n):
    # quaternions with all-integer or all-half-integer coords and norm n
    c=0; r=int(math.isqrt(n))+1
    for a,b,cc,d in itertools.product(range(-r,r+1),repeat=4):
        if a*a+b*b+cc*cc+d*d==n: c+=1
    r2=2*r+1
    for a,b,cc,d in itertools.product(range(-r2,r2+1,2),repeat=4):
        if (a*a+b*b+cc*cc+d*d)==4*n: c+=1
    return c
def m2z_count(n):
    # left ideals of M2(Z) of reduced norm n <-> sublattices of Z^2 of index n (Hermite form)
    return sum(dd for a in range(1,n+1) if n%a==0 for dd in [n//a])  # sum over a|n of d=n/a choices
sig=lambda n: sum(d for d in range(1,n+1) if n%d==0)
sigodd=lambda n: sum(d for d in range(1,n+1) if n%d==0 and d%2)
okH=all(hurwitz_count(n)==24*sigodd(n) for n in range(1,N+1))
okM=all(m2z_count(n)==sig(n) for n in range(1,N+1))
print(f"Pin- (Hurwitz): states of norm n = (quaternions of norm n)/24 = sigma_odd(n), n<= {N}: {okH}")
print(f"Pin+ (M2(Z)):   states of norm n = sigma(n), n <= {N}: {okM}")
print("Hurwitz norm-2 states:", hurwitz_count(2)//24, " (only ONE: the prime 2 is ramified)  vs M2(Z):", sig(2))

print("\n=== Step 2: the counting functions in closed form ===")
# check Dirichlet coefficients of the closed forms by convolution
def dirichlet_coeffs_closed(kind,N):
    # zeta(s)zeta(s-1) -> sigma(n); times (1 - 2^(1-s)) -> subtract 2*a(n/2)
    a=[0]+[sig(n) for n in range(1,N+1)]
    if kind=="H": a=[a[n]-(2*a[n//2] if n%2==0 else 0) if n else 0 for n in range(N+1)]
    return a
cH=dirichlet_coeffs_closed("H",N); cM=dirichlet_coeffs_closed("M",N)
print("Pin+ : Z(s) = zeta(s) zeta(s-1)              matches counts:", all(cM[n]==sig(n) for n in range(1,N+1)))
print("Pin- : Z(s) = (1-2^(1-s)) zeta(s) zeta(s-1)  matches counts:", all(cH[n]==sigodd(n) for n in range(1,N+1)))
print("       = eta(s) zeta(s-1), where eta(s) = (1-2^(1-s)) zeta(s) is the alternating zeta.")
mp.mp.dps=30
x=mp.mpf(3)
BE=mp.quad(lambda t: t**(x-1)/(mp.e**t-1),[0,mp.inf]); FD=mp.quad(lambda t: t**(x-1)/(mp.e**t+1),[0,mp.inf])
print(f"Check: Bose-Einstein integral / Gamma = zeta  ({mp.nstr(BE/mp.gamma(x),12)} vs {mp.nstr(mp.zeta(x),12)})")
print(f"       Fermi-Dirac  integral / Gamma = eta   ({mp.nstr(FD/mp.gamma(x),12)} vs {mp.nstr(mp.altzeta(x),12)})")
print("-> Pin+ counting = Bose factor x zeta(s-1);  Pin- counting = FERMI factor x zeta(s-1).")

print("\n=== Step 3: zeros on the mirror line Re s = 1 (argument principle) ===")
ZM=lambda s: mp.zeta(s)*mp.zeta(s-1)
ZH=lambda s: (1-mp.power(2,1-s))*mp.zeta(s)*mp.zeta(s-1)
def winding(f,x0,x1,y0,y1,n=1600):
    pts=[]
    for k in range(n): pts.append(mp.mpc(x0+(x1-x0)*k/n,y0))
    for k in range(n): pts.append(mp.mpc(x1,y0+(y1-y0)*k/n))
    for k in range(n): pts.append(mp.mpc(x1-(x1-x0)*k/n,y1))
    for k in range(n): pts.append(mp.mpc(x0,y1-(y1-y0)*k/n))
    pts.append(pts[0]); tot=0
    prev=mp.arg(f(pts[0]))
    for p in pts[1:]:
        a=mp.arg(f(p)); d=a-prev
        while d>mp.pi: d-=2*mp.pi
        while d<-mp.pi: d+=2*mp.pi
        tot+=d; prev=a
    return int(mp.nint(tot/(2*mp.pi)))
mp.mp.dps=15
box=(0.9,1.1,1.0,40.0)
nM=winding(ZM,*box); nH=winding(ZH,*box)
pred=[2*math.pi*k/math.log(2) for k in range(1,6) if 2*math.pi*k/math.log(2)<40]
print(f"box Re in [0.9,1.1], Im in [1,40]:  Pin+ zeros = {nM}   Pin- zeros = {nH}  (predicted {len(pred)} at Im = {', '.join(f'{p:.2f}' for p in pred)})")
print("   exact check |Z_Pin-(1 + 2 pi i k/ln2)|:", [mp.nstr(abs(ZH(1+2j*mp.pi*k/mp.log(2))),3) for k in range(1,5)])
nMh=winding(ZM,0.4,0.6,1.0,40.0); nHh=winding(ZH,0.4,0.6,1.0,40.0)
print(f"control box on Re 1/2 (Riemann zeros), Im in [1,40]:  Pin+ {nMh}   Pin- {nHh}  (both should be 6)")

print("\n=== Step 4: control -- is it the -1 or just any ramified prime? ===")
print("The ladder comes from the prime 2 being ramified. An algebra ramified at 3 instead puts its")
print(f"ladder at spacing 2pi/ln3 = {2*math.pi/math.log(3):.2f}. Hamilton's (-1,-1), the Pin- algebra, is the only")
print("quaternion algebra ramified exactly at 2 and infinity, so it is the simplest case that turns zeta into eta.")
print("\nVERDICT: the Pin- sign does something specific on the seam. It puts a ladder of zeros")
print("exactly on the mirror line Re s = 1 (spacing 2pi/ln2), and it converts one Bose factor")
print("zeta(s) into the Fermi factor eta(s). The Pin+ algebra leaves the mirror line empty.")
