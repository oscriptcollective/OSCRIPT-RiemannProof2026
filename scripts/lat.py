import numpy as np, mpmath as mp
mp.mp.dps=15
R=400
def reps(form):
    c=np.zeros(R*R+1,int)
    for a in range(-R,R+1):
        for b in range(-R,R+1):
            n=form(a,b)
            if 0<n<=R*R//4: c[n]+=1
    return c
sq=reps(lambda a,b:a*a+b*b); hx=reps(lambda a,b:a*a+a*b+b*b)
N=R*R//4
chi4=lambda d:[0,1,0,-1][d%4]; chi3=lambda d:[0,1,-1][d%3]
ok_sq=all(sq[n]==4*sum(chi4(d) for d in range(1,n+1) if n%d==0) for n in range(1,3000))
ok_hx=all(hx[n]==6*sum(chi3(d) for d in range(1,n+1) if n%d==0) for n in range(1,3000))
print("square lattice counts = 4*sum chi_-4(d):",ok_sq,"| hexagonal = 6*sum chi_-3(d):",ok_hx)
s=3
for name,c,q,k in [("square",sq,4,4),("hexagonal",hx,3,6)]:
    lhs=sum(c[n]/n**s for n in range(1,N+1))
    ch={3:[0,1,-1],4:[0,1,0,-1]}[q]
    L=mp.power(q,-s)*mp.fsum(ch[a]*mp.zeta(s,mp.mpf(a)/q) for a in range(1,q))
    print(f"{name}: lattice sum {lhs:.8f}  vs  {k}*zeta(3)*L(3,chi_-{q}) = {float(k*mp.zeta(s)*L):.8f}")
