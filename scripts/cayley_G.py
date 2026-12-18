import numpy as np, itertools
def qmul(a,b):
    w1,x1,y1,z1=a; w2,x2,y2,z2=b
    return (w1*w2-x1*x2-y1*y2-z1*z2, w1*x2+x1*w2+y1*z2-z1*y2, w1*y2-x1*z2+y1*w2+z1*x2, w1*z2+x1*y2-y1*x2+z1*w2)
units=[u for u in itertools.product([0,1,-1],repeat=4) if sum(x*x for x in u)==1]+[tuple(x/2 for x in u) for u in itertools.product([1,-1],repeat=4)]
units=[tuple(float(x) for x in u) for u in units]
key=lambda q: tuple(round(x,6) for x in q)
uidx={key(u):i for i,u in enumerate(units)}
perms=list(itertools.permutations(range(3)))
pidx={p:i for i,p in enumerate(perms)}
pmul=lambda p,q: tuple(p[q[i]] for i in range(3))
G=[(u,p) for u in units for p in perms]; gidx={(key(u),p):i for i,(u,p) in enumerate(G)}
print("|G| = |2T x S3| =",len(G))
def cayley(gens):
    A=np.zeros((len(G),len(G)))
    for i,(u,p) in enumerate(G):
        for (gu,gp) in gens:
            A[i,gidx[(key(qmul(u,gu)),pmul(p,gp))]]+=1
    return A
e=(1.,0,0,0); ident=(0,1,2)
I_,J_,K_=(0,1.,0,0),(0,0,1.,0),(0,0,0,1.)
neg=lambda q: tuple(-x for x in q)
om=(.5,.5,.5,.5); omi=(.5,-.5,-.5,-.5)
trans=[(1,0,2),(0,2,1),(2,1,0)]
sets={
 "triad half-turns +-i,+-j,+-k  +  threefold w,w^-1  +  3 transpositions":
   [(q,ident) for q in [I_,neg(I_),J_,neg(J_),K_,neg(K_),om,omi]]+[(e,t) for t in trans],
 "threefold w,w^-1 + i,-i + transpositions":
   [(q,ident) for q in [om,omi,I_,neg(I_)]]+[(e,t) for t in trans],
 "diagonal: (w,(012)) and inverse, (i,(01)),(-i,(01))":
   [(om,(1,2,0)),(omi,(2,0,1)),(I_,(1,0,2)),(neg(I_),(1,0,2))],
}
for name,gens in sets.items():
    A=cayley(gens); assert np.allclose(A,A.T)
    ev=np.sort(np.linalg.eigvalsh(A))[::-1]; d=int(round(ev[0])); b=2*np.sqrt(d-1)
    ncomp=int(np.sum(np.abs(ev-d)<1e-8))
    nt=ev[ncomp:]; bip=np.abs(ev[-1]+d)<1e-8
    off=2*int(np.sum(np.abs(nt)>b+1e-8))-(2 if bip else 0)
    print(f"\n{name}\n  degree {d}, connected: {ncomp==1}, Ramanujan bound {b:.3f}, largest non-trivial |lambda| {np.max(np.abs(nt[:-1] if bip else nt)):.3f}")
    print(f"  non-trivial off-circle Ihara poles: {off}   -> {'RAMANUJAN (graph RH holds)' if off==0 else 'not Ramanujan'}")
# compare: random Cayley graphs of G with same degree

print("\n--- random degree-4 generating sets {g, g^-1, h, h^-1}: how often is the graph Ramanujan? ---")
def inv(x):
    u,p=x; ui=(u[0],-u[1],-u[2],-u[3]); pi=tuple(sorted(range(3),key=lambda i:p[i]))
    return (ui,pi)
rng=np.random.default_rng(5); ram=conn=0; tries=0; best=[]
while conn<3000 and tries<20000:
    tries+=1
    g=G[rng.integers(144)]; h=G[rng.integers(144)]
    gens=[g,inv(g),h,inv(h)]
    A=cayley(gens); ev=np.sort(np.linalg.eigvalsh(A))[::-1]
    if np.sum(np.abs(ev-ev[0])<1e-8)!=1 or abs(ev[0]-4)>1e-8: continue
    conn+=1; nt=ev[1:]
    if abs(nt[-1]+4)<1e-8: nt=nt[:-1]
    if np.max(np.abs(nt))<=2*np.sqrt(3)+1e-9: ram+=1; best.append((g,h))
print(f"G = 2T x S3 : {ram}/{conn} connected degree-4 Cayley graphs are Ramanujan ({100*ram/conn:.1f}%)")
n=144; jj=np.arange(n); rc=rr=0
for _ in range(3000):
    a,b=rng.integers(1,144,2)
    from math import gcd
    if gcd(gcd(int(a),int(b)),n)!=1 or a in (b,n-b) or 2*a%n==0 or 2*b%n==0: continue
    rc+=1; l=2*np.cos(2*np.pi*a*jj/n)+2*np.cos(2*np.pi*b*jj/n)
    nt=l[1:]; nt=nt[np.abs(nt+4)>1e-8]
    if np.max(np.abs(nt))<=2*np.sqrt(3)+1e-9: rr+=1
print(f"Z/144 (the cyclic clock): {rr}/{rc} connected degree-4 circulants are Ramanujan ({100*rr/max(rc,1):.1f}%)")
if best:
    g,h=best[0]; print("example Ramanujan generators on G:",g,h)
