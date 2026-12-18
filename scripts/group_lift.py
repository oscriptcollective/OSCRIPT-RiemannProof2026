import itertools, numpy as np
from collections import Counter
def qmul(a,b):
    w1,x1,y1,z1=a; w2,x2,y2,z2=b
    return (w1*w2-x1*x2-y1*y2-z1*z2, w1*x2+x1*w2+y1*z2-z1*y2, w1*y2-x1*z2+y1*w2+z1*x2, w1*z2+x1*y2-y1*x2+z1*w2)
K=lambda q: tuple(round(float(x),6)+0.0 for x in q)
U=[K(u) for u in itertools.product([0,1,-1],repeat=4) if sum(x*x for x in u)==1]+[K(tuple(x/2 for x in u)) for u in itertools.product([1,-1],repeat=4)]
qinv=lambda q:(q[0],-q[1],-q[2],-q[3])
P=list(itertools.permutations(range(3))); pm=lambda p,q: tuple(p[q[i]] for i in range(3)); pinv=lambda p: tuple(sorted(range(3),key=lambda i:p[i]))
G=[(u,p) for u in U for p in P]
mul=lambda a,b:(K(qmul(a[0],b[0])),pm(a[1],b[1])); inv=lambda a:(K(qinv(a[0])),pinv(a[1]))
E=(K((1,0,0,0)),(0,1,2))
def order(g):
    x=g;k=1
    while x!=E: x=mul(x,g);k+=1
    return k
center=[z for z in G if all(mul(z,g)==mul(g,z) for g in G)]
inv2=[g for g in G if order(g)==2]
print("center of G:",center)
print("involutions in G:",len(inv2),"| central involutions:",[z for z in center if z!=E],"  <- the seam: unique central element of order 2")
print("element orders in G:",dict(sorted(Counter(order(g) for g in G).items())),"  (none coprime to 6 except the identity)")
# 2T alone: conjugacy classes, real vs non-real
def classes(Gr,m):
    seen=set(); cl=[]
    for g in Gr:
        if g in seen: continue
        c={m(m(h,g),inv_h) for h in Gr for inv_h in [None]} if False else None
        c=set()
        for h in Gr:
            hi=Kinv(h); c.add(m(m(h,g),hi))
        seen|=c; cl.append(c)
    return cl
T2=U; Kinv=lambda q:K(qinv(q)); m2=lambda a,b:K(qmul(a,b))
cls=classes(T2,m2)
o2=lambda q: next(k for k in range(1,13) if _pow(q,k)==K((1,0,0,0)))
def _pow(q,k):
    x=K((1,0,0,0))
    for _ in range(k): x=m2(x,q)
    return x
print("\n2T: number of conjugacy classes:",len(cls))
real_cnt=0
for c in cls:
    g=next(iter(c)); real= Kinv(g) in c; real_cnt+=real
    print(f"   class size {len(c):2d}, element order {o2(g)}, real (contains its inverse): {real}")
print(" real classes:",real_cnt,"-> real-valued irreps:",real_cnt," complex-conjugate irrep pairs:",(len(cls)-real_cnt)//2)
sq1=sum(1 for q in T2 if m2(q,q)==K((1,0,0,0)))
print(" #solutions of g^2=1 in 2T:",sq1," = sum of FS-indicator x dim; with irreps 1,(1w,1w2),(2w,2w2),2,3 this is 1 + 3 - 2 = 2 -> the self-mirror 2-dim (spinor) irrep is QUATERNIONIC")
# conjugation by the threefold element cycles the triad axes
w=K((.5,.5,.5,.5)); I_,J_,Kk=K((0,1,0,0)),K((0,0,1,0)),K((0,0,0,1))
cyc=lambda q: m2(m2(w,q),Kinv(w))
print("\nconjugation by w=(1+i+j+k)/2:  i ->",cyc(I_),"  j ->",cyc(J_),"  k ->",cyc(Kk),"  (cycles the triad), fixes -1:",cyc(K((-1,0,0,0)))==K((-1,0,0,0)))
print("number of conjugacy classes of G = 2T x S3:",len(cls)*3)
