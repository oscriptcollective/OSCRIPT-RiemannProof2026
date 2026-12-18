import numpy as np, itertools, sympy as sp
np.set_printoptions(suppress=True)
# ---------- 1. The triad's three axes (POLARITIES Part 4: three pairs of opposite tetrahedron edges)
V=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]],float)   # regular tetrahedron
pairs=[((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2))]
axes=[]
for (a,b),(c,d) in pairs:
    m1=(V[a]+V[b])/2; m2=(V[c]+V[d])/2; ax=m1-m2; axes.append(ax/np.linalg.norm(ax))
axes=np.array(axes); print("triad axes (opposite-edge midlines):\n",axes.round(3)," mutually perpendicular:",np.allclose(axes@axes.T,np.eye(3)))
def R(ax,th):
    ax=ax/np.linalg.norm(ax); K=np.array([[0,-ax[2],ax[1]],[ax[2],0,-ax[0]],[-ax[1],ax[0],0]])
    return np.eye(3)+np.sin(th)*K+(1-np.cos(th))*K@K
# classical half-turns about the triad axes
X,Y,Z=[R(a,np.pi) for a in axes]
print("CLASSICAL half-turns: X^2=1:",np.allclose(X@X,np.eye(3))," XY=YX (commute):",np.allclose(X@Y,Y@X),"  -> Klein four-group V4")
# ---------- 2. Track the turn CONTINUOUSLY (the tether). Lift a path in rotation space to its covering space S^3
#     by continuity only: at each small step pick the covering point nearest the previous one. No sign is chosen.
def rot_to_q(M):          # the two covering points over a rotation (q and -q); return one
    w=np.sqrt(max(0,1+np.trace(M)))/2
    if w>1e-6: return np.array([w,(M[2,1]-M[1,2])/(4*w),(M[0,2]-M[2,0])/(4*w),(M[1,0]-M[0,1])/(4*w)])
    x=np.sqrt(max(0,1+M[0,0]-M[1,1]-M[2,2]))/2; y=np.sqrt(max(0,1-M[0,0]+M[1,1]-M[2,2]))/2; z=np.sqrt(max(0,1-M[0,0]-M[1,1]+M[2,2]))/2
    # fix relative signs from off-diagonals
    if x>1e-6: y=np.copysign(y,M[0,1]+M[1,0]); z=np.copysign(z,M[0,2]+M[2,0])
    elif y>1e-6: z=np.copysign(z,M[1,2]+M[2,1])
    return np.array([0,x,y,z])
def lift(path_mats,q0=np.array([1.,0,0,0])):
    q=q0.copy()
    for M in path_mats:
        c=rot_to_q(M); q = c if np.dot(c,q)>=0 else -c
    return q
def turn(ax,total,n=4000): return [R(ax,total*t) for t in np.linspace(0,1,n)]
def qmul(a,b):
    w1,x1,y1,z1=a; w2,x2,y2,z2=b
    return np.array([w1*w2-x1*x2-y1*y2-z1*z2, w1*x2+x1*w2+y1*z2-z1*y2, w1*y2-x1*z2+y1*w2+z1*x2, w1*z2+x1*y2-y1*x2+z1*w2])
qx,qy,qz=[lift(turn(a,np.pi)) for a in axes]
print("\nTETHERED (continuously tracked) half-turns:")
print("  qX*qX =",qmul(qx,qx).round(6),"  (=-1: one round trip comes home inverted)")
print("  qX*qY =",qmul(qx,qy).round(6)," qY*qX =",qmul(qy,qx).round(6),"  anticommute:",np.allclose(qmul(qx,qy),-qmul(qy,qx)))
for k,a in [("360 deg",2*np.pi),("720 deg",4*np.pi)]:
    print(f"  full {k} turn about a triad axis, tracked continuously -> covering point {lift(turn(axes[0],a)).round(6)}")
# ---------- 3. Does the dilation horizon's symmetry group SL(2,R) contain the full quaternion triad (Q8)?
a,b,c,d=sp.symbols('a b c d',real=True)
A=sp.Matrix([[0,-1],[1,0]]); B=sp.Matrix([[a,b],[c,d]])
eqs=list((B*B+sp.eye(2)))+list(A*B+B*A)+[a*d-b*c-1]
print("\nSL(2,R): second anticommuting quarter-turn B (B^2=-1, AB=-BA, det 1) real solutions:",sp.solve(eqs,[a,b,c,d],dict=True))
# ---------- 4. 2T = the 24 unit Hurwitz quaternions; maps 2:1 onto the tetrahedral group T
units=[np.array(u,float) for u in itertools.product([0,1,-1],repeat=4) if sum(x*x for x in u)==1]
units+= [np.array(u)/2 for u in itertools.product([1,-1],repeat=4)]
print("\nHurwitz units:",len(units),
      " closed under multiplication:",all(any(np.allclose(qmul(p,q),r) for r in units) for p in units for q in units))
def q_to_rot(q):
    w,x,y,z=q; return np.array([[1-2*(y*y+z*z),2*(x*y-z*w),2*(x*z+y*w)],[2*(x*y+z*w),1-2*(x*x+z*z),2*(y*z-x*w)],[2*(x*z-y*w),2*(y*z+x*w),1-2*(x*x+y*y)]])
rots=[];[rots.append(M) for M in map(q_to_rot,units) if not any(np.allclose(M,N) for N in rots)]
std=np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]],float)
pres=all(all(any(np.allclose(M@v,w) for w in std) for v in std) for M in rots)
print("distinct rotations:",len(rots)," each maps the tetrahedron to itself:",pres,"  -> 24 -> 12 is POLARITIES Step 2 (2T over T)")
# ---------- 5. Lattice spectra of the three most symmetric lattices (counts of points of norm n)
N=400
def count(form_pts):
    c=np.zeros(N+1,int)
    for nrm in form_pts:
        if 0<nrm<=N: c[nrm]+=1
    return c
R2=6; pts=[]
L=int(np.sqrt(N))+2
hur=count([sum(x*x for x in v) for v in itertools.product(range(-L,L+1),repeat=4)]+
          [int(round(sum(x*x for x in v))) for v in itertools.product(np.arange(-L,L+1)+0.5,repeat=4)])
sig_odd=lambda n:sum(d for d in range(1,n+1) if n%d==0 and d%2)
print("\nHurwitz (2T) lattice: #points of norm n == 24*sum(odd divisors of n) for all n<=400:",
      all(hur[n]==24*sig_odd(n) for n in range(1,N+1)))
