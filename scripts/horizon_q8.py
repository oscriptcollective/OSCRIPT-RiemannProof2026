import numpy as np
N=64
F=np.fft.fftshift(np.fft.fft(np.fft.ifftshift(np.eye(N),axes=0),axis=0,norm='ortho'),axes=0)
P=np.roll(np.eye(N)[::-1],1,axis=0)
# orthonormal bases for the odd and even sheets
w,v=np.linalg.eigh(P); Bo=v[:,w<0]; Be=v[:,w>0]
Fo=Bo.conj().T@F@Bo; Fe=Be.conj().T@F@Be
print("horizon map F on odd sheet: F^2=-1:",np.allclose(Fo@Fo,-np.eye(len(Fo))),
      "| conj(F) = F^-1 = -F (complex conjugation reverses the quarter turn):",np.allclose(Fo.conj(),-Fo))
print("                on even sheet: F^2=+1:",np.allclose(Fe@Fe,np.eye(len(Fe))),"| conj(F) = F:",np.allclose(Fe.conj(),Fe))
# operators as (matrix, antiunitary flag); product rule for antiunitaries
def mul(a,b):
    A,ca=a; B,cb=b
    return (A@(B.conj() if ca else B), ca^cb)
def same(a,b): return a[1]==b[1] and np.allclose(a[0],b[0],atol=1e-8)
def closure(gens):
    G=list(gens)
    while True:
        new=[mul(x,y) for x in G for y in gens]
        add=[z for z in new if not any(same(z,g) for g in G)]
        uniq=[]
        for z in add:
            if not any(same(z,u) for u in uniq): uniq.append(z)
        if not uniq: return G
        G+=uniq
def order(x,ident):
    y=x
    for k in range(1,17):
        if same(y,ident): return k
        y=mul(y,x)
def report(name,gens,dim):
    I=(np.eye(dim),False); G=closure(gens)
    ords=sorted(order(g,I) for g in G)
    kind={(1,2,2,2,2,2,4,4):"D4 (dihedral: the square's symmetry, no triad)",(1,2,4,4,4,4,4,4):"Q8 (the quaternion triad i,j,k)"}.get(tuple(ords),"other")
    print(f"  {name}: {len(G)} elements, element orders {ords} -> {kind}")
# spin-1/2 on the sphere: the triad's tethered half-turn about y is i*sigma_y (a real matrix [[0,1],[-1,0]])
iSy=np.array([[0,1],[-1,0]],complex)
d=len(Fo)
print("\nODD sheet + CPT mirror:")
report("scalar field (boson): CPT = conjugation, T^2=+1 ",[(Fo,False),(np.eye(d),True)],d)
Tf=np.kron(np.eye(d),iSy)
print("  fermion: T = (tethered half-turn on sphere)xconj, T^2 =",np.round(mul((Tf,True),(Tf,True))[0][0,0].real,6))
report("spin-1/2 field (fermion): CPT includes half-turn ",[(np.kron(Fo,np.eye(2)),False),(Tf,True)],2*d)
de=len(Fe)
print("EVEN sheet + CPT mirror:")
report("scalar field (boson)                          ",[(Fe,False),(np.eye(de),True)],de)
report("spin-1/2 field (fermion)                      ",[(np.kron(Fe,np.eye(2)),False),(np.kron(np.eye(de),iSy),True)],2*de)
