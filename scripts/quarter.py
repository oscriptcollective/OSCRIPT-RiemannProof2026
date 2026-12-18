import itertools, numpy as np
# --- Part 1: the horizon's map. In->out at the horizon is a Fourier transform (paper Eq. 20).
N=256; x=(np.arange(N)-N//2)*np.sqrt(2*np.pi/N)
F=np.exp(-1j*np.outer(x,x))*np.sqrt(1/N)*np.sqrt(2*np.pi/N)*np.sqrt(N/(2*np.pi))  # unitary DFT on symmetric grid
F=np.fft.fftshift(np.fft.fft(np.fft.ifftshift(np.eye(N),axes=0),axis=0,norm="ortho"),axes=0)
P=np.eye(N)[::-1]; P=np.roll(P,1,axis=0)    # parity x -> -x on the grid
F2=F@F
print("Horizon map F (Fourier): F^2 == parity flip:",np.allclose(F2,P,atol=1e-9)," F^4 == identity:",np.allclose(F2@F2,np.eye(N),atol=1e-9))
print("  eigenvalues of F:",sorted(set(np.round(np.linalg.eigvals(F),6)),key=lambda z:np.angle(z)))
# Oscillator full turn: exp(-i 2pi (n+1/2)) = -1 for every level n  -> the metaplectic sign
print("  full 360-degree phase-space turn on levels n=0..5:",[complex(np.round(np.exp(-1j*2*np.pi*(n+0.5)),6)) for n in range(6)])
# --- Part 2: Sarah's ring of four triads, alternating majorities
n=4; sols=[]
for bits in itertools.product([1,-1],repeat=2*n):
    j=bits[:n]; f=bits[n:]; m=[j[k]+f[k]+j[(k+1)%n] for k in range(n)]
    if any(abs(v)==3 for v in m): continue
    if all(m[k]!=m[(k+1)%n] for k in range(n)): sols.append(bits)
def rot(b):  # turn the ring by one triad (a quarter turn of the ring)
    j=b[:n]; f=b[n:]; return tuple(j[1:]+j[:1]+f[1:]+f[:1])
def flip(b): return tuple(-v for v in b)
idx={s:i for i,s in enumerate(sols)}
print("\nRing of 4 triads: the",len(sols),"alternating configurations")
for s in sols:
    j=s[:n]; f=s[n:]; maj=['P' if (j[k]+f[k]+j[(k+1)%n])>0 else 'C' for k in range(n)]
    print("  joints",["P" if v>0 else "C" for v in j]," free",["P" if v>0 else "C" for v in f]," majorities",maj)
R=[idx[rot(s)] for s in sols]; R2=[R[R[i]] for i in range(len(sols))]; Fl=[idx[flip(s)] for s in sols]
print("quarter turn of ring R acts as:",R)
print("R^2 (half turn)          :",R2)
print("global PRO<->CON flip    :",Fl)
print("R^2 == PRO/CON flip ?",R2==Fl,"| R == flip ?",R==Fl,"| R^4 == identity ?",[R[R[R[R[i]]]] for i in range(4)]==list(range(4)))
