import numpy as np, itertools
from scipy.linalg import expm
I2=np.eye(2); sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]]); sz=np.diag([1,-1]).astype(complex)
P=[I2,sx,sy,sz]; Z=np.zeros((2,2))
print("2. Massive particle = two Weyl qubits coupled by mass")
dirs=[np.block([[s,Z],[Z,-s]]) for s in (sx,sy,sz)]
basis=[np.kron(a,b) for a in P for b in P]                       # 16 Hermitian basis matrices
A=np.array([np.concatenate([(D@E+E@D).ravel() for D in dirs]) for E in basis]).T
A=np.vstack([A.real,A.imag]); _,sv,vt=np.linalg.svd(A); null=vt[np.sum(sv>1e-9):]
print(f"   matrices anticommuting with all three qubit-built directions: {len(null)}")
for v in null:
    S=sum(c*E for c,E in zip(v,basis)); S/=np.abs(S).max()
    rot=[np.linalg.norm(np.kron(I2,s)@S-S@np.kron(I2,s)) for s in (sx,sy,sz)]
    print(f"     block-diagonal (acts within one qubit): {np.abs(S[:2,:2]).max()+np.abs(S[2:,2:]).max():.1e};"
          f" changes under rotation: {max(rot):.1e}  -> couples the two qubits, points nowhere: a mass term")

print("\n3. Lattice signature: deviation of the walk's speed of light from c vs momentum k (3D qubit walk, diagonal direction)")
def omega(U): return np.abs(np.angle(np.linalg.eigvals(U))).max()
d=np.ones(3)/np.sqrt(3)
print("   k        one-way ordered step     time-symmetric step")
res={}
for k in [0.04,0.02,0.01,0.005]:
    kx,ky,kz=k*d
    Uo=expm(-1j*kz*sz)@expm(-1j*ky*sy)@expm(-1j*kx*sx)
    Us=expm(-1j*kx/2*sx)@expm(-1j*ky/2*sy)@expm(-1j*kz*sz)@expm(-1j*ky/2*sy)@expm(-1j*kx/2*sx)
    do=omega(Uo)/k-1; ds=omega(Us)/k-1; res[k]=(do,ds)
    print(f"   {k:<7} {do:+.3e}               {ds:+.3e}")
ks=sorted(res); 
po=np.polyfit(np.log(ks),np.log([abs(res[k][0]) for k in ks]),1)[0]
ps=np.polyfit(np.log(ks),np.log([abs(res[k][1]) for k in ks]),1)[0]
print(f"   deviation grows as k^{po:.2f} (one-way)  vs  k^{ps:.2f} (time-symmetric)")
