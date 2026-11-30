"""
GAP 6: mass as information.
Definition: mass = a node's internal update rate (coin turn per Planck tick):  m = m_P * theta,  omega_int = m c^2 / hbar
Accumulated internal information after time t:  I = omega_int * t   (radians of internal phase)
Test: if this is mass, do walkers of different mass fall identically (equivalence principle) with no rule added?
"""
import numpy as np, scipy.sparse as sps
from scipy.sparse.linalg import expm_multiply
hbar=1.054571817e-34; c=2.99792458e8; mP=2.176434e-8; tP=5.391247e-44
for name,m in [("electron",9.1093837e-31),("proton",1.67262192e-27)]:
    w=m*c**2/hbar
    print(f"{name:8s}: internal rate {w:.3e} rad/s = {w/(2*np.pi):.3e} cycles/s; per Planck tick theta = {m/mP:.3e} rad; "
          f"accumulated over 13.8 Gyr: {w*13.8e9*3.156e7:.2e} rad")
print("\nUniversality of free fall: walkers of different mass released at rest, same place")
N=3000; h=0.25; x=np.arange(N)*h+60.0; rs=50.0; alpha=np.sqrt(1-rs/x)
sx=sps.csr_matrix([[0,1],[1,0]]); sz=sps.csr_matrix([[1,0],[0,-1]])
Dp=(sps.diags(np.ones(N-1),1)-sps.diags(np.ones(N-1),-1))/(2j*h); A=sps.diags(alpha)
X=sps.kron(sps.diags(x),sps.eye(2)).tocsc(); x0=300.0
res={}
for m in [0.5,1.0,2.0]:
    H=(sps.kron(0.5*(A@Dp+Dp@A),sx)+sps.kron(A*m,sz)).tocsc()
    g=np.exp(-(x-x0)**2/(4*12.0**2)); p=np.kron(g,[1,0]).astype(complex); p/=np.linalg.norm(p)
    st=expm_multiply(-1j*H,p,start=0,stop=600,num=4,endpoint=True)
    res[m]=[x0-np.real(np.vdot(s,X@s)) for s in st]
print("   t     drop m=0.5   drop m=1   drop m=2   Newton 1/2 g t^2")
for i,t in enumerate([0,200,400,600]):
    print(f"   {t:<5d} {res[0.5][i]:9.3f}  {res[1.0][i]:9.3f}  {res[2.0][i]:9.3f}   {0.5*rs/(2*x0**2)*t**2:9.3f}")
