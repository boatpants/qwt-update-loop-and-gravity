"""GAP 3, part E: a walker on the web where alpha comes ONLY from the settled load (no 1/r, no G put in)."""
import numpy as np, scipy.sparse as sps
from scipy.sparse.linalg import expm_multiply
Lax=np.load('Lb_axis.npy')                       # settled load along an axis (ball of matter, radius 5)
k=0.1/(2*(Lax[10]-Lax[-1]))                      # coupling: sets the strength (plays the role of G)
Lam=lambda r: k*(np.interp(r,np.arange(len(Lax)),Lax)-Lax[-1])   # load relative to the far web
h=0.05; x=np.arange(6,60,h); N=len(x)
alpha=np.sqrt(1-2*Lam(x))
print(f"alpha from load: r=10 -> {np.sqrt(1-2*Lam(10)):.4f}, r=30 -> {np.sqrt(1-2*Lam(30)):.4f}, r=59 -> {np.sqrt(1-2*Lam(59)):.4f}")
m=4.0
sx=sps.csr_matrix([[0,1],[1,0]]); sz=sps.csr_matrix([[1,0],[0,-1]])
Dp=(sps.diags(np.ones(N-1),1)-sps.diags(np.ones(N-1),-1))/(2j*h)
A=sps.diags(alpha); H=(sps.kron(0.5*(A@Dp+Dp@A),sx)+sps.kron(A*m,sz)).tocsc()
X=sps.kron(sps.diags(x),sps.eye(2)).tocsc()
print("\nResting clocks tick at alpha(load)?")
for r0 in [12,20,40]:
    g=np.exp(-(x-r0)**2/(4*2.0**2)); p=np.kron(g,[1,0]).astype(complex); p/=np.linalg.norm(p)
    w=-np.angle(np.vdot(p,expm_multiply(-1j*H*0.3,p)))/0.3/m
    print(f"   r={r0}: clock {w:.4f}   alpha {np.sqrt(1-2*Lam(r0)):.4f}")
print("\nRelease at rest at r=30: speed vs budget conservation (alpha*gamma = alpha(30))")
r0=30; g=np.exp(-(x-r0)**2/(4*2.5**2)); p=np.kron(g,[1,0]).astype(complex); p/=np.linalg.norm(p)
ts=np.linspace(0,120,13); st=expm_multiply(-1j*H,p,start=0,stop=120,num=13,endpoint=True)
xs=np.array([np.real(np.vdot(s,X@s)) for s in st]); a0=np.sqrt(1-2*Lam(r0))
print("   t     r        speed(sim)  predicted")
for i in range(2,12,2):
    v=(xs[i-1]-xs[i+1])/(ts[i+1]-ts[i-1]); ax=np.sqrt(1-2*Lam(xs[i]))
    print(f"   {ts[i]:<5.0f} {xs[i]:6.2f}   {v:.4f}      {ax*np.sqrt(max(0,1-(ax/a0)**2)):.4f}")
