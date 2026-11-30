"""Review 3, item 1: walker Hamiltonian with both shares.
Old (Sec. 5):  H = 1/2{alpha, H_W}                  -> massless speed c*alpha     (psi = 1)
New:           H = alpha m c^2 sz + 1/2{alpha/psi^2, c sx p}  -> massless speed c*alpha/psi^2
Isotropic radius rho, Lambda = GM/(c^2 rho) = rs/(2 rho); units c=1, lattice spacing 1."""
import numpy as np, scipy.sparse as sps
from scipy.sparse.linalg import expm_multiply
N, rs = 3000, 50.0
x = np.arange(N) + 100.0
Lam = rs/(2*x); alpha=(1-Lam/2)/(1+Lam/2); psi=1+Lam/2
sx=sps.csr_matrix([[0,1],[1,0]]); sz=sps.csr_matrix([[1,0],[0,-1]])
Dp=(sps.diags(np.ones(N-1),1)-sps.diags(np.ones(N-1),-1))/2j
def ham(F, m):
    Fd=sps.diags(F); return (sps.kron(0.5*(Fd@Dp+Dp@Fd),sx)+sps.kron(sps.diags(alpha*m),sz)).tocsc()
def packet(x0,m,k0=0.0,sig=25.0):
    g=np.exp(-(x-x0)**2/(4*sig**2)+1j*k0*x); p=np.sin(k0); E=np.sqrt(m**2+p**2)
    sp=np.array([E+m,p]) if m>0 else np.array([1.0,1.0]); sp/=np.linalg.norm(sp)
    v=np.kron(g,sp); return v/np.linalg.norm(v)
def pos(s): pr=np.abs(s.reshape(N,2))**2; return (pr.sum(1)*x).sum()/pr.sum()
F_old, F_new = alpha, alpha/psi**2
print("1. Massless walker, local coordinate speed (packet at x0, k0=0.3, short run)")
print("   x0    old sim  c*alpha   new sim  c*alpha/psi^2")
for x0 in [200,400,800]:
    row=[]
    for F in (F_old,F_new):
        H=ham(F,0.0); s0=packet(x0,0.0,0.3,sig=12); T=20.0
        s1=expm_multiply(-1j*H*T,s0); row.append((pos(s1)-pos(s0))/T/np.cos(0.3))
    a=(1-rs/(4*x0))/(1+rs/(4*x0)); ps=1+rs/(4*x0)
    print(f"   {x0:<5d} {row[0]:.4f}   {a:.4f}    {row[1]:.4f}   {a/ps**2:.4f}")
print("\n2. Fall from rest at x0=800 (m=0.5): old vs new vs Newton")
x0=800; g=rs/(2*x0**2)
st={}
for lab,F in (("old",F_old),("new",F_new)):
    st[lab]=expm_multiply(-1j*ham(F,0.5),packet(x0,0.5),start=0,stop=600,num=7,endpoint=True)
print("   t     old       new       Newton")
for i,t in enumerate(np.linspace(0,600,7)):
    print(f"   {t:<5.0f} {x0-pos(st['old'][i]):8.3f}  {x0-pos(st['new'][i]):8.3f}  {0.5*g*t**2:8.3f}")
print("\n3. Mass independence, new Hamiltonian (drop at t=1500 from x0=800)")
for m in [0.5,1.0,2.0]:
    s=expm_multiply(-1j*ham(F_new,m)*1500.0,packet(800,m)); print(f"   m={m}: drop {800-pos(s):.2f}")
print("\n4. Resting clock rate, new Hamiltonian")
for x0 in [300,1200]:
    s0=packet(x0,0.5); s1=expm_multiply(-1j*ham(F_new,0.5)*2.0,s0)
    w=-np.angle(np.vdot(s0,s1))/2.0; a=(1-rs/(4*x0))/(1+rs/(4*x0))
    print(f"   x0={x0}: {w/0.5:.5f}  vs alpha {a:.5f}")
