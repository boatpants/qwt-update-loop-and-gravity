"""Review 3, item 4: reconcile Sec. 7 Yukawa ranges with range = l/sqrt(eps*N).
Checks: box size, fit window, the mean-subtraction term, and lattice dispersion."""
import numpy as np, scipy.sparse as sps
from scipy.sparse.linalg import cg, LinearOperator
def run(n, epsNs, meansub=True):
    c0=n//2; m=n-2; N=m**3
    e=np.ones(m); T=sps.diags([-e[:-1],2*e,-e[:-1]],[-1,0,1]); I=sps.eye(m)
    Lap=(sps.kron(sps.kron(T,I),I)+sps.kron(sps.kron(I,T),I)+sps.kron(sps.kron(I,I),T)).tocsr()
    src=np.zeros((m,m,m)); src[c0-1,c0-1,c0-1]=1.0; src=src.ravel()
    out={}
    for k in [0.0]+epsNs:
        if meansub: mv=lambda x,k=k: Lap@x + k*(x-x.mean())
        else:       mv=lambda x,k=k: Lap@x + k*x
        x,_=cg(LinearOperator((N,N),matvec=mv),src,rtol=1e-12,maxiter=50000)
        out[k]=x.reshape(m,m,m)[c0-1:,c0-1,c0-1]
    return out
def rng(sol,base,r1,r2):
    return (r2-r1)/np.log((sol[r1]/base[r1])/(sol[r2]/base[r2]))
if __name__=="__main__":
    for k in [1e-2,1e-1]:
        mu=np.sqrt(k); kap=np.arccosh(1+k/2)   # 1D lattice decay along an axis, first estimate
        print(f"eps*N={k}: continuum range 1/mu={1/mu:.2f}; lattice-axis 1/kappa={1/kap:.2f}")
    print()
    for n in [65,129]:
        for ms in [True,False]:
            s=run(n,[1e-2,1e-1],ms)
            for k in [1e-2,1e-1]:
                vals=[rng(s[k],s[0.0],a,b) for a,b in [(4,12),(2,6),(3,8)]]
                print(f"box {n-2}^3 meansub={ms!s:5}: eps*N={k}: range fit r4-12 {vals[0]:.2f}, r2-6 {vals[1]:.2f}, r3-8 {vals[2]:.2f}")
