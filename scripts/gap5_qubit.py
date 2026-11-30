"""
GAP 5 (particle form): why do relations fit together as 3D distances?
Idea: a node's walk state is a qubit (two-component coin, as in every walk so far). A walker moves
along a direction only through a matrix that acts on its coin; independent directions need
matrices that mutually ANTICOMMUTE (otherwise motions in different directions mix and cancel).
  A. How many mutually anticommuting 2x2 directions exist?  (search numerically)
  B. 3D qubit walk: is motion isotropic, omega = |k| (light-like, same in every direction)?
  C. Try a 4th direction: does it become a real new direction or collapse onto the other three?
  D. Consequence for relations: positions from 3 directions make every 5 particles satisfy
     the Cayley-Menger condition (distances consistent in 3D); arbitrary relations do not.
"""
import numpy as np
from scipy.optimize import minimize
from scipy.linalg import expm
rng=np.random.default_rng(0)
sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]]); sz=np.array([[1,0],[0,-1]],complex)
P=[sx,sy,sz]
print("A. Most mutually anticommuting directions for a qubit coin")
def herm(v): return sum(v[k]*P[k] for k in range(3))        # traceless Hermitian 2x2
def cost(x,n):
    M=[herm(x[3*i:3*i+3]) for i in range(n)]
    c=sum(np.linalg.norm(M[i]@M[j]+M[j]@M[i])**2 for i in range(n) for j in range(i+1,n))
    c+=sum((np.linalg.norm(m)**2-2)**2 for m in M)            # keep each direction non-trivial
    return c
for n in [2,3,4,5]:
    best=min(minimize(cost,rng.normal(size=3*n),args=(n,),method='BFGS').fun for _ in range(20))
    print(f"   {n} directions: best achievable anticommutation error = {best:.2e}" + ("   (possible)" if best<1e-8 else "   (impossible)"))

print("\nB. 3D qubit walk, one step = shift along x, then y, then z (each steered by its own Pauli matrix)")
def U(kvec, mats):
    out=np.eye(2,dtype=complex)
    for k,M in zip(kvec,mats): out=expm(-1j*k*M)@out
    return out
def omega(kvec,mats):
    ev=np.linalg.eigvals(U(kvec,mats)); return abs(np.angle(ev)).max()
for name,d in [("along x",[1,0,0]),("along z",[0,0,1]),("diagonal",[1,1,1]),("random",rng.normal(size=3))]:
    d=np.array(d,float); d/=np.linalg.norm(d); k=0.02
    print(f"   {name:9s}: omega/|k| = {omega(k*d,P)/k:.5f}")

print("\nC. Add a 4th direction. Best a qubit can do is some combination n.sigma of the three:")
n4=rng.normal(size=3); n4/=np.linalg.norm(n4); M4=herm(n4)
mats4=P+[M4]
k=0.02; d=np.concatenate([-n4,[1.0]]); d/=np.linalg.norm(d)
print(f"   4D momentum pointing along (-n, 1): omega/|k| = {omega(k*d,mats4)/k:.5f}   <- no motion at all")
print(f"   4D momentum along a real axis:       omega/|k| = {omega(k*np.array([1,0,0,0.]),mats4)/k:.5f}")
print("   -> the 4th direction is a copy of a combination of x, y, z: still only 3 independent directions")

print("\nD. Do relations fit together as 3D distances? (Cayley-Menger determinant for 5 particles; 0 = consistent)")
def cm(D):
    n=len(D); M=np.ones((n+1,n+1)); M[0,0]=0; M[1:,1:]=D**2; return np.linalg.det(M)
X=rng.normal(size=(5,3)); D3=np.linalg.norm(X[:,None]-X[None],axis=2)
R=rng.uniform(0.5,2,size=(5,5)); R=(R+R.T)/2; np.fill_diagonal(R,0)
X4=rng.normal(size=(5,4)); D4=np.linalg.norm(X4[:,None]-X4[None],axis=2)
print(f"   positions from 3 directions: {cm(D3):+.2e}")
print(f"   positions from 4 directions: {cm(D4):+.2e}")
print(f"   arbitrary relation strengths: {cm(R):+.2e}")
