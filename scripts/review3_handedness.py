"""Review 3: which 4x4 mass couplings survive for two qubits of same vs opposite handedness.
Directions D_a = diag(s_a, h*s_a) with h=+1 (same) or -1 (opposite). Count Hermitian M
(off-diagonal coupling form [[0,B],[B^dag,0]] plus any diagonal blocks) with {M, D_a} = 0 for all a."""
import numpy as np, itertools
s=[np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]])]
I2=np.eye(2); Z=np.zeros((2,2))
basis=[]
for i,j in itertools.product(range(4),repeat=2):
    E=np.zeros((4,4),complex); E[i,j]=1; basis.append(E)
for h,name in [(+1,"same handedness"),(-1,"opposite handedness")]:
    D=[np.block([[sa,Z],[Z,h*sa]]) for sa in s]
    A=np.array([np.concatenate([(E@Da+Da@E).ravel() for Da in D]) for E in basis]).T
    sv=np.linalg.svd(A,compute_uv=False); null=sum(sv<1e-10)
    print(f"{name}: independent anticommuting 4x4 matrices = {null}")
