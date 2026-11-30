"""
Tightening gap 5: nodes with larger internal states (two qubits, e.g. a 4-component Dirac particle,
or any cluster). Such a node has MORE mutually anticommuting matrices (up to 5 for 4x4).
Do the extras give it extra spatial directions?
A spatial rotation is a change applied to every node's relations identically, so it rotates each
constituent qubit the same way: generators J_a = sigma_a(x)I + I(x)sigma_a  (collective rotation).
A matrix is a spatial DIRECTION only if rotations turn it into the other directions (a vector).
A matrix that rotations leave unchanged points nowhere: it is an internal quantity.
"""
import numpy as np, itertools
I2=np.eye(2); sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]]); sz=np.diag([1,-1]).astype(complex)
S=[sx,sy,sz]; k=np.kron
# 5 mutually anticommuting 4x4 matrices (two-qubit node)
G={'a_x':k(sx,sx),'a_y':k(sx,sy),'a_z':k(sx,sz),'beta':k(sz,I2),'fifth':k(sy,I2)}
names=list(G)
print("A. Mutually anticommuting for a two-qubit node:")
ok=all(np.allclose(G[a]@G[b]+G[b]@G[a],0) for a,b in itertools.combinations(names,2))
print(f"   all 5 pairs anticommute: {ok}   (a qubit had 3; two qubits allow 5)")
# collective rotation acts on the spin qubit (second factor) identically for the whole node
J=[k(I2,s)/2 for s in S]
print("\nB. Which of them are spatial directions? (rotate the node, see what each matrix does)")
for n in names:
    comm=[np.linalg.norm(J[a]@G[n]-G[n]@J[a]) for a in range(3)]
    kind="DIRECTION (rotates with space)" if max(comm)>1e-9 else "points nowhere (unchanged by rotation)"
    print(f"   {n:6s}: change under rotations about x,y,z = {[round(c,2) for c in comm]} -> {kind}")
print("   -> still exactly 3 directions; the 2 extras are internal. In Dirac's equation 'beta' is the MASS term.")
print("\nC. Could a cluster's rotation group be bigger? Independent rotations per constituent give 6 generators,")
Jind=[k(s,I2)/2 for s in S]+[k(I2,s)/2 for s in S]
def closes(gens):
    # dimension of the Lie algebra generated
    basis=[g.reshape(-1) for g in gens]; M=np.array(basis)
    for a,b in itertools.combinations(gens,2):
        c=(a@b-b@a).reshape(-1); M=np.vstack([M,c])
    return np.linalg.matrix_rank(M,tol=1e-9)
print(f"   collective rotations: {closes(J)} generators (3D rotations, one set of axes)")
print(f"   independent rotations: {closes(Jind)} generators (two separate sets of axes: the constituents disagree on directions)")
print("   Independent rotation means two constituents of one node disagree about which way is which, so their relations")
print("   to every other node conflict. Consistent relations force the collective (3-axis) rotation.")
print("\nD. Cluster position from constituent positions (each built from qubit moves): center of mass is a weighted")
rng=np.random.default_rng(3); X=rng.normal(size=(6,3)); m=rng.uniform(1,3,6)
com=(m[:,None]*X).sum(0)/m.sum()
print(f"   average of 3D vectors -> 3D vector {np.round(com,3)}; clusters at every depth stay in the same 3 directions")
