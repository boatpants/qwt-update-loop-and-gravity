"""Review 1: the ratio rule for the two shares (PPN beta, gamma, Nordtvedt eta) and the two-Weyl-qubit massive particle.
The lattice signature (update order) is in review_fixes2.py."""
import sympy as sp, numpy as np, itertools
L,M,rho=sp.symbols('Lambda M rho',positive=True)
print("1. Nonlinear load (beta). PPN: alpha^2 = 1 - 2U + 2 beta U^2 + ...")
rules={"linear: alpha^2 = 1 - 2L":1-2*L,
       "compounding: alpha = e^(-L)":sp.exp(-2*L),
       "ratio of two linear shares: alpha = (1 - L/2)/(1 + L/2)":((1-L/2)/(1+L/2))**2}
for k,a2 in rules.items():
    beta=sp.series(a2,L,0,3).removeO().coeff(L,2)/2
    zero=sp.solve(sp.Eq(a2,0),L)
    print(f"   {k:58s} beta = {beta}   horizon (alpha = 0) at load = {zero if zero else 'none'}")
print("   ratio rule, single mass, L = M/rho:", sp.simplify(((1-L/2)/(1+L/2)).subs(L,M/rho)), " = Schwarzschild isotropic lapse (G = c = 1)")
print("   numerator 1 - L/2 and denominator psi = 1 + L/2 are both LINEAR sums over particles (sum of m/2d each)")
print("   spatial factor psi^4 = 1 + 2L + ... -> gamma =", sp.series((1+L/2)**4,L,0,2).removeO().coeff(L,1)/2,
      "; Nordtvedt eta = 4 beta - gamma - 3 = 0")

print("\n2. Massive particle = two Weyl qubits coupled by mass")
I2=np.eye(2); s=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.diag([1,-1]).astype(complex)]
Z=np.zeros((2,2))
dirs=[np.block([[si,Z],[Z,-si]]) for si in s]          # each qubit moves by its own Pauli matrices
mass=np.block([[Z,I2],[I2,Z]])                          # mass couples left and right qubit
rng=np.random.default_rng(0)
for _ in range(3):
    k=rng.normal(size=3); k*=0.7/np.linalg.norm(k); m=0.4
    H=sum(ki*D for ki,D in zip(k,dirs))+m*mass
    print(f"   |k| = 0.70, m = 0.40: energies {np.round(np.linalg.eigvalsh(H),4)}   sqrt(k^2+m^2) = {np.sqrt(0.49+0.16):.4f}")
print("   (the count of matrices anticommuting with all three directions is in review_fixes2.py)")
