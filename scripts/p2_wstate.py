"""
P2: one-to-all entanglement is a legitimate quantum state.

Monogamy (Coffman, Kundu & Wootters 2000) limits how entanglement is shared, but does not forbid
every pair of N qubits being entangled at once. Koashi, Buzek & Imoto (2000) show the largest equal
pairwise concurrence is 2/N, reached by the W state (one excitation shared symmetrically).
Checks: pairwise concurrence of the N-qubit W state, and that it saturates the CKW monogamy bound.
"""
import numpy as np
def w_state(N):
    psi = np.zeros(2**N)
    for k in range(N): psi[1 << k] = 1
    return psi/np.sqrt(N)
def reduced_pair(psi, N, i, j):
    t = psi.reshape([2]*N)
    keep = [i, j]; rest = [k for k in range(N) if k not in keep]
    t = np.transpose(t, keep+rest).reshape(4, -1)
    return t @ t.conj().T
def concurrence(rho):
    sy = np.array([[0, -1j], [1j, 0]]); YY = np.kron(sy, sy)
    ev = np.sqrt(np.abs(np.sort(np.linalg.eigvals(rho @ YY @ rho.conj() @ YY).real)[::-1]))
    return max(0.0, ev[0]-ev[1]-ev[2]-ev[3])
def tangle_one_vs_rest(psi, N):
    t = psi.reshape(2, -1); r1 = t @ t.conj().T
    return 4*np.linalg.det(r1).real
print(" N   pair concurrence   2/N     sum of pair tangles   one-vs-rest tangle")
for N in [3, 4, 6, 8, 10]:
    psi = w_state(N)
    C = concurrence(reduced_pair(psi, N, 0, 1))
    pair_sum = (N-1)*C**2
    print(f"{N:2d}   {C:.6f}           {2/N:.6f}   {pair_sum:.6f}              {tangle_one_vs_rest(psi, N):.6f}")
print("Every pair is entangled; the share per pair falls as 2/N and the W state uses the whole monogamy budget.")
