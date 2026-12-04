"""
What sets the lattice's preferred axes, and what the dispersion signature looks like once that is known.
Lattice units (l_P = 1, c = 1).

1. The time-symmetric qubit walk's light speed: omega(k n) = k (1 + c(n) k^2) at small k. c(n) depends on the
   direction n relative to the walk's own axes (the coin's three Pauli matrices): zero along an axis, -1/18 along a
   body diagonal (review_fixes2.py).
2. Can any relation register those axes? Relations are the summed walk amplitude (P9); at distance r, 4 pi r G is
   compared along an axis, a face diagonal and a body diagonal. If they agree, no relation, and so by P3 no distance
   or geometry, records the lattice's orientation: the axes belong to each walker's coin, not to space.
3. Then nothing ties one photon's axes to another's or to directions on the sky, and the signature is the average
   of c(n) over orientations, with a spread from photon to photon.
"""
import numpy as np
from scipy.linalg import expm
from scipy.special import ive
from scipy.integrate import quad

sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1, -1]).astype(complex)
def c_of(n, k=0.004):
    kx, ky, kz = k*np.asarray(n)
    U = expm(-1j*kx/2*sx) @ expm(-1j*ky/2*sy) @ expm(-1j*kz*sz) @ expm(-1j*ky/2*sy) @ expm(-1j*kx/2*sx)
    w = np.abs(np.angle(np.linalg.eigvals(U))).max()
    return (w/k - 1)/k**2

print("1. Light-speed correction c(n) in omega = k(1 + c k^2), by direction:")
for name, n in [("axis", (0, 0, 1)), ("face diagonal", (1/np.sqrt(2), 1/np.sqrt(2), 0)),
                ("body diagonal", (1/np.sqrt(3),)*3)]:
    print(f"   {name:14s}: c = {c_of(n):+.5f}")
print(f"   (-1/18 = {-1/18:+.5f})")

rng = np.random.default_rng(5)
v = rng.normal(size=(4000, 3)); v /= np.linalg.norm(v, axis=1)[:, None]
cs = np.array([c_of(n) for n in v])
print(f"\n   over random orientations: mean c = {cs.mean():+.5f}, spread (std) {cs.std():.5f}, range {cs.min():+.5f} to {cs.max():+.5f}")

def G(*nvec):
    f = lambda t: np.prod([ive(abs(k), 2*t) for k in nvec])
    return quad(f, 0, 50, limit=400)[0] + quad(f, 50, np.inf, limit=400)[0]
print("\n2. Do relations register the axes? 4 pi r G at r ~ 16 (axis, face diagonal, body diagonal):")
vals = [4*np.pi*16*G(16, 0, 0), 4*np.pi*np.sqrt(2)*11*G(11, 11, 0), 4*np.pi*np.sqrt(3)*9*G(9, 9, 9)]
print("   " + ", ".join(f"{x:.4f}" for x in vals) + f"   (spread {max(vals)-min(vals):.4f})")
print("   Relations are isotropic at large r, so no relation, distance or geometry records an orientation: the axes")
print("   are each walker's own coin basis, and nothing in the loop aligns one walker's basis with another's.")

print("\n3. The signature then refers to no direction on the sky. Each photon carries its own axes, so arrival-time")
print(f"   delays scale with the orientation average, mean c = {cs.mean():+.5f} ({cs.mean()/(-1/18):.2f} of the body-diagonal value),")
print(f"   (-1/30 = {-1/30:+.5f}), with a photon-to-photon spread of std {cs.std():.4f}. The scale E_QG,2 grows as |c|^(-1/2), so it is")
print(f"   {np.sqrt((1/18)/abs(cs.mean())):.2f} times the body-diagonal estimate.")
