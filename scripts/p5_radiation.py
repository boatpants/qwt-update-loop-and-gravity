"""
Cross-check for P5's coefficient: does orbital decay fix the same number that light bending fixes?

General linear read: psi = 1 + a L, alpha*psi = 1 - (1-a) L. Light bending and Cassini need a = 1/2 (gamma = 2a = 1).
Sec. 7 writes the quadrupole coefficient as (1/32 pi) x 2^2 x (8 pi/5). Here each factor is fixed WITHOUT radiation data:
  1/32 pi  : energy per unit relation change, from STATICS: (1/32 pi) Int grad h1 . grad h2 x 2, with the clock-share
             change h00 = 2L (independent of a, since alpha ~ 1 - L only fixes G), must equal the Newtonian
             interaction energy m1 m2 / d.
  8 pi/5   : the transverse part summed over directions (geometry).
  2 -> 4a  : the move share's response per unit load (psi^4 ~ 1 + 4aL), carried by an outgoing relation change.
             The transverse change lives in the move share; the clock share is a scalar and has no transverse part.
So P(a) = (1/32 pi)(4a)^2(8 pi/5) = 4a^2/5. Binary pulsars then measure a with no reference to light.
Units G = c = 1.
"""
import numpy as np
from scipy.integrate import dblquad

# ---------- A. 1/32 pi from statics
d, m1, m2 = 1.0, 1.0, 1.0
def integrand(z, rho):            # axisymmetric: masses on the z axis at z = 0 and z = d
    r1 = np.hypot(rho, z); r2 = np.hypot(rho, z-d)
    g1 = -np.array([rho, z])/r1**3; g2 = -np.array([rho, z-d])/r2**3      # grad(1/r)
    return np.dot(g1, g2)*2*np.pi*rho
I = 0.0
for (zlo, zhi) in [(-60, -1), (-1, 0), (0, 0.5), (0.5, 1), (1, 2), (2, 61)]:
    for (rlo, rhi) in [(0, 0.5), (0.5, 2), (2, 60)]:
        I += dblquad(integrand, rlo, rhi, zlo, zhi, epsabs=1e-10, epsrel=1e-8)[0]
tail = 4*np.pi/60                 # far field beyond the box: both gradients ~ 1/r^2, Int ~ 4 pi / R
I += tail
h_factor = 2*2                    # h00 = 2L for each mass: product of the two factors of 2
E = (1/(32*np.pi))*2*h_factor*m1*m2*I
print("A. Energy per unit relation change from statics (clock share only, h00 = 2L)")
print(f"   Int grad(1/r1).grad(1/r2) d^3x = {I:.4f}   (4 pi / d = {4*np.pi:.4f})")
print(f"   (1/32 pi) x 2 x (2 m1/r1)(2 m2/r2) cross term = {E:.4f}   (Newtonian m1 m2 / d = 1.0000)")

# ---------- B. direction sum
rng = np.random.default_rng(1)
A = rng.normal(size=(3, 3)); A = A+A.T; A -= np.trace(A)/3*np.eye(3)
th = np.linspace(0, np.pi, 400); ph = np.linspace(0, 2*np.pi, 200, endpoint=False)
tot = 0.0
for t in th:
    for p_ in ph:
        n = np.array([np.sin(t)*np.cos(p_), np.sin(t)*np.sin(p_), np.cos(t)])
        P = np.eye(3)-np.outer(n, n); B = P@A@P; ATT = B-0.5*P*np.trace(B)
        tot += np.sum(ATT*ATT)*np.sin(t)
ang = tot*(th[1]-th[0])*(ph[1]-ph[0])/np.sum(A*A)
print(f"\nB. Transverse part summed over directions = {ang:.4f}   (8 pi/5 = {8*np.pi/5:.4f})")

# ---------- C. power for the general linear read
print("\nC. Quadrupole coefficient P(a) = (1/32 pi)(4a)^2 (8 pi/5); GR value 1/5")
for a in [0.0, 0.25, 0.5, 0.75]:
    coef = (1/(32*np.pi))*(4*a)**2*ang
    print(f"   a = {a:<5} gamma = {2*a:<4}  hop pacing alpha^{1+2*a:<4}  coefficient {coef:.4f}  decay / GR = {coef/0.2:.4f}")

# ---------- D. what the pulsars say about a, independently of light
print("\nD. a from orbital decay (decay / GR = 4a^2), vs a from Cassini (gamma = 2a)")
data = [("Hulse-Taylor, Weisberg & Huang 2016", 0.9983, 0.0016),
        ("Double Pulsar, Kramer et al. 2021", 0.999963, 0.000063)]
for name, r, s in data:
    a = 0.5*np.sqrt(r); sa = 0.25*s/np.sqrt(r)
    print(f"   {name:38s} a = {a:.6f} +/- {sa:.6f}")
print(f"   {'Cassini, Bertotti et al. 2003':38s} a = {0.5:.6f} +/- {0.5*2.3e-5:.6f}")
