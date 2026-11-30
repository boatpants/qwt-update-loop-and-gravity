"""
Mercury perihelion in a FLAT web. Clock (stay) share = alpha(rho), hop (move) share = alpha^2,
rho = flat web distance. Implied line element: ds^2 = A dt^2 - B (drho^2 + rho^2 dphi^2),
with A = alpha^2 and light speed sqrt(A/B) = alpha^2  ->  B = 1/alpha^2.
Orbit integrated exactly (40-digit precision), not with a textbook formula.
"""
import mpmath as mp
mp.mp.dps = 40
GM_c2 = mp.mpf('1476.625')                 # Sun, metres
a, e = mp.mpf('5.79092e10'), mp.mpf('0.205630')
per_century = mp.mpf(36525)/mp.mpf('87.9691')
r1, r2 = a*(1-e), a*(1+e)
M = GM_c2

def precession(A, B):
    # turning points: E^2/A - L^2/(B r^2) = 1 at r1 and r2  -> solve for E^2, L^2
    m = mp.matrix([[1/A(r1), -1/(B(r1)*r1**2)], [1/A(r2), -1/(B(r2)*r2**2)]])
    E2, L2 = mp.lu_solve(m, mp.matrix([1, 1]))
    L = mp.sqrt(L2)
    def integrand(chi):
        r = (r1+r2)/2 - (r2-r1)/2*mp.cos(chi); dr = (r2-r1)/2*mp.sin(chi)
        rdot2 = (E2/A(r) - 1)/B(r) - L2/(B(r)**2*r**2)
        return (L/(B(r)*r**2))/mp.sqrt(abs(rdot2))*dr
    dphi = 2*mp.quad(integrand, [0, mp.pi/2, mp.pi]) - 2*mp.pi
    return dphi*per_century*mp.mpf(206264.806)

cands = {
 "GR (Schwarzschild, for reference)":
    (lambda r: ((1-M/(2*r))/(1+M/(2*r)))**2, lambda r: (1+M/(2*r))**4),
 "QWT-1: alpha = sqrt(1 - rs/rho)  [what the sim used]":
    (lambda r: 1-2*M/r, lambda r: 1/(1-2*M/r)),
 "QWT-2: alpha = (1-M/2rho)/(1+M/2rho)":
    (lambda r: ((1-M/(2*r))/(1+M/(2*r)))**2, lambda r: ((1+M/(2*r))/(1-M/(2*r)))**2),
 "QWT-3: alpha = exp(-GM/(rho c^2))  [compounding]":
    (lambda r: mp.e**(-2*M/r), lambda r: mp.e**(2*M/r)),
}
for name,(A,B) in cands.items():
    print(f"{name:55s} {float(precession(A,B)):7.2f} arcsec/century")
print("observed (after planetary perturbations removed):           42.98 +/- 0.04")

# light bending for each (should all be 1.75 since move share = alpha^2 to first order)
import sympy as sp
U=sp.symbols('U')
print("\nPPN parameters (gamma: light bending, beta: perihelion; GR = 1, 1)")
for name,a2 in [("QWT-1",1-2*U),("QWT-2",((1-U/2)/(1+U/2))**2),("QWT-3",sp.exp(-2*U))]:
    s=sp.series(a2,U,0,3).removeO()
    beta=sp.Rational(1,2)*s.coeff(U,2); gam=sp.series(1/a2,U,0,2).removeO().coeff(U,1)/2
    print(f"  {name}: gamma = {gam}, beta = {beta}")
