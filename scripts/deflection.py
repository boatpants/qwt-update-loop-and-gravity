# Light deflection by the Sun in a FLAT web where the hop ("move") rate is beta(r) = alpha(r)^p.
# Ray optics in flat space: n = 1/beta; deflection = integral of grad_perp(ln n) along the straight path.
import numpy as np
from scipy.integrate import quad
G,M,c,R = 6.67430e-11,1.98892e30,2.99792458e8,6.957e8
rs = 2*G*M/c**2; b = R
def deflect(p):
    # ln n = -(p/2) ln(1 - rs/r);  d(ln n)/dr = -(p/2) (rs/r^2)/(1 - rs/r)
    f = lambda u: (p/2)*(rs/(b*b*np.cosh(u)**2))/(1-rs/(b*np.cosh(u))) * (1/np.cosh(u)) * b*np.cosh(u)
    # path z = b sinh(u): r = b cosh u, dz = b cosh u du, perp component = b/r
    return 2*quad(f,0,50)[0]*206264.806
print(f"move share = alpha   (hops slowed same as clocks): {deflect(1):.3f} arcsec")
print(f"move share = alpha^2 (hops slowed twice as much):  {deflect(2):.3f} arcsec")
print("observed: 1.75 arcsec")
