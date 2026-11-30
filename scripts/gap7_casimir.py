"""
GAP 7: Casimir force from particle-to-particle relations (no field modes).
 A. Sum the pairwise relation between every particle in one plate and every particle in the other
    (Casimir-Polder: U = -(23/4pi) hbar c a1 a2 / r^7, a = how strongly a particle's internal state responds).
    Compare with the full Lifshitz theory (which is written only in terms of material response) in the dilute limit.
 B. Material dependence: real materials vs ideal plates.
 C. Repulsion: gold / bromobenzene / silica (Munday, Capasso & Parsegian 2009) vs gold / vacuum / silica.
 D. Turn the particles' response down toward zero: force vanishes (Jaffe 2005).
"""
import numpy as np
from scipy.integrate import quad
hbar=1.054571817e-34; c=2.99792458e8; eV=1.602176634e-19/hbar   # rad/s per eV
def lifshitz_E(d,e1,e2,e3=lambda x:1.0):
    """zero-temperature energy per area; e_i(xi) = permittivity at imaginary frequency"""
    def inner(xi):
        E1,E2,E3=e1(xi),e2(xi),e3(xi)
        def f(q):            # q = kappa3 (decay rate in the gap)
            k2=q*q-E3*xi*xi/c**2
            if k2<0: return 0.0
            k1=np.sqrt(k2+E1*xi*xi/c**2); k2b=np.sqrt(k2+E2*xi*xi/c**2)
            rTE1=(q-k1)/(q+k1); rTE2=(q-k2b)/(q+k2b)
            rTM1=(E1*q-E3*k1)/(E1*q+E3*k1); rTM2=(E2*q-E3*k2b)/(E2*q+E3*k2b)
            ex=np.exp(-2*q*d)
            return q*(np.log1p(-rTE1*rTE2*ex)+np.log1p(-rTM1*rTM2*ex))
        qmin=np.sqrt(E3)*xi/c
        return quad(f,qmin,qmin+40/d,limit=200)[0]
    u=lambda t: inner(np.exp(t))*np.exp(t)          # integrate xi on a log scale
    return hbar/(4*np.pi**2)*quad(u,np.log(1e10),np.log(1e19),limit=300)[0]
def pressure(d,*eps):
    h=d*1e-3; return -(lifshitz_E(d+h,*eps)-lifshitz_E(d-h,*eps))/(2*h)
ideal=lambda d: -np.pi**2*hbar*c/(240*d**4)
print("check: near-perfect conductors reproduce Casimir's ideal-plate result")
big=lambda x:1e9
for d in [100e-9,1e-6]:
    print(f"   d={d*1e9:6.0f} nm   Lifshitz {pressure(d,big,big):.4e} Pa   ideal {ideal(d):.4e} Pa")

print("\nA. Particle-to-particle sum vs full theory (dilute plates, eps = 1 + delta)")
for delta in [1e-3,1e-2]:
    eps=lambda x,dl=delta: 1+dl
    for d in [50e-9,500e-9]:
        full=lifshitz_E(d,eps,eps)
        pair=-23*hbar*c*delta**2/(1920*np.pi**2*d**3)      # = sum of Casimir-Polder over all particle pairs, 4 pi N a = delta
        print(f"   delta={delta:g}, d={d*1e9:4.0f} nm: pairwise sum / full theory = {pair/full:.4f}")
d1,d2=100e-9,200e-9; eps=lambda x:1.01
print(f"   distance dependence: E(100nm)/E(200nm) = {lifshitz_E(d1,eps,eps)/lifshitz_E(d2,eps,eps):.3f}  (1/d^3 energy -> 1/d^4 force gives 8.000)")

gold=lambda x: 1+(9.0*eV)**2/(x*(x+0.035*eV))
silica=lambda x: 1+1.098/(1+(x/(13.4*eV))**2)
silicon=lambda x: 1+10.67/(1+(x/(4.34*eV))**2)
bromo=lambda x: 1+1.43/(1+(x/(6.3*eV))**2)          # rough single-oscillator model
print("\nB. Material dependence at 100 nm (fraction of the ideal-plate force)")
for name,a,b in [("gold-gold",gold,gold),("silicon-silicon",silicon,silicon),("gold-silica",gold,silica),("silica-silica",silica,silica)]:
    print(f"   {name:16s}: {pressure(100e-9,a,b)/ideal(100e-9):.3f}")

print("\nC. Sign of the force (negative = attraction, positive = repulsion), plates gold and silica")
for d in [20e-9,50e-9,100e-9,200e-9]:
    pv=pressure(d,gold,silica); pb=pressure(d,gold,silica,bromo)
    print(f"   d={d*1e9:4.0f} nm   gap = vacuum: {pv:+.3e} Pa   gap = bromobenzene: {pb:+.3e} Pa {'REPULSIVE' if pb>0 else ''}")

print("\nD. Turn every particle's response down by a factor s (eps-1 -> s(eps-1)), silicon-silicon at 100 nm")
for s in [1,0.1,0.01,0.001]:
    g=lambda x,s=s: 1+s*(silicon(x)-1)
    f=pressure(100e-9,g,g); print(f"   s={s:<6g} force = {f:.3e} Pa   force / s^2 = {f/s**2:.3e}")
