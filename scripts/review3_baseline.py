"""Review 3, item 2: a uniform baseline L0 under the ratio rule P5.
Local clock and ruler ratios relative to far away (load L0 there), expanded in the matter load lam."""
import sympy as sp
L0,lam=sp.symbols('L0 lam',positive=True)
al=lambda L:(1-L/2)/(1+L/2); ps=lambda L:1+L/2
a2=sp.series((al(L0+lam)/al(L0))**2,lam,0,3).removeO()
p4=sp.series((ps(L0+lam)/ps(L0))**4,lam,0,2).removeO()
Geff=sp.simplify(-a2.coeff(lam,1)/2)          # alpha^2 = 1 - 2 Geff*lam + ...
gam =sp.simplify(p4.coeff(lam,1)/2/Geff)       # psi^4 = 1 + 2 gamma Geff lam
beta=sp.simplify(a2.coeff(lam,2)/(2*Geff**2))  # alpha^2 = ... + 2 beta (Geff lam)^2
print("G_eff/G =",sp.factor(Geff)); print("gamma   =",sp.factor(gam)); print("beta    =",sp.factor(beta))
print("Cassini |gamma-1|<2.3e-5  ->  L0 <",sp.N(2*2.3e-5,3))
