# "River" (Painleve-Gullstrand) form: flat space that flows inward at escape velocity v = sqrt(2GM/r).
# ds^2 = (1 - v^2) dt^2 - 2 v dt dr - dr^2 - r^2 dOmega^2   (c = 1, flat spatial slices)
import sympy as sp
t,r,M=sp.symbols('t r M',positive=True)
v=sp.sqrt(2*M/r)
# transform to Schwarzschild time: t = T - f(r), with f' = v/(1-v^2)
dT,dr=sp.symbols('dT dr')
dt = dT + v/(1-v**2)*dr
ds2 = (1-v**2)*dt**2 - 2*v*dt*dr - dr**2
schw = (1-2*M/r)*dT**2 - dr**2/(1-2*M/r)
print("river metric == Schwarzschild:", sp.simplify(sp.expand(ds2-schw))==0)
# light moving outward: (1-v^2)dt^2 - 2v dt dr - dr^2 = 0  ->  dr/dt = 1 - v (outward), -(1+v) (inward)
for x in [10, 4, 2, 1.5]:
    vv=float(sp.sqrt(2/sp.Float(x)))
    print(f"r = {x:>4} GM/c^2: flow {vv:.3f}c, outward light net speed {1-vv:+.3f}c, inward {-(1+vv):+.3f}c")
