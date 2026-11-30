"""
GAP 9, derivation. Build the two-body relation from QWT pieces already established, then compare with GR.
Units G = c = 1. One relation per pair, strength m1 m2 / r.
 (i)  each particle's budget: -m sqrt(alpha^2 - (1+2U) v^2) with alpha^2 = 1 - 2U + 2U^2   (#1, #4, #5: beta = gamma = 1)
 (ii) relation carries the source's velocity: clock share (2U) + move share (2U) mix under motion -> -4 U v1.v2   (#2, #4)
 (iii) time-symmetric delay (half toward past, half toward future), expanded to 2nd order -> -(m1 m2/2) d2r/dt1 dt2
 (iv) time-ASYMMETRIC remainder: mass and momentum of a closed pair don't change, so the first surviving term is the
      5th rate of change of the pair's shape (quadrupole Q):  Phi = (1/5) x_i x_j d^5Q_ij/dt^5
"""
import sympy as sp, numpy as np
from scipy.integrate import solve_ivp
m1,m2=sp.symbols('m1 m2',positive=True)
x1,y1,x2,y2,u1,w1,u2,w2=sp.symbols('x1 y1 x2 y2 u1 w1 u2 w2',real=True)
X1=sp.Matrix([x1,y1]); X2=sp.Matrix([x2,y2]); V1=sp.Matrix([u1,w1]); V2=sp.Matrix([u2,w2])
d=X1-X2; r=sp.sqrt(d.dot(d)); n=d/r
v1s,v2s,v12=V1.dot(V1),V2.dot(V2),V1.dot(V2); n1,n2=n.dot(V1),n.dot(V2)
# (i) kinetic + budget pieces, expanded to 1PN; Newton shared once per relation
L_kin = sp.Rational(1,2)*(m1*v1s+m2*v2s)+sp.Rational(1,8)*(m1*v1s**2+m2*v2s**2)
L_budget = m1*m2/r + sp.Rational(3,2)*m1*m2/r*(v1s+v2s) - sp.Rational(1,2)*(m1*(m2/r)**2+m2*(m1/r)**2)
L_carry = -4*m1*m2/r*v12
L_delay = sp.Rational(1,2)*m1*m2/r*(v12-n1*n2)
L_qwt = L_kin+L_budget+L_carry+L_delay
L_EIH = (sp.Rational(1,2)*(m1*v1s+m2*v2s)+sp.Rational(1,8)*(m1*v1s**2+m2*v2s**2)+m1*m2/r
         +m1*m2/(2*r)*(3*(v1s+v2s)-7*v12-n1*n2)-m1*m2*(m1+m2)/(2*r**2))
print("A. QWT-built pair relation minus Einstein-Infeld-Hoffmann Lagrangian:", sp.simplify(L_qwt-L_EIH))
# check the delay term really is the 2nd-order time-symmetric expansion: -(m1 m2/2) d^2 r/(dt1 dt2)
t1,t2=sp.symbols('t1 t2'); fx1,fy1,fx2,fy2=[sp.Function(s) for s in ('fx1','fy1','fx2','fy2')]
R=sp.sqrt((fx1(t1)-fx2(t2))**2+(fy1(t1)-fy2(t2))**2)
expr=-(m1*m2/2)*sp.diff(R,t1,t2)
subs={sp.Derivative(fx1(t1),t1):u1,sp.Derivative(fy1(t1),t1):w1,sp.Derivative(fx2(t2),t2):u2,sp.Derivative(fy2(t2),t2):w2,
      fx1(t1):x1,fy1(t1):y1,fx2(t2):x2,fy2(t2):y2}
print("   delay term check (expansion minus L_delay):", sp.simplify(expr.subs(subs)-L_delay))

print("\nB. Equations of motion from the QWT pair relation vs GR's 1PN relative acceleration (random weak-field states)")
q=[x1,y1,x2,y2]; qd=[u1,w1,u2,w2]
p=[sp.diff(L_qwt,v) for v in qd]
Mmat=sp.Matrix([[sp.diff(pi,v) for v in qd] for pi in p])
rhsv=sp.Matrix([sp.diff(L_qwt,qi)-sum(sp.diff(pi,qj)*vj for qj,vj in zip(q,qd)) for pi,qi in zip(p,q)])
f_M=sp.lambdify((m1,m2,*q,*qd),Mmat); f_r=sp.lambdify((m1,m2,*q,*qd),rhsv)
rng=np.random.default_rng(5)
for eps in [1e-2,1e-3]:
    errs=[]
    for _ in range(5):
        a1,a2=rng.uniform(0.3,0.7),0; a2=1-a1; M=1; eta=a1*a2
        rr=1/eps; th=rng.uniform(0,6.3); xr=np.array([np.cos(th),np.sin(th)])*rr
        vr=rng.normal(size=2); vr*=np.sqrt(eps)/np.linalg.norm(vr)
        X1v=a2*xr; X2v=-a1*xr; V1v=a2*vr; V2v=-a1*vr
        args=(a1,a2,*X1v,*X2v,*V1v,*V2v)
        acc=np.linalg.solve(np.array(f_M(*args),float),np.array(f_r(*args),float).ravel())
        arel=acc[:2]-acc[2:]
        nn=xr/rr; rd=nn@vr; v2=vr@vr
        A=-1.5*eta*rd**2+(1+3*eta)*v2-2*(2+eta)/rr; B=-2*(2-eta)*rd
        agr=-(1/rr**2)*((1+A)*nn+B*vr)
        errs.append(np.linalg.norm(arel-agr)/np.linalg.norm(agr+1/rr**2*nn))   # relative to the 1PN correction size
    print(f"   weak-field parameter {eps:g}: mismatch relative to the 1PN correction = {np.mean(errs):.1e}  (should shrink ~ x10 per step)")

print("\nC. Time-asymmetric part as the 5th rate of change of the pair's shape (Burke-Thorne form), circular binary from 50 M")
X,Y,U,W,Mm,mu=sp.symbols('X Y U W Mm mu',real=True)
rr_=sp.sqrt(X**2+Y**2); ax,ay=-Mm*X/rr_**3,-Mm*Y/rr_**3
def D(f): return sp.diff(f,X)*U+sp.diff(f,Y)*W+sp.diff(f,U)*ax+sp.diff(f,W)*ay
Q={(0,0):mu*(X*X-(X**2+Y**2)/3),(0,1):mu*X*Y,(1,1):mu*(Y*Y-(X**2+Y**2)/3)}
Q5={k:v for k,v in Q.items()}
for _ in range(5): Q5={k:D(v) for k,v in Q5.items()}
fQ5=sp.lambdify((X,Y,U,W,Mm,mu),[Q5[(0,0)],Q5[(0,1)],Q5[(1,1)]])
eta=0.25; Mt=1.0
def rhs(t,y):
    x=y[:2]; v=y[2:]; r=np.linalg.norm(x); nn=x/r; rd=nn@v; v2=v@v
    A=-1.5*eta*rd**2+(1+3*eta)*v2-2*(2+eta)*Mt/r; B=-2*(2-eta)*rd
    a=-(Mt/r**2)*((1+A)*nn+B*v)
    q00,q01,q11=fQ5(x[0],x[1],v[0],v[1],Mt,eta*Mt)
    Q5m=np.array([[q00,q01],[q01,q11]])
    a+=-(2/5)*Mt*(Q5m@x)/ (eta*Mt) * eta    # relative acceleration from Phi = (1/5) x_i x_j Q5_ij on each body
    return np.concatenate([v,a])
a0=50.0; v0=a0*np.sqrt(Mt/a0**3*(1-(3-eta)*Mt/a0)); T=175000.0
s=solve_ivp(rhs,[0,T],[a0,0,0,v0],rtol=1e-10,atol=1e-10,dense_output=True,max_step=20)
ts=np.linspace(0,T,8)
def avg_r(tt):
    w=np.linspace(max(0,tt-2*np.pi*a0**1.5),tt,200) if tt>0 else np.array([0.0]); return np.mean([np.hypot(*s.sol(qq)[:2]) for qq in w])
print("   QWT: 5th rate of change of shape  : "+" ".join(f"{avg_r(tt)/a0:.3f}" for tt in ts))
tc=(5/256)*a0**4/(eta*Mt**3)
print("   Peters (1964), GR                 : "+" ".join(f"{(1-tt/tc)**0.25:.3f}" for tt in ts))

print("\nD. Where the 1/5 comes from: outgoing relation changes, two-share (tensor) amplitude 2 d^2Q/dt^2 / r,")
print("   keep only the part transverse to the outgoing direction, sum over all directions:")
rng=np.random.default_rng(1)
A=rng.normal(size=(3,3)); A=A+A.T; A-=np.trace(A)/3*np.eye(3)
th=np.linspace(0,np.pi,400); ph=np.linspace(0,2*np.pi,800,endpoint=False)
tot=0.0
for t in th:
    for p_ in ph[::4]:
        nvec=np.array([np.sin(t)*np.cos(p_),np.sin(t)*np.sin(p_),np.cos(t)])
        P=np.eye(3)-np.outer(nvec,nvec)
        ATT=P@A@P-0.5*P*np.trace(P@A@P)
        tot+=np.sum(ATT*ATT)*np.sin(t)
dOm=(th[1]-th[0])*(ph[4]-ph[0]); ang=tot*dOm/np.sum(A*A)
print(f"   direction sum / A:A = {ang:.4f}   (8 pi / 5 = {8*np.pi/5:.4f})")
print(f"   power = (1/32 pi) x 2^2 x (8 pi/5) x (d^3Q/dt^3)^2 = {(1/(32*np.pi))*4*ang:.4f} x (d^3Q/dt^3)^2   (GR quadrupole formula: 1/5 = 0.2)")
