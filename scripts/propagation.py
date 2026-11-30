"""
Light-speed propagation of relation changes (particle form, direct sum).
Two equal masses in a circular orbit (G = M = 1, orbital speed 0.1c).
Each feels the other through a relation that is delay d/c old.
  naive:      relation carries only WHERE the other particle was           (Laplace's problem)
  with rate:  relation also carries how the other's relations were changing (its velocity),
              so the receiver uses x_ret + v_ret * delay                    (the cancellation GR has)
  instant:    no delay at all (reference)
"""
import numpy as np
def run(mode, c=10.0, T=400.0, dt=0.002):
    x=np.array([[0.5,0,],[-0.5,0]]); v0=np.sqrt(1/(4*0.5*2)*2)/np.sqrt(2)   # circular: v^2 = M/(4r) * ... set below
    r=0.5; v0=np.sqrt(1/(4*r))      # each body: v^2/r = M/(2r)^2
    v=np.array([[0,v0],[0,-v0]]); hist_x=[x.copy()]; hist_v=[v.copy()]; t=0.0
    E0=None; out=[]
    def acc(x,v,k):
        a=np.zeros_like(x)
        for i in range(2):
            j=1-i
            if mode=='instant': xs=x[j]
            else:
                # find retarded step: |x_i(now) - x_j(t - tau)| = c*tau
                tau=np.linalg.norm(x[i]-x[j])/c
                for _ in range(3):
                    m=max(0,len(hist_x)-1-int(round(tau/dt))); xr=hist_x[m][j]; tau=np.linalg.norm(x[i]-xr)/c
                m=max(0,len(hist_x)-1-int(round(tau/dt))); xr=hist_x[m][j]; vr=hist_v[m][j]
                if mode=='naive': xs=xr
                elif mode=='with rate': xs=xr+vr*tau
                else:
                    ar=(hist_v[m][j]-hist_v[max(0,m-1)][j])/dt
                    xs=xr+vr*tau+0.5*ar*tau**2
            d=xs-x[i]; a[i]=d/np.linalg.norm(d)**3
        return a
    steps=int(T/dt)
    for s in range(steps):
        a=acc(x,v,s); v=v+a*dt; x=x+v*dt; t+=dt
        hist_x.append(x.copy()); hist_v.append(v.copy())
        if s%int(50/dt)==0:
            out.append((t,np.linalg.norm(x[0]-x[1])))
    return out
for mode in ['instant','naive','with rate','rate + change of rate']:
    o=run(mode)
    print(f"{mode:22s} separation over time: " + "  ".join(f"t={t:.0f}:{d:.3f}" for t,d in o))
