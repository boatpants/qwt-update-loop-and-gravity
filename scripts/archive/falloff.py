"""
One kind of relation, continuous strength w(r) ~ 1/r^p (no strength categories).
Load rule averages over ALL relations weighted by strength:  L_i = sum_j w_ij L_j / sum_j w_ij + s_i
How fast must w fall off for the load (gravity) to come out 1/r?
Theory (diffusion with long jumps): p > 5 -> 1/r;  3 < p < 5 -> 1/r^(6-p);  p <= 3 -> no space at all.
Solved exactly on a periodic 3D web with FFTs; box artifacts removed by fitting a r^-q + b + c r^2.
"""
import numpy as np
from scipy.optimize import curve_fit
n=128; k=np.fft.fftfreq(n)*n
X,Y,Z=np.meshgrid(k,k,k,indexing='ij'); R=np.sqrt(X**2+Y**2+Z**2)
src=np.zeros((n,n,n)); src[0,0,0]=1.0; S=np.fft.fftn(src)
model=lambda r,a,q,b,c: a*r**(-q)+b+c*r**2
print("  falloff p   measured q (L ~ 1/r^q)   theory q")
for p in [3.5,4.0,4.5,6.0,8.0,'nearest']:
    if p=='nearest': w=((R==1)).astype(float)
    else: w=np.where(R>0, 1.0/np.maximum(R,1e-9)**p, 0.0)
    w/=w.sum(); Wk=np.real(np.fft.fftn(w))
    G=S/np.maximum(1-Wk,1e-14); G[0,0,0]=0; L=np.real(np.fft.ifftn(G))
    rr=np.arange(6,40).astype(float); prof=np.array([L[int(r),0,0] for r in rr])
    (a,q,b,c),_=curve_fit(model,rr,prof,p0=[prof[0]*6,1.0,0,0],maxfev=20000)
    th = 1.0 if (p=='nearest' or p>5) else 6-p
    print(f"  {str(p):8s}    {q:5.2f}                     {th:.2f}")
