import numpy as np
from review3_yukawa import run, rng
s=run(257,[1e-2,1e-1],True)
for k in [1e-2,1e-1]:
    print(f"box 255^3 meansub=True: eps*N={k}: fit r4-12 {rng(s[k],s[0.0],4,12):.2f}, r2-6 {rng(s[k],s[0.0],2,6):.2f}, r3-8 {rng(s[k],s[0.0],3,8):.2f}")
