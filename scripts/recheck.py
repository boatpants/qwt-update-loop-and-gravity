import numpy as np
print("x = GM/(r c^2) | GR sqrt(1-2x) | old 1/(1+x) | budget sqrt(1-vesc^2/c^2)")
for name,x in [("Earth",7e-10),("Sun",2.12e-6),("Neutron star",0.1),("Neutron star",0.2),("Horizon",0.5)]:
    gr=np.sqrt(1-2*x); old=1/(1+x); bud=np.sqrt(1-2*x)   # vesc^2/c^2 = 2x
    print(f"{name:13s} {x:<8g} {gr:.9f}  {old:.9f}  {bud:.9f}")
