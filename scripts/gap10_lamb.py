"""
GAP 10: Lamb shift (hydrogen 2S1/2 - 2P1/2) as particle relations, no vacuum field.
Leading-order terms, each written as a relation:
  (a) electron <-> rest of universe (absorber response = the electron's own radiation coming back as
      relation changes; Wheeler-Feynman). Gives the log term and the Bethe-log term.
  (b) same relation's effect on the electron's magnetic moment (anomalous moment, alpha/2pi)
  (c) proton <-> electron relation modified by transient electron-positron pair nodes (vacuum polarization)
Energy unit E0 = alpha (Z alpha)^4 m c^2 / (pi n^3).
"""
import numpy as np
a=1/137.035999084; mc2_Hz=1.2355899e20; n=2; Z=1; mratio=1/1836.15267343
E0=a*(Z*a)**4*mc2_Hz/(np.pi*n**3)
lnk0_2S=2.8117698931; lnk0_2P=-0.0300167089      # Bethe logarithms (Drake & Swainson 1990)
terms_2S={"(a) absorber response, log":(4/3)*np.log(1/(Z*a)**2),
          "(a) absorber response, Bethe log":-(4/3)*lnk0_2S,
          "(a) absorber response, constant":(4/3)*11/24,
          "(b) magnetic moment":(4/3)*3/8,
          "(c) pair nodes (vacuum polarization)":-(4/3)*1/5}
terms_2P={"(a) absorber response, Bethe log":-(4/3)*lnk0_2P,
          "(b) magnetic moment":-1/6}
red=(1+mratio)**-3
print(f"{'term':42s} {'2S (MHz)':>10s} {'2P1/2 (MHz)':>12s}")
tot2S=tot2P=0
for k in ["(a) absorber response, log","(a) absorber response, Bethe log","(a) absorber response, constant","(b) magnetic moment","(c) pair nodes (vacuum polarization)"]:
    s=terms_2S.get(k,0)*E0*red/1e6; p=terms_2P.get(k,0)*E0*red/1e6; tot2S+=s; tot2P+=p
    print(f"{k:42s} {s:10.2f} {p:12.2f}")
print(f"{'leading order total':42s} {tot2S:10.2f} {tot2P:12.2f}   split = {tot2S-tot2P:.2f} MHz")
# next order (alpha (Z alpha)^5): S states only, 4 pi Z alpha (1 + 11/128 - ln2/2) self-energy + 5/48 pi Z alpha vac. pol.
nxt=E0*red*np.pi*Z*a*(4*(1+11/128-np.log(2)/2)+5/48)/1e6
print(f"{'next order (relation strength squared)':42s} {nxt:10.2f}")
print(f"{'total':42s} split = {tot2S-tot2P+nxt:.2f} MHz     measured: 1057.85 MHz")

# Where the 4/3 in front of every term comes from: the electron's outgoing relation changes (same method as gap 9).
# Charge relations have one share (no clock+move doubling) and the charge-to-mass ratio does not cancel,
# so the first surviving time-asymmetric term is the DIPOLE (3rd rate of change of position), not the quadrupole.
rng=np.random.default_rng(2); acc=rng.normal(size=3)
th=np.linspace(0,np.pi,600); ph=np.linspace(0,2*np.pi,1200,endpoint=False); tot=0
for t in th:
    st=np.sin(t)
    nv=np.stack([st*np.cos(ph),st*np.sin(ph),np.full_like(ph,np.cos(t))],1)
    perp=acc-np.outer(nv@acc,np.ones(3))*nv
    tot+=np.sum(perp*perp)*st
ang=tot*(th[1]-th[0])*(ph[1]-ph[0])/(acc@acc)
print(f"\nDipole direction sum / a^2 = {ang:.4f} (8 pi/3 = {8*np.pi/3:.4f});  x 1/(4 pi) = {ang/(4*np.pi):.4f} -> Larmor 2/3 = {2/3:.4f}")
print("Lamb shift prefactor 4/3 = 2/3 (from above) x 2 (sum over the atom's states: sum |p|^2 dE = 2 pi Z |psi(0)|^2)")
