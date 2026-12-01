# Changelog

Every revision of the paper and the scripts is recorded here: the version, the date, what changed, why, and who prompted it. Feedback from anyone is welcome by email (alextownleymakes@gmail.com) or as a GitHub issue, and changes it leads to are credited below.

## v1.0.1 (2026-12-01): arXiv version 1, as submitted

- The substrate is stated as QWT's answer to "emergent from what": a map of information with no hierarchy and no geometry, which keeps the record and presents its total sum at each tick; particles (nodes) emerge from it relationally, fully entangled. Added to the abstract, introduction and conclusion, with the note that this paper formalizes the loop at the level of the nodes; modeling the substrate is outside its scope and left to separate future work. Prompted by the author.
- Zenodo concept DOI (10.5281/zenodo.24709870, all versions) added to the paper, README and CITATION.cff.

## v1.0 (2026-12-01): first release

First public version.

Before release, the derivations were reviewed three times by separate Claude sessions that had no access to the work's development history, followed by an editorial review of the paper draft and a final consistency pass. The main corrections they led to:

**Reviews 1 and 2**
- A read rule linear in load (α² = 1 − 2Λ) gives PPN β = 0, so Mercury's perihelion comes out at 57.31″ per century instead of 42.98″. Replaced by the ratio rule (P5), which gives β = γ = 1 for any number of bodies and exact Schwarzschild for one.
- The argument that space is three-dimensional now treats massive particles explicitly, as two Weyl qubits coupled by mass, and states the premise it rests on (a direction is built from one qubit's own moves).
- Each result is labeled derived, matched or imported, and the paper states what it does not claim.
- The lattice signature: one-way update order is ruled out by gamma-ray-burst timing; time-symmetric order is required.

**Review 3**
- The walker Hamiltonian set the move factor ψ to 1, which gives light at cα and half the observed light bending. It now carries both shares, H = α m c² β_D + ½{α/ψ², c σ·p}; its fall matches GR's geodesic in the same coordinates (6.218 against 6.223).
- A uniform baseline inside the ratio rule shifts G, γ and β. Load is now measured above the baseline (P4).
- New postulate P9 links relation strength to walk positions; the Cayley–Menger check is described as a consistency check given P9.
- Opposite handedness of the two Weyl qubits is derived: same-handed qubits admit no mass term.
- The Yukawa ranges in section 9 were overstated by a small simulation box; a 255³ lattice gives 10.7 and 3.22 against 10.0 and 3.16 predicted.
- The black-hole interior: QWT has no budget rule inside the horizon yet; the river description there is GR's.

**Editorial review**
- Equations typeset; P9 table row repaired.
- Equivalence-principle wording: it follows because the read stage is universal; the horizon is "derived from budget conservation, given P5".
- References added or corrected: Strauch (2006) and Feynman & Hibbs (1965) for walk time dilation; Shapiro et al. (2004) for VLBI light bending; Will (2014) for Mercury and the Nordtvedt bound; Lundeen & Pipkin (1981) for the Lamb shift.
- Notation: εᵣ for permittivity, α_em for the fine-structure constant, Γ for the Lorentz factor; notation table added.
- Contributions paragraph added; Casimir and Lamb moved to an appendix; acknowledgments with an AI-use statement added.

**Consistency pass**
- Sign of the Newtonian acceleration corrected: a = −c²∇α ≈ +∇U with U = GM/r.
- The dispersion coefficient renamed κ, since c is the speed of light.
- Abstract and status wording: P5 is matched to known physics, P9 is assumed, and P6's direction premise is also still to be derived.
- Citation years corrected: Pound & Rebka 1960, Hafele & Keating 1972, Dyson, Eddington & Davidson 1920, Michell 1784.

Repository changes in v1.0: `review_fixes.py` no longer repeats an incorrect matrix count (18 instead of 2) and a slow symbolic expansion, both done correctly in `review_fixes2.py`.
