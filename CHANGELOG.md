# Changelog

Every revision of the paper and the scripts is recorded here: the version, the date, what changed, why, and who prompted it. Feedback from anyone is welcome by email (alextownleymakes@gmail.com) or as a GitHub issue, and changes it leads to are credited below.

## v1.0.2 (2026-12-01): arXiv version 1

Prompted by an independent review by ChatGPT (OpenAI), which had no access to the development history, and by the author.

- **P5 reduced to budget balance.** The read rule is now stated as a conservation premise: load moves budget from the clock-times-move product αψ to the move factor ψ (ψ − αψ = Λ), and their sum stays at its empty-web value (ψ + αψ = 2). Among reads with both shares linear in load, β − 1 = (γ − 1)/2, so one number sets both; equal-weight balance gives β = γ = 1, and unequal weights (2:1, 1:2) fail Cassini. The equal weighting is still a premise, so the weak-field results stay listed as matched. New script `p5_balance.py`; tests 65–67.
- **P9 reduced to walk-carried relations.** A relation is the influence one node's update carries to another through the massless walk, summed over ticks. That sum is the lattice Green's function of the walk's three directions, which is 1/4πr in every direction (Euclidean, although walk-step distance is taxicab); two directions give ln r and four give 1/r². From relation strengths alone, the Schoenberg / Young–Householder test finds a three-dimensional embedding (4th Gram eigenvalue 4×10⁻⁴ of the largest), while arbitrary relations and a 1/r² relation fail. This answers the objection that P9 presupposes positions; the carrier itself remains a premise. New script `p9_relations.py`; tests 61–64.
- **One-to-all entanglement shown to be a legitimate quantum state.** In response to the monogamy objection: in an N-qubit W state every pair is entangled with concurrence 2/N (Koashi, Bužek & Imoto 2000), saturating the CKW bound. Added to P2 and Sec. 10, with Coffman–Kundu–Wootters (2000) and Plesch & Bužek (2003). New script `p2_wstate.py`; test 68.
- **The Casimir force and Lamb shift moved from Appendix A into the main text (new Sec. 8)**, with a "Where this began" paragraph in the introduction: these effects are where QWT started. A table collects the six Casimir constraints the particle-relation calculation meets. Prompted by the author.
- **Gravitational waves** stated in Sec. 7 as the light-speed propagation of information through relations (Abbott et al. 2016 cited); their power matches the quadrupole formula, and their polarizations are listed as not yet derived. Prompted by the author.
- Sections 8–12 renumbered to 9–13. Benchmark tests: 68 (26 derived, 24 matched, 9 imported, 9 other). Acknowledgments note the ChatGPT review.

## v1.0.1 (2026-12-01)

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
