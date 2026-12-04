# Changelog

Every revision of the paper and the scripts is recorded here: the version, the date, what changed, why, and who prompted it. Feedback from anyone is welcome by email (alextownleymakes@gmail.com) or as a GitHub issue, and changes it leads to are credited below.

## v1.1.1 (2026-12-04)

Prompted by the author's question of whether the share symmetry in P5 could be derived rather than assumed, and his concern that the first answer traded one premise for another.

- **The read stage is derived.** P5 now states only how influence is counted: a node registers what the walk (P9) carries to it on its own cell of the web, in its own ticks. Counting cells (ψ⁶ per empty-web volume, ψ⁴ faces per area, pace α) gives the carrier law div(αψ²∇S) = −4πMδ, which v1.1 had asserted; counting increments in local ticks gives α = e^(−S). With a ruler ψ = 1 + kΛ the clock gives β = k + ½, and P1 fixes k = ½. At k = ½ the clock, iterated with nothing put in, matches Schwarzschild to 5×10⁻⁸. The same walk counted in empty-web units gives β = ½ − k and would need γ = −⅓. Script `p9_carrier.py`; tests 82–85.
- **The two-share energy is now a consequence.** The read is linear in the clock, div(ψ²∇α) = 0, and div(u²∇(v/u)) = u∇²v − v∇²u, so with the ruler harmonic the read holds exactly when αψ is harmonic: the field equations of E = (1/2π)∫∇u·∇v d³x. Its symmetry is no longer a premise.
- **Why the write is counted in empty-web units.** Every local count of the write fails: multiplicative is the exponential metric (rule B); additive departs from Schwarzschild at third order (vacuum Einstein tensor nonzero from M³/ρ⁵); relation distance in local ticks adds a ln ρ/ρ² term. All agree at first post-Newtonian order; only the empty-web write gives the vacuum exterior that the full dynamics (Sec. 7) requires. Script `p9_write.py`; tests 86–89. Birkhoff (1923) cited.
- Sec. 3.4 rewritten ("Deriving the read: the two-share energy"); P5's row, the premises paragraph, abstract, contributions, status table, open problems and conclusion updated. A stale v1.0.2 phrase in Sec. 5 ("P5, which is matched") corrected. Remaining premise to derive: P9's carrier (and P6's direction premise).
- Consistency pass: the read stage is attributed to P5, P9 and P1 throughout; Sec. 3.3 no longer says the U² term is "not from load acting on load"; the gravitational-wave polarizations follow from the massless spin-2 write (their construction in the walk is what remains); Sec. 5's status row and the conclusion now place interior departures in the lattice or substrate; binary-pulsar decay is described as measuring the read coefficient, which P1 fixes. Notes for tests 24 and 66 updated.
- **Gravitational-wave polarizations.** A detector's nodes separate by the tidal tensor of the arriving relation change. From the delayed, boosted writes of a circular binary it is transverse, traceless and equal to GR's to 2×10⁻¹⁹: plus and cross with amplitudes (1 + cos²ι)/2 and cos ι, no breathing or longitudinal mode. It needs P1 (the pair's binding stress writes load); without it a longitudinal part half the GR amplitude appears. Script `gw_polarizations.py`; tests 90–92.
- **P9 derived.** P1 allows no field and P6 makes the walk the only dynamics, so the walk is the only possible carrier. P8 (propagation at c, time-symmetric) makes it massless: a massive carrier is screened into e^(−θr)/r (decay rates 0.0481 and 0.2005 at θ = 0.05 and 0.2), fails the 3D embedding and has a static part that does not travel at c; a classical random walk also sums to 1/r but arrives at t ~ r². P4 (load is a linear sum) makes a relation the carried amplitude; carried energy falls as r^−2.1, fails the embedding and is not additive (31% cross term). A source updating every tick makes it a sum over ticks. P9 moves from postulate to derived; the one premise still open is P6's direction premise. New Sec. 9 paragraph; script `p9_derive.py`; tests 93–96. Prompted by the author's insistence that P5 and P9 be derived.
- **Radiation-reaction form derived.** The Burke–Thorne potential was imported; now the past-minus-future part of the delayed, boosted writes, evaluated near the pair, has the same tidal tensor R_0i0j as Φ_RR, with a mismatch falling as v² (5.7×10⁻⁴ to 8.9×10⁻⁶ of the amplitude from v = 0.4 to 0.05). Its other tidal components act only through the bodies' velocities and fall at the same rate. The linearized tidal tensor is coordinate-independent, so at leading order the two are the same field. Needs P1: without the pair's relation stress the mismatch is 125% at every speed. The inspiral test (47) moves from imported to derived. Script `rr_form.py`; tests 97–98.
- **P6's direction premise derived.** With D carrier directions, the summed relation never settles for D = 2 (grows as ln T/4π), falls as r^−(D−2) for D ≥ 3, and P3's distance grows as r^(D−2). Only D = 3 gives a geometry: r^a is the distance of no Euclidean space for a > 1 (Schoenberg 1938), and the embedding test fails for four and five directions (−0.215, −0.326; three: −0.002). A qubit has exactly three anticommuting directions, so directions are one qubit's moves; a composite node's further anticommuting matrices carry no relation and are the mass couplings. New Sec. 9 paragraph; script `p6_directions.py`; tests 99–101.
- **Unimodular gravity.** Nodes and relations write only 0 ≤ w ≤ 1/3 (a bound pair with its relation stress averages to w = 0; a massless node has 1/3), and P1 leaves no zero-point vacuum energy. A source-free uniform write is removed by P4, as it must be: the universe's own uniform load is (3/4)Ω and would shift γ by −0.375Ω. So a cosmological constant cannot be a coupling of the loop; it enters only as a constant of integration of the trace-free (unimodular) equations, which a constant vacuum energy drops out of (symbolic check on de Sitter). The 10¹²² mismatch between a Planck-scale vacuum energy and the observed value does not arise; the value is not yet predicted. Sec. 7 paragraph; cosmology open problem updated; script `unimodular.py`; tests 102–104.
- With these, the premises left open in earlier versions (P5's symmetry, P9's carrier, P6's direction premise) are all derived. Schoenberg (1938) cited.
- **Anticipated objections (new Sec. 12 subsection),** prompted by the author asking for the strongest objections and their fixes:
  - *Self-coupling checked in the loop.* The two-share energy's density and stress are the Newtonian field energy and stress (symbolic); for two nodes the stress integrates to the pair stress −m1m2 n n/r (−0.998 against −1), so the S_ij used for the polarizations and radiation reaction is computed, not inserted. Nodes plus relations are conserved and satisfy the tensor virial theorem exactly; nodes alone do not. Only the resummation to all orders is Deser's. Script `self_coupling.py`; tests 105–108.
  - *Empty-web units are not a background*, and *derived by elimination is not matched*: new paragraphs stating both, including that two alternatives (the read counted in empty-web units, the additive clock) fail only against Cassini.
  - *A testable prediction.* Gravity entangles masses: each branch pair picks up the phase G m² τ/ħd through the clock share, and relations carried as amplitudes (P9) keep the four phases distinct. For the Bose et al. (2017) setup the predicted concurrence is 0.16 at τ = 2.5 s (0.59 at 10 s); classical-channel models predict none. Script `gravity_entanglement.py`; tests 109–110. Bose et al. (2017) and Marletto & Vedral (2017) cited.
  - *The absorber, simulated.* With time-symmetric relations and an absorbing slab, the absorber's field at the source is (G_ret − G_adv)/2 to 10⁻⁴ and the field between is purely retarded; with no loss there is no outgoing field, so the arrow of radiation lies in the absorber. New Sec. 7 paragraph; script `absorber.py`; tests 111–112.
  - *The lattice's axes.* κ(n) = (n_x²n_y² + n_y²n_z² + n_z²n_x²)/6, averaging to 1/30. Relations are isotropic (4πrG = 1.0010, 0.9997, 0.9993 along axis, face and body diagonals), so no relation or distance records the axes: they are each walker's own coin basis, and the signature points along no direction on the sky. E_QG,2 ≈ 3.9 E_Pl (orientation average; was 3 E_Pl along a body diagonal). The rest frame remains open. Script `lattice_axes.py`; tests 113–114; test 57 updated.
- Benchmark tests: 114 (78 derived, 3 matched, 7 imported, 26 other).

## v1.1.0 (2026-12-03)

Prompted by the author's proposal that a tick's duration and its reach are both set by load, and by his requirement that P5 be derived rather than assumed.

- **Ticks set by load.** A tick lasts 1/α and reaches 1/ψ² of the empty web's; in the empty web both are the Planck values. Local light speed is c everywhere. Relation distance (P3) is counted in empty-web units.
- **P5 now rests on one energy, symmetric in the two shares**: E = (1/2π)∫∇u·∇v d³x with u = ψ, v = αψ, and each node coupled through α = v/u (P7). Its field equations make u and v harmonic, giving the read rule and the exact Schwarzschild exterior; its two-mass cross term is Newton's interaction energy (−1.0018 against −1). A lopsided energy, λ(∇u)² added, gives γ = 1/(1 + 2πλ). Einstein's static action for the same line element is exactly 8∇u·∇v. New Sec. 3.4, replacing the budget-balance paragraph. Script `budget_functional.py`; tests 73–76.
- **P1 forces the same coefficient independently.** Given the ruler ψ = 1 + kΛ, the clock carried by the walk is α = e^(−S), reproducing the ratio rule to 7×10⁻⁸ and giving β = k + ½. A simulated bound pair falls like a single node of the same mass only at k = ½ (η = −0.470, +0.003, +0.497 at k = ¼, ½, ¾). An additive clock would need γ = 3. Script `tick_derive.py`; tests 69–72.
- **EIH derived.** Boosting each node's resting write gives a carried-velocity share h₀ᵢ = −4Uvᵢ; with the time-symmetric delay and the two-share energy, the pair Lagrangian equals EIH exactly. Weak-field tests and EIH move from matched to derived. Script `moving_shares.py`; tests 77–78.
- **Full dynamics.** The boosted write is a massless spin-2 field; P1 requires it to couple to all energy, its own included, which resums to general relativity (Deser 1970) or unimodular gravity (Barceló et al. 2014).
- **Fixed tick size (rule B, uv = 1) excluded.** It gives the exponential metric: no horizon, a wormhole throat (Boonserm et al. 2018), a shadow 4.6% larger than GR's. It fails for moving sources, needing a preferred frame (centre-of-energy mismatch ~8× its first-order size). Test 27 superseded; tests 79–80. Script `tick_shape.py`.
- **Radiation.** The quadrupole coefficient is 4k²/5 for a general read; Hulse–Taylor gives k = 0.49958 ± 0.00040 and the Double Pulsar k = 0.499991 ± 0.000016 (Weisberg & Huang 2016; Kramer et al. 2021). Test 48 passes; test 81. Script `p5_radiation.py`.
- **Black-hole interior.** Classically QWT is GR, so the interior is GR's; a difference there can come only from the lattice or the substrate.
- **Framing.** QWT is meant to replace GR one for one wherever GR has been tested, so no new prediction is expected there; departures can come only from the lattice, the substrate, quantum behavior or the cosmological constant. Prompted by the author.
- Benchmark tests: 81 (58 derived, 3 matched, 8 imported, 12 other). Six references added (Barceló et al. 2014; Boonserm et al. 2018; Deser 1970; Kramer et al. 2021; Nordtvedt 1968; Weisberg & Huang 2016).

## v1.0.2 (2026-12-01)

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
