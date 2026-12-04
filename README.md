# Gravity and Time from a Particle Update Loop: Quantum Web Theory

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24709870.svg)](https://doi.org/10.5281/zenodo.24709870)

Numerical checks for the paper *Gravity and Time from a Particle Update Loop: Quantum Web Theory* (Alex Ivy-Townley, in preparation).

Quantum Web Theory (QWT) is a field-free, relational framework. The universe is a web of nodes, each node is a particle, and every particle is entangled with every other particle, one to all. Each particle spends a finite update budget every tick; a tick's duration and reach are both set by load, and in the empty web they are the Planck values. There is no gravitational field: gravity arises from the information each pair of nodes shares (everything measurable about each, their shared history, and how each bears on the other), with each node reading its update rate from the sum of its relations to all others. Gravity and time come from one loop:

1. **Write.** A node's relations add up to its load, Λ = Σ G m / (c² d).
2. **Read.** The load sets the node's two shares: a clock share α = (1 − Λ/2)/(1 + Λ/2) and a move share α/ψ², with ψ = 1 + Λ/2.
3. **Move.** The node evolves as a quantum walk at those shares. Moving changes its relations, which changes every node's load.

The read stage is derived: a node registers the influence the walk carries to it in its own ticks, P1 fixes the coefficient, and the field equations are one energy symmetric in the two shares, E = (1/2π)∫∇ψ·∇(αψ) d³x. From the loop the paper obtains special-relativistic time dilation, the exact exterior Schwarzschild geometry (PPN β = γ = 1), Newtonian falling and the equivalence principle for test and self-gravitating bodies, escape-speed inflow and the horizon, three spatial dimensions, Einstein–Infeld–Hoffmann two-body motion (from boosting each node's write), general relativity's full nonlinear dynamics (by self-coupling), quadrupole radiation reaction with binary-pulsar decay fixing the read stage, and a quadratic lattice signature that current gamma-ray-burst limits allow. QWT is meant to replace GR one for one wherever GR has been tested, so it makes no new prediction there. Every number in the paper comes from a script in this repository.

## Quick start

```bash
pip install -r requirements.txt
./run_all.sh          # every main script, about 3 minutes
./run_all.sh --all    # also the 255³ Yukawa lattice, about 10 more minutes
git diff outputs/     # compare with the committed reference outputs
```

Each script also runs on its own, for example `python3 scripts/review3_walker.py`. Tested with Python 3.13, NumPy 2.5, SciPy 1.18, SymPy 1.14 and mpmath 1.3.

## Layout

| Path | Contents |
| --- | --- |
| `scripts/` | One script per check, named as in the benchmark table |
| `scripts/archive/` | Earlier space-cell and graph-growth models that the particle form superseded; kept for the record |
| `outputs/` | Reference output of every main script |
| `data/benchmarks.csv` | All 114 benchmark tests: value, reference value, status, basis and the script that produces it |
| `CHANGELOG.md` | Every revision of the paper and scripts: what changed, why, and who prompted it |
| `paper/` | LaTeX source and PDF of the paper (`pdflatex qwt.tex`, run twice), plus the short abstract for the arXiv form |

## Scripts by section of the paper

| Section | Result | Scripts | Benchmark tests |
| --- | --- | --- | --- |
| 3.1 | Time dilation from the walk | `calc.py` | 10–11 |
| 3.2–3.3 | Line element, single-mass Schwarzschild, PPN β = γ = 1 | `review_fixes.py`, `recheck.py`, `calc.py`, `p5_balance.py` | 1–9, 51–53, 65–67 |
| 3.4 | Deriving the read: carrier counted on the web's own cells, P1 fixing the coefficient, the two-share energy as a consequence, why the write is counted in empty-web units; fixed tick size (rule B) and its shadow | `p9_carrier.py`, `p9_write.py`, `budget_functional.py`, `tick_derive.py`, `tick_shape.py`, `p5_pacing.py` | 27, 69–76, 82–89 |
| 4 | Falling and the equivalence principle (two-share walker) | `review3_walker.py`, `review3_geodesic.py`, `gap6_mass.py`, `walk_gravity.py` | 12–14, 58 |
| 5 | Budget conservation, river picture, horizon, round-trip light speed | `gap1_flow.py`, `river.py`, `gap2_light.py` | 18, 23–25 |
| 6 | GPS, light bending, radar delay, perihelion, Nordtvedt | `calc.py`, `gap2_light.py`, `mercury.py`, `deflection.py`, `review_fixes.py` | 6–7, 15–17, 19–22, 53 |
| 7 | Delayed relations, EIH Lagrangian from the boosted write, no preferred frame, radiation reaction (form and coefficient), pulsar decay, gravitational waves and their two polarizations, unimodular form and vacuum energy, the self-coupling check, the absorber | `propagation.py`, `gap9_derive.py`, `gap9_pn.py`, `moving_shares.py`, `p5_radiation.py`, `gw_polarizations.py`, `rr_form.py`, `unimodular.py`, `self_coupling.py`, `absorber.py` | 44–48, 77–81, 90–92, 97–98, 102–104, 105–108, 111–112 |
| 8 | Casimir force and Lamb shift as particle relations (where QWT began) | `gap7_casimir.py`, `gap10_lamb.py` | 39–43, 49–50 |
| 9 | Three dimensions, two Weyl qubits, opposite handedness; P9 relations from the walk, P9 derived from P1, P4, P6 and P8, the 3D embedding test, and P6's direction premise derived | `gap5_qubit.py`, `gap5_composite.py`, `review_fixes2.py`, `review3_handedness.py`, `gap5_distance.py`, `p9_relations.py`, `p9_derive.py`, `p6_directions.py` | 32–36, 54–55, 60–64, 93–96, 99–101 |
| 10 | Universal entanglement as a baseline; Yukawa constraint; one-to-all entanglement as a W state | `gap4_layers.py`, `review3_yukawa.py`, `review3_yukawa_big.py`, `review3_baseline.py`, `p2_wstate.py` | 30–31, 59, 68 |
| 11 | Lattice signature and update order; the axes are each walker's own, orientation average | `review_fixes2.py`, `carpet3.py`, `lattice_axes.py` | 56–57, 113–114 |
| 12 | Anticipated objections; gravitational entanglement prediction | `gravity_entanglement.py` | 109–110 |

`walk_gravity.py` and `gap6_mass.py` use the original single-share walker (ψ = 1). It reproduces Newtonian falling but not the first post-Newtonian terms; `review3_walker.py` is the version the paper uses.

## Benchmark summary

Of the 114 tests in `data/benchmarks.csv`, 78 are derived (follow from the postulates without being chosen to fit), 3 are matched (a rule chosen, or a premise selected among alternatives, to reproduce a known result, or a consequence of one), 7 are imported (coefficients taken from established physics), and 26 are ruled-out alternatives, superseded models or facts rather than tests. Failed alternatives are kept because they show which rules the data select.

## Notes on reproducing

- Lattice simulations use units c = 1 and lattice spacing 1. The walker checks in section 4 use isotropic coordinates with GM = 25.
- The Yukawa ranges in section 9 depend on box size: the zero boundary suppresses the comparison solution, so small boxes overstate the range. `review3_yukawa.py` shows the convergence from 63³ to 127³, and `review3_yukawa_big.py` runs 255³.
- Symbolic checks (SymPy) report exact differences of zero; numerical checks report the values listed in the benchmark table.

## Feedback

Feedback is welcome by email (alextownleymakes@gmail.com) or as a GitHub issue. Revisions it leads to are recorded and credited in `CHANGELOG.md`.

## Citation

If you use this code, please cite the paper (reference to follow) and the archived repository, doi:[10.5281/zenodo.24709870](https://doi.org/10.5281/zenodo.24709870); see `CITATION.cff`.

## Development note

This work was developed with substantial assistance from Claude (Anthropic), which was used to formalize derivations, write and run these scripts, and verify the literature. The framework and its axioms are the author's.

## License

MIT; see `LICENSE`.
