# Rigidity of Smooth Magnetic Billiards with a Foliated Grazing Collar

**Peiwei Wu** ([ORCID](https://orcid.org/0009-0008-3096-1669)) and **Qian Peng** ([ORCID](https://orcid.org/0009-0009-2486-2485))  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au) · Version 1.1.0 · December 17, 2026

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Citation](CITATION.cff) · [Repository](https://github.com/zxcipo753/smooth-magnetic-birkhoff-grazing-collar)

## Result

A particle of unit speed travels along Larmor circles in a constant nonzero magnetic field and reflects specularly at the boundary. Let the table be a bounded strictly convex planar domain with smooth boundary of everywhere positive curvature.

The table is a disk if an open annulus of regular first returns contains a full strip at **either** grazing end and has a continuous foliation by individually invariant essential circles. The strip must include every boundary position, but it may be arbitrarily thin. Conversely, every disk admits these foliations at both ends. This includes the case in which the Larmor radius equals the radius of the disk.

One invariant circle alone does not imply rigidity. Section 1 gives an explicit noncircular example of [Bialy’s two-periodic invariant curve for tables of constant width](https://arxiv.org/pdf/2610.33782v2#page=2) and checks the first return. Free Larmor circles that never meet the wall lie outside the collision section.

## Guide to the proof

| Sections | Main argument |
| --- | --- |
| 2–3 | Treat curvature matches at the positive end by first returns and the second variation. Reverse the field at the other end. Use the signed action to recover an analytic boundary and a translation coordinate. |
| 4–5 | Recover the intermediate reflections from endpoint derivatives. For a nonalgebraic boundary, prove independence after extending the constants by separating the finite and infinite jet cases. Continue the impact coordinate on a maximal strip. |
| 6–9 | Identify the two limiting actions and exclude all growth orders except one for a hypothetical noncircular table. |
| 10–12 | Bound the angular second moment and locate a horizontal row on which the logarithm of the curvature parameter has large absolute value almost everywhere in the limit. |
| 13–15 | Isolate stationary polygons even at circular resonances. Use the resulting derivative estimate at the last vertex to enter the selected row. |
| 16 | Identify the external results used in the argument and describe the scope of the calculations. |

The main analytic inputs come from [Continuous Phase Foliations Create Analytic Caustic Collars](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Continuous-Phase-Foliations-Create-Analytic-Caustic-Collars-September-24-2026/paper.pdf) and [Rigidity of Smooth Billiards with a Continuous Caustic Collar](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Rigidity-of-Smooth-Billiards-with-a-Continuous-Caustic-Collar-September-24-2026/paper.pdf). The endpoint argument uses the [marked incidence fields of Peng and Wu](https://doi.org/10.5281/zenodo.25227204).

## Build and verification

Run the following from the repository root. Tectonic may need to fetch support files on its first run.

```sh
tectonic main.tex
cd verify
./verify.sh
```

The mathematical checks run locally with Python 3, SymPy and mpmath. The tested versions are Python 3.8.10, SymPy 1.13.3 and mpmath 1.3.0. The runner enables assertions and limits numerical libraries to one thread. From the same directory, `./verify.sh --tex` also compiles the complete paper in a temporary directory using cached Tectonic resources.

| Programs in [verify](verify/) | Scope |
| --- | --- |
| `probes.py`, `threshold_probe.py`, `near_threshold_probe.py`, `row_probe.py` | Numerical first hits, signs and contact examples, near-threshold incidence and trial Fourier rows. |
| `chart_probe.py`, `momentum_probe.py`, `action_series.py` | Exact variations, cyclic identities, Fourier divisors and signed action coefficients through degree six. |
| `incidence_probe.py`, `endpoint_probe.py` | Symbolic center and incidence identities. Over the field with 1,000,003 elements, the tests separate the terminal center coordinates for an ellipse of semiaxes 3 and 2 at three Larmor radii through four reflections. At each radius (1, 2 or 6) the first coordinate alone distinguishes 4, 12, 36 and 108 reduced lists at successive depths. |
| `branch_probe.py`, `analytic_probe.py` | Scalar identities, finite coefficient tests and Green kernels, together with numerical continuation on specified paths. |
| `frozen_probe.py`, `polygon_probe.py`, `mixed_probe.py`, `variable_probe.py` | Linearization, cubic Wronskian, weighted cycle cofactors and numerical tests of reflection, Hessians, resonances and mixed polygons. |

After these fifteen programs, `proof_checks.py` checks the manuscript structure, equation sequence, labels and citations. The calculations do not prove the general theorem. Generic field independence, analytic continuation, compactness, moment estimates and stopping arguments are established in the paper. No proof-assistant formalization is claimed.

## License

[MIT](LICENSE)

## Author contributions and use of AI

Peiwei Wu and Qian Peng conceived the research program, shaped the mathematical framework and proof strategy, and take responsibility for the content of the paper. An AI assistant (Antigravity) contributed to proof exploration, verification scripting, and manuscript drafting.
