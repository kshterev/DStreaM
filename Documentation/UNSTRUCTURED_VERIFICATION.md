# Unstructured DStreaM verification — 2026-12-01

The author compiled and executed the prepared review package locally. Two complete sets of results were supplied in DStreaM_v1.0.1_review_and_publish_to_Githup_run.tar.gz, covering step, double-step, sinusoidal and Smith–Hutton advection for R=1–5. The supplied C++ source files, headers and Makefile have Git blob SHA-1 hashes identical to the files in the main branch. Compiler and Gmsh versions are not established by the archive.

## Field-level regression

- All 40 numerical fields match the original supplementary archive at every recorded node, at the precision of the saved text files (47,980 scalar values, 20 distinct cases run twice). Maximum and mean absolute differences are zero.
- All 40 mesh files match the original byte for byte.
- For step, double-step and sinusoidal advection, all 30 output files are byte-identical to their archived counterparts.
- For Smith–Hutton the first nine columns (including coordinates, numerical scalar, velocities and node classification) are identical. Only the analytical reference and error columns change, as intended. The original base-case error column contained a placeholder value of -100 in some rows.
- All 20 pairs of repeat output files are byte-identical. All saved values are finite and scalar values remain within the prescribed range [0,1] or [0,2].
- Iteration counts and printed residuals match the original logs for all 40 fields; the largest final residual is 3.20826e-9, below the specified tolerance of 1e-8.

## Independent norms

Nodal weights were reconstructed from the triangular mesh as one third of each incident triangle's area. Total weight equals the domain area (1 for the first three problems, 2 for Smith–Hutton). Independently recomputed norms match the logs at their displayed precision. Maximum absolute difference from printed norms is 3.915e-6 (rounding). The corrected Smith–Hutton reference agrees with the independent streamline formula within 2.8e-11 using saved coordinates; the error column satisfies phi minus reference within 9.1e-13.

| R | L1 | L2 | Linfinity | Iterations |
|---:|---:|---:|---:|---:|
| 1 | 0.0961671 | 0.237139 | 1.04170 | 25 |
| 2 | 0.0661196 | 0.203875 | 1.07612 | 9 |
| 3 | 0.0518362 | 0.188985 | 1.09416 | 5 |
| 4 | 0.0457619 | 0.183597 | 1.10184 | 3 |
| 5 | 0.0521905 | 0.201105 | 1.29836 | 3 |

## Conservation

Because saved numerical scalar values, velocities and coordinates are identical, any identical deterministic boundary-flux postprocessing yields the same conservation diagnostics as the archived fields. An independent trapezoidal boundary integration was also performed; this is not a claim of exact discrete conservation or an execution of the original MATLAB script.

## Scope

All four base problems passed field-level regression at the tested resolutions. This is not a proof of general convergence or verification on all finer grids. Timings are not compared across environments. A clean-clone CI run remains outstanding. The original deposited data remain unchanged and no additional numerical algorithm changes were made.
