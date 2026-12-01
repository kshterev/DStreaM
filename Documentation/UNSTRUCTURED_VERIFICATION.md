# Unstructured DStreaM verification — 2026-12-01

The author compiled and executed the prepared review package locally. The supplied summary log reports PASS for all four base cases (five R values each), including finite-field and invalid-denominator checks. The review package was tested, not a fresh clone of the GitHub commit; exact source identity and compiler/Gmsh versions are not established by this log.

For step, double-step and sinusoidal profiles, all 15 printed result lines match the corresponding original supplementary archive first-run logs exactly, excluding execution time. For Smith–Hutton all five iteration counts and residuals match the original logs; L1, L2 and Linfinity match the independent re-evaluation of the archived fields with the corrected analytical solution, at the displayed precision.

| R | L1 | L2 | Linfinity | Iterations |
|---|---:|---:|---:|---:|
| 1 | 0.0961671 | 0.237139 | 1.04170 | 25 |
| 2 | 0.0661196 | 0.203875 | 1.07612 | 9 |
| 3 | 0.0518362 | 0.188985 | 1.09416 | 5 |
| 4 | 0.0457619 | 0.183597 | 1.10184 | 3 |
| 5 | 0.0521905 | 0.201105 | 1.29836 | 3 |

The 31 x 31 nominal meshes contain 1234 nodes and 2346 triangles; the 41 x 21 Smith–Hutton mesh contains 1096 nodes and 2070 triangles. The full scalar-field files from the local run have not been compared directly, so this is a successful execution and printed-diagnostic regression check, not a proof of field-level identity or general convergence. Timings are not compared across environments.

Original published data remain unchanged. No additional numerical algorithm changes were made.
