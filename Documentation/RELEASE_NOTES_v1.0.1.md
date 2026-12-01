# DStreaM v1.0.1

Corrected and reorganized research software accompanying Kiril Shterev, *DStreaM: A Convective Term Approximation Approach That Corresponds to Pure Convection*, Mathematics 2026, 14(3), 389. DOI: https://doi.org/10.3390/math14030389.

## Contents

- C++11 Cartesian and unstructured DStreaM solvers and FVM reference implementation.
- Four benchmark problems, base meshes, Python verification tools, MATLAB postprocessing, Mathematica derivation.
- Separate ZIP archives of original reference results, one per benchmark. Extract these in the repository root as needed.
- SHA256SUMS for the downloadable data archives.

## Corrections

Restored weighted sector velocities in the Cartesian solver, corrected the Smith–Hutton analytical reference, applied absolute-velocity tests, and added denominator and array-capacity safeguards. Original iteration criteria and norm integration remain unchanged. Portable Makefiles and removal of the third-party conversion helper improve portability. See CHANGELOG.md and Documentation/SMITH_HUTTON_REFERENCE.md.

## Verification and limitations

All three solvers passed clean-checkout build and 56 base-case execution/finite-field checks on Ubuntu 24.04. Unstructured base-case numerical fields match the recorded original scalar values at every node. Cartesian Smith–Hutton R=4 and R=5 differ from archived fields after the approved velocity correction. Superbee reaches the iteration limit for the Smith–Hutton base case. These checks do not establish convergence or accuracy on every mesh. DStreaM is generally non-conservative on nonuniform meshes or for nonconstant velocity fields; see the article and verification documentation.

Original archived reference data are preserved, including historical Smith–Hutton reference/error columns. Corrected norms are provided separately under Verification. The four reference archives are generated from the original deposit using the recorded MD5 and per-file SHA-256 checks.

Author-owned software: MIT. Author-owned scientific materials: CC BY 4.0. External dependencies retain their respective licenses.

Original deposit: https://zenodo.org/records/18331392 ; https://doi.org/10.6084/m9.figshare.31119316
