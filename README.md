# DStreaM — Discrete Streamline Method

Research software for convection-dominated transport, accompanying the paper [DStreaM: A Convective Term Approximation Approach That Corresponds to Pure Convection](https://doi.org/10.3390/math14030389), *Mathematics* 2026, 14(3), 389, by Kiril Shterev.

## Implementations

- [DStreaM Cartesian](Codes/DStreaM_Cartesian): structured grids.
- [DStreaM Unstructured](Codes/DStreaM_Unstructured): triangular unstructured meshes using Gmsh.
- [FVM](Codes/FVM): finite-volume reference solver (Upwind, Minmod, QUICK and Superbee).

## Build on Linux

A C++11 compiler and GNU Make are required. The unstructured implementation also requires the Gmsh C++ development library. On Debian/Ubuntu install `g++ make python3 libgmsh-dev`.

```sh
make -C Codes/DStreaM_Cartesian
make -C Codes/DStreaM_Unstructured
make -C Codes/FVM
```

The proposed v1.0.1 is a corrected distribution of the published supplementary software, not a new numerical method. The original paper data are preserved at [Zenodo](https://zenodo.org/records/18331392) and [Figshare](https://doi.org/10.6084/m9.figshare.31119316).

## Verification status

All three solvers have been compiled and executed from the review package on Linux. All 56 base-case fields were finite (20 Cartesian, 20 unstructured, 16 FVM). Superbee on Smith–Hutton reaches the iteration limit and is not a converged reference. Cartesian Smith–Hutton R=4 and R=5 differ from archived fields after restoring the intended weighted sector velocities. The author's unstructured diagnostic log agrees with archive-based reference diagnostics; field-by-field comparison and a fresh-clone CI run remain outstanding. See [verification](Documentation/UNSTRUCTURED_VERIFICATION.md) and [changes](CHANGELOG.md).

**Preparation status:** the base-case meshes, full plotting scripts, derivations and release assets are being staged. Until these are present, use the original deposits for the complete supplementary data. No public release has been made.

## Licensing and citation

Original author-owned software and scripts in this distribution are MIT-licensed; author-owned scientific documentation, meshes, input data, derivations and reference results are CC BY 4.0. External dependencies retain their own licenses. The original deposits retain their published licenses. See [LICENSE](LICENSE), [data license](LICENSE-CC-BY-4.0.md) and [CITATION.cff](CITATION.cff).

Please cite the original article when using DStreaM for scientific work.
