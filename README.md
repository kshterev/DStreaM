# DStreaM — Discrete Streamline Method

[![Build and verify base cases](https://github.com/kshterev/DStreaM/actions/workflows/verify.yml/badge.svg)](https://github.com/kshterev/DStreaM/actions/workflows/verify.yml)

Research software for numerical approximation of convection-dominated transport. DStreaM uses local streamline-aligned sectors to approximate convective transport on structured and unstructured grids.

**Associated publication:** Kiril Shterev, [DStreaM: A Convective Term Approximation Approach That Corresponds to Pure Convection](https://doi.org/10.3390/math14030389), *Mathematics* 2026, 14(3), 389.

## Implementations

| Solver | Description |
|---|---|
| [DStreaM Cartesian](Codes/DStreaM_Cartesian) | Structured Cartesian grids, stencil range R=1–5 |
| [DStreaM Unstructured](Codes/DStreaM_Unstructured) | Triangular meshes with Gmsh, stencil range R=1–5 |
| [FVM](Codes/FVM) | Upwind, Minmod, QUICK and Superbee reference schemes |

## Quick start (Linux)

Install a C++ compiler, GNU Make, Python 3 and the Gmsh C++ development library. For Debian/Ubuntu:

```bash
sudo apt-get update
sudo apt-get install g++ make python3 libgmsh-dev
git clone https://github.com/kshterev/DStreaM.git
cd DStreaM
make -C Codes/DStreaM_Cartesian
make -C Codes/DStreaM_Unstructured
make -C Codes/FVM
```

Run a base case without overwriting reference data:

```bash
python3 tools/run_case.py Benchmarks/04_Smith_Hutton/Smith_Hutton_profile_problem_DStreaM
```

Run the four base cases for each solver:

```bash
python3 tools/verify_base_cases.py --solver DStreaM_Cartesian
python3 tools/verify_base_cases.py --solver DStreaM_Unstructured
python3 tools/verify_base_cases.py --solver FVM
```

Results and logs are saved to isolated directories under `runs/`. The base cases do not require external reference data. Some historical plotting scripts require MATLAB and additional archived data; see the benchmark folders.

## Scientific benchmarks

| Problem | Materials |
|---|---|
| Step profile | [01_Step_Profile](Benchmarks/01_Step_Profile) |
| Double-step profile | [02_Double_Step_Profile](Benchmarks/02_Double_Step_Profile) |
| Sinusoidal profile | [03_Sinusoidal_Profile](Benchmarks/03_Sinusoidal_Profile) |
| Smith–Hutton | [04_Smith_Hutton](Benchmarks/04_Smith_Hutton) |

### Representative numerical results

The following figure shows the independently verified L1 errors for the unstructured base cases (not a reproduction of a published figure). R denotes the stencil range. The Smith–Hutton reference is corrected as described below. Increasing R can reduce numerical diffusion, but improvement is not necessarily monotonic for every case.

![Verified unstructured base-case L1 errors versus stencil range](Documentation/unstructured_L1.svg)

### Reproducibility and verification

- Clean-checkout GitHub Actions on Ubuntu 24.04: [all three builds and 56 base-case execution/finite-field checks passed](https://github.com/kshterev/DStreaM/actions/runs/46645071089).
- Unstructured: all 20 distinct base-case numerical fields reproduced the original archived scalar values at every recorded node in two independent local runs (40 fields). See [field verification](Documentation/UNSTRUCTURED_VERIFICATION.md).
- Cartesian and FVM: 27 of 36 files were byte-identical to the original archive; another seven were identical in the physical domain. Cartesian Smith–Hutton R=4 and R=5 differ after restoring the intended weighted velocity averaging.
- Superbee for Smith–Hutton reaches the iteration limit. A successful execution/finite-field check does not imply convergence.
- See [base-case verification](Documentation/BASE_CASE_VERIFICATION.md), [Smith–Hutton reference correction](Documentation/SMITH_HUTTON_REFERENCE.md), [changes](CHANGELOG.md) and [verification data](Verification).

## Analytical derivation

[Mathematica notebook and PDF](Derivations) for the convection approximation in barycentric coordinates.

## Original publication data and release preparation

The original supplementary archive is preserved at [Zenodo](https://zenodo.org/records/18331392) and [Figshare](https://doi.org/10.6084/m9.figshare.31119316). Proposed v1.0.1 contains the author-approved corrections; it does not overwrite the original data. The four reference-data ZIP files are prepared for publication as release assets. Until the release is available, retrieve the original archive from Zenodo and generate the separate archives with:

```bash
python3 tools/build_release_assets.py DStreaM_paper_suplementary_materials.zip
```

The script verifies the original MD5 and individual SHA-256 values against the [compressed provenance manifest](Documentation/original_manifest.csv.gz). Extract the resulting data ZIPs from the repository root as needed; the data retain their historical benchmark directory structure.

## License and citation

Author-owned software and scripts in this distribution are [MIT](LICENSE); author-owned scientific documentation, derivations, figures, input data, meshes and reference results are [CC BY 4.0](LICENSE-CC-BY-4.0.md). External dependencies retain their respective licenses. The original deposited materials retain their original licenses. No linked Gmsh binaries are distributed.

If you use DStreaM, please cite the original paper using [CITATION.cff](CITATION.cff) or DOI [10.3390/math14030389](https://doi.org/10.3390/math14030389).
