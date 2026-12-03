# Research and development roadmap

DStreaM is a research software project accompanying the published discrete streamline method. This document describes intended research directions, not a commitment to particular dates, accuracy levels, performance gains or implementation choices.

## Current release

[v1.0.1](https://github.com/kshterev/DStreaM/releases/tag/v1.0.1) provides the published convection benchmarks, structured and unstructured implementations, FVM reference schemes, analytical derivation and regression verification. Known limitations and corrections are documented in [Documentation](Documentation).

## Near-term maintenance and reproducibility

- Maintain portable builds and automated base-case checks.
- Improve usage instructions, benchmark postprocessing and regression coverage.
- Document independent reproduction results, including unsuccessful cases and environment differences.
- Investigate accuracy, conservation and convergence across mesh resolutions and stencil choices.

## Prospective research directions

- Extensions of the discrete streamline approach to broader convection and convection–diffusion problems.
- Investigation of stability, accuracy and conservation for time-dependent transport.
- Research into coupling streamline-based approximations with pressure-based CFD methods, including the SIMPLE-TS framework.
- Investigation of applicability to viscous, compressible and heat-conducting flows.
- Parallel implementation and performance assessment on suitable HPC platforms.

These are prospective research objectives. The current public code does not constitute a validated general Navier–Stokes solver, and ongoing unpublished implementations and algorithmic details are outside the scope of this release. Future public code and data will be considered separately after scientific review and appropriate publication.

## Collaboration

Independent reproduction, numerical-method comparisons and constructive technical feedback are welcome. See [CONTRIBUTING.md](CONTRIBUTING.md). Please cite the associated publication when using the method in research.
