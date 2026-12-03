# Contributing to DStreaM

Thank you for your interest in reproducible computational research. This repository welcomes bug reports, independent benchmark reproduction, documentation improvements and well-supported numerical or software contributions.

## Reporting an issue

Use [GitHub Issues](https://github.com/kshterev/DStreaM/issues). Include:

- Version or commit SHA, operating system, compiler version and Gmsh version where applicable.
- Solver, benchmark, mesh, stencil range and input settings.
- Steps or commands to reproduce the issue; expected and observed behavior.
- Relevant logs, iteration counts, residuals or error norms. Share only information you are authorized to disclose.

Please distinguish a numerical discrepancy from a software failure and report nonconvergence explicitly. For substantial files, provide an appropriate public research-data link instead of committing generated outputs.

## Proposing a change

Discuss substantial numerical changes in an issue before submitting a pull request. Keep changes focused, document the mathematical rationale and include relevant tests. Avoid changing published reference fields, numerical parameters or convergence criteria without an explicit explanation and comparison. Preserve existing scientific provenance and distinguish corrections from new results.

On Linux, build and test from the repository root:

```bash
make -C Codes/DStreaM_Cartesian
make -C Codes/DStreaM_Unstructured
make -C Codes/FVM
python3 tools/verify_base_cases.py --solver DStreaM_Cartesian
python3 tools/verify_base_cases.py --solver DStreaM_Unstructured
python3 tools/verify_base_cases.py --solver FVM
```

These automated checks cover execution and finite values; a change to the numerical method requires additional accuracy, stability and convergence evidence appropriate to its scope.

## Licensing and citation

Submit only material that you have permission to contribute under the repository's applicable licensing terms: [MIT](LICENSE) for original software and [CC BY 4.0](LICENSE-CC-BY-4.0.md) for scientific materials. Identify external dependencies and third-party material with their respective licenses. Cite the associated paper using [CITATION.cff](CITATION.cff).

Contributions are reviewed by the maintainer; submission does not imply acceptance or a commitment to a release date.
