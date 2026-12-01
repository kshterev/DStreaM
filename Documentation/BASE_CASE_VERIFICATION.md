# Base-case verification

All three solvers were compiled and exercised locally. The first clean-checkout [GitHub Actions run](https://github.com/kshterev/DStreaM/actions/runs/46645071089), commit `f5eeb6e342985ccfb52cd1b0b9f7349c44be12bd`, completed successfully on Ubuntu 24.04: 20 Cartesian, 20 unstructured and 16 FVM fields, all finite, with no invalid-denominator diagnostics. All three jobs saved output artifacts.

The structured [field comparison](../Verification/base_case_comparison.csv) and [unstructured field comparison](../Verification/DStreaM_Unstructured_field_verification.csv) are independent local comparisons with the original deposited archive. Two unstructured runs reproduced all 20 original numerical fields exactly at recorded precision. See [unstructured verification](UNSTRUCTURED_VERIFICATION.md).

Known limitations: Cartesian Smith–Hutton R=4 and R=5 differ from archived fields after restoring the intended weighted velocity averaging. FVM Superbee reaches the iteration limit for Smith–Hutton. The CI finite-field check is not a proof of convergence or accuracy on all grids. Historical MATLAB scripts have not been executed.
