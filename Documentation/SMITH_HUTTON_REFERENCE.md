# Smith-Hutton analytical reference correction

For pure convection on [-1,1] x [0,1], the exact scalar reference is
`1+tanh(alpha*(1-2*sqrt(x*x+y*y-x*x*y*y)))`. The streamline invariant is
`x*x+y*y-x*x*y*y`. Numerical initial and boundary values and the half-domain
case are unchanged. Original published data are preserved.

The reference-only change was verified not to change the nine structured
base-case scalar fields. For unstructured meshes, the author's two runs
reproduce all 20 original numerical fields exactly at saved precision; see
[UNSTRUCTURED_VERIFICATION.md](UNSTRUCTURED_VERIFICATION.md). All three
solvers have been compiled and exercised. See the [change log](../CHANGELOG.md)
for the separate author-approved velocity and safety corrections.

The archived Smith-Hutton fields were re-evaluated independently. The CSV
files in Verification contain the full-domain quadrature and the regression
on the four finest grids. These are not revised published tables. Historical
MATLAB scripts have not been executed. Four FVM relaxation trials contain
out-of-range or nonfinite values. Superbee reaches the iteration limit in
the base case. The original C++ norm integration is intentionally unchanged.
