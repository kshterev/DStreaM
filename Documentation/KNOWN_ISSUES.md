# Cartesian solver corrections and reproducibility

The author confirmed two corrections to the Cartesian DStreaM implementation on 2026-12-01. The original published archive is preserved unchanged.

1. Coefficient calculation: restore `ua = 0.25 * (2 * u(I0) + u(I1) + u(I2))` and the corresponding expression for `va`.
2. Sector selection: restore `u_field_average_sector_tmp = 0.25*(2*u(I0) + u(I1_check) + u(I2_check))` and the corresponding expression for `v_field_average_sector_tmp`.

The corrected local Cartesian solver builds with g++ and runs the Smith–Hutton base case (41 × 21). Comparing saved scalar values at 840 coordinates inside the physical domain with the original archived output gives mean absolute differences of 0, 0, 0, 4.003891741e-7 and 0.05161472169 for R=1 through 5, respectively. The maximum absolute difference is 2.500955680e-5 for R=4 and 2 for R=5. The R=5 discrepancy remains unresolved. This is not a fully verified release; original reference outputs must not be overwritten.
