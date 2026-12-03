# Changelog

## Unreleased

- Update public release links and add contribution guidelines and a research roadmap. No numerical code changes.

## v1.0.1 — 2026-12-03

Author-approved changes, 2026-12-01:

- Restore the weighted sector velocity in Cartesian sector selection and coefficient calculation.
- Correct the pure-convection Smith–Hutton reference using the streamline invariant x² + y² − x²y² in the three solvers and associated analysis scripts. Preserve numerical initialization and boundary values.
- Use absolute velocity components in the nonzero-velocity test for both DStreaM solvers.
- Guard positive finite coefficient denominators; retain the previous scalar value and emit a diagnostic when invalid.
- Terminate on stencil-array capacity overflow; guard the temporary Cartesian neighbor array.
- Retain the original norm integration, range restriction, float arithmetic for sector selection, and convergence criteria.
- Replace third-party integer conversion helper with std::to_string and use portable Makefiles. No linked binaries are distributed.
- Re-license the author's software under MIT, and author-owned scientific materials under CC BY 4.0.

Original deposited files and published numerical outputs remain unchanged. The half-domain Smith–Hutton case is not modified. See the verification documentation for known discrepancies and test limitations.

## Original publication

Mathematics 2026, 14(3), 389. DOI: 10.3390/math14030389.
Original supplementary archive: https://zenodo.org/records/18331392
