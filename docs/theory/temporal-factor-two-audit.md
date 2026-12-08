# Second-stage temporal EFT: factor-of-two audit

## Status

The static hard-mode 1PI calculation and the one-loop soft temporal threshold audit are complete. Both support the half-normalized linear temporal coupling at the stated matching order. The remaining independent execution check is the native Mathematica/DRalgo comparison.

The supported action-normalized candidate is

\[
x_3=\frac{g^2\sqrt T\,a_1}{2(4\pi)^2},\qquad
x'_3=\frac{g'^2\sqrt T\,a_1}{2(4\pi)^2},
\]
\[
y_3=\frac{g^2T\,a_2}{2(4\pi)^2},\qquad
y'_3=\frac{g'^2T\,a_2}{2(4\pi)^2}.
\]

Detailed derivations and replay records:
- [Static hard temporal portal audit](static-temporal-portal-audit/README.md)
- [Soft temporal threshold audit](soft-temporal-threshold-audit/README.md)
- [DRalgo execution plan](dralgo-cross-check.md)

## Finite field-shift identity

The temporal part of the 3D action contains

\[
\mathcal L_{3,\mathrm{temporal}}\supset
x_3S_3A_0^aA_0^a+y_3S_3^2A_0^aA_0^a
+x'_3S_3B_0^2+y'_3S_3^2B_0^2.
\]

Under the field shift `S_3 = S'_3 + delta_3`, the action gives

\[
x'_3=x_3+2y_3\delta_3,\qquad y'_3=y_3,
\]

with the analogous relation in the U(1) sector. The 4D portal shift is
`a'_1 = a_1 + 2 a_2 delta`, with `delta_3 = delta/sqrt(T)`.
The printed 2026 linear matching formula changes by `4 y_3 delta_3`, while the displayed action requires `2 y_3 delta_3`. The half-normalized candidate satisfies the identity exactly in both SU(2) and U(1) sectors.

## Numerical and analytic validation

- Static hard 1PI derivation: the SU(2) and U(1) generator traces are both `1/2`, and their mixed trace vanishes.
- Evanescent hard sum-integral:
  \[
  (3-d)I_2\longrightarrow\frac{1}{8\pi^2}.
  \]
- Independent finite-mass holonomy routes: maximum absolute difference `2.22e-16` over `M/T = 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 4`.
- Soft threshold: four tests pass; two 65-digit synthetic fixtures give maximum scaled analytic/quadrature/shift discrepancy `2.17e-66`.
- At the `T = 120 GeV` fixture, the temporal contribution to the one-loop `bbar_1,3` changes from `-35.1366012` to `-17.5683006 GeV^(5/2)` when the candidate replaces the printed linear coefficient. The quadratic `y_i` contribution remains unchanged.

The 2021 Schicho et al. paper's printed `x_3` normalization is not used as confirmation of the candidate. Its `a_1^2` contribution to `y_3` agrees with the independent second-mass-derivative calculation; the linear-normalization issue is documented in the soft-threshold audit.

## Remaining work

1. Execute the pinned DRalgo comparison with Mathematica/GroupMath and preserve native outputs, versions, hardware and hashes.
2. Compare the tensor-to-action symmetry factors in that runtime against the static 1PI coefficients.
3. Once the runtime comparison agrees, update the complete second-stage matching record and determine whether the discrepancy is a printed coefficient error or a convention mismatch.

The present calculations cover the static one-loop temporal portal and Gaussian soft temporal threshold. They do not include a full phase-transition scan or gravitational-wave prediction.
