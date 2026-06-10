# Super Simplified Notebook Methods

This folder contains stripped-down Mathematica workflows for the three thesis notebooks that are currently locked as simplified candidates.  The goal is not to preserve the old engineering scaffolding, but to preserve the physics and the final plot-producing logic.  Supplementary Python scripts are included only for proxy plots and fast diagnostic checks.

## Shared conventions

- Units: `c = G_infinity = M = 1`.
- Lengths: all radii, impact parameters, and screen coordinates are in `G_infinity M`.
- Scalar notation: `Phi` is the Brans-Dicke scalar.
- Azimuth notation: `phi` is photon azimuth or accumulated azimuth.
- Angular velocity notation: `Omega` is matter orbital angular velocity.
- Thesis focus: `omega > -4/3`.
- Formal continuation: `-3/2 < omega < -4/3`, used only when explicitly stated.

## Notebook 1

`BD_GeometryPhotonShadow_Simplified.wl` computes the geometric baseline:

- Brans-Dicke metric functions `f`, `g`, `h`.
- Singular boundary `r_sing = 2 eta`.
- Formal photon sphere `r_ph = eta (1 + A - B)`.
- Physical photon sphere only where it is exterior.
- Shadow impact scale `b_sh = sqrt(h/f)` evaluated at `r_ph`.

The notebook is analytic in `omega`; no geodesic integration is used.

## Notebook 2

`BD_ImageFormationGeometricWindows_Simplified.wl` computes geometric image windows:

- Direct photon branch from `r_source` to `r_observer`.
- Turning photon branch parameterized by the radial turning point `r0`.
- Observer-window condition from the source-observer-screen geometry.
- Screen map `alpha = b cos eta`, `beta = b sin eta`.

Important numerical methods:

- `r = r0 + u^2` regularizes the turning integral.
- Logarithmic near-boundary sampling improves resolution near `r_ph` or `r_sing`.
- Interpolation inverts sampled branch data.
- Segment splitting prevents false lines across angular discontinuities.

## Notebook 3

`BD_FluxProfiles_Simplified.wl` computes emitted Novikov-Thorne flux profiles:

- Circular timelike orbit conditions are checked before using any point.
- The physical inner edge is the left edge of the outer stable timelike circular-orbit branch.
- For `omega > -4/3`, this is interpreted as the matter ISCO/inner disk edge.
- For `-3/2 < omega < -4/3`, the plotted curve is a formal continuation from `r_sing + epsilon` when no finite exterior ISCO is selected.
- The flux uses the locked metric factor `sqrt(f g h)`.
- Dashed vertical markers show `r_in` for physical curves and `2 eta` for formal subcritical curves.

The TeX documentation files in this folder give the derivations and notebook-function mapping in appendix-ready form.  In the thesis, the appendix can cite the repository URL and commit hash instead of printing the full notebook source.
