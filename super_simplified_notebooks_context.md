# Super Simplified Notebooks Context

This folder contains stripped-down Mathematica notebooks that preserve the locked Brans-Dicke physics while removing most exploratory scaffolding.  It also contains small diagnostic Python scripts used for fast visual checks and proxy plots.  The Mathematica files listed as canonical below are the thesis reproducibility targets.

## Current Files

- `BD_GeometryPhotonShadow_Simplified.wl`
- `BD_ImageFormationGeometricWindows_Simplified.wl`
- `BD_FluxProfiles_Simplified.wl`

## Supplementary Files

- `BD_FluxProfiles_Simplified_exp.wl`: export-enabled flux-profile variant; outputs are written to `./outputs`.
- `bd_flux_image_inner_zoom.py`: fast near-inner flux-image diagnostic prototype.
- `make_simple_shadow_proxy_plots.py`: simple shadow-scale proxy plot generator.
- `requirements.txt`: Python dependencies for the diagnostic scripts.

The supplementary scripts are not replacements for the canonical Mathematica workflows unless their outputs are explicitly cross-checked.

## Source Priority

Notebook 1 source:

- `SanityChecks/Finals/Notebook_1_Geometry_Geodesic_Baseline/notebook/BD_MasterTruth_GeometryGeodesicBaseline_v3.wl`

Notebook 2 source:

- `Final_Final/notebook/simplified notebooks/BD_ImageFormation_GeometricWindows_v8_multiOmega_singleEpsilon_simplified.wl`

Notebook 3 source:

- `Final_Final/notebook/simplified notebooks/BD_FluxProfiles_v7_metricFactorCompare_simplified.wl`

For Notebook 3, only the locked `sqrt(f g h)` emitted-flux line should remain. The `sqrt(h/g)` comparison branch and dashed comparison curves must be removed.

## Global Conventions

- `c = G_infinity = M = 1`
- `G_infinity := Phi0^-1`
- `Phi` is reserved for the Brans-Dicke scalar field
- `phi` denotes azimuthal angle or accumulated azimuth
- `Omega` denotes orbital angular velocity
- lengths are interpreted in asymptotic units `G_infinity M`

## Shared Geometry

The metric is

```text
ds^2 = -f dt^2 + g dr^2 + h (dtheta^2 + sin^2(theta) dphi^2)
```

with

```text
f = X^A
g = X^B
h = r^2 X^(1+B)
X = 1 - 2 eta/r
```

and

```text
Phi0(omega) = (2 omega + 4)/(2 omega + 3)
A(omega) = sqrt((2 omega + 4)/(2 omega + 3))
B(omega) = -((omega + 1)/(omega + 2)) A(omega)
eta(omega) = M/A(omega)
r_sing(omega) = 2 eta(omega)
```

The thesis-focus regime is `omega > -4/3`. The broader formal branch is `omega > -3/2`.

## Notebook 1: Geometry

Keep:

- `r_ph(omega) = eta(1 + A - B)`
- `b_sh(omega) = sqrt(h/f)` at `r = r_ph`
- physical branch restricted to `omega > -4/3`
- Schwarzschild references `r_ph = 3M` and `b_sh = 3 sqrt(3) M`
- final two-panel plot

Remove:

- exports
- path logic
- sampled data tables
- run-status prints

## Notebook 2: Geometric Image Windows

Keep:

- direct accumulated-azimuth branch `phi_dir(b)`
- turning branch `phi_turn(b)`
- observer-window family `phi_obs^(k)(eta; i)`
- window bounds `phi_min^(k)` and `phi_max^(k)`
- image curves from `phi_branch(b, omega) = phi_obs^(k)(eta; i)`
- screen map `alpha = b cos eta`, `beta = b sin eta`

Mathematica-specific methods:

- lower-bound offsets near singular or photon-sphere radii
- `u^2 + r0` substitution for the turning integral
- interpolation for branch inversion
- segment splitting to avoid false line connections

## Notebook 3: Flux Profiles

Keep:

- circular orbit quantities `Omega`, `E`, and `L`
- admissibility checks `X > 0`, `Omega^2 > 0`, and `f - h Omega^2 > 0`
- outer stable timelike branch inner edge
- fixed-`L` effective-potential stability test
- emitted Novikov-Thorne flux with metric factor `sqrt(f g h)`

Remove:

- `sqrt(h/g)` comparison branch
- dashed comparison curves
- export and filename logic
- status printing
