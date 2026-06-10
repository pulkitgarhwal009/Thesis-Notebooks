# Brans-Dicke Thesis Notebooks

This repository contains the compact, thesis-facing computational workflows used for the Brans-Dicke geometry, image-formation, and thin-disk flux calculations.  The files are intentionally stripped down from the working research notebooks: they preserve the equations, branch choices, numerical checks, and plot-producing logic, while removing most exploratory scaffolding.

## Repository Description

Super-simplified Mathematica and Python workflows for Brans-Dicke compact-object geometry, photon image windows, and Novikov-Thorne thin-disk flux diagnostics used in a thesis application chapter.

## Canonical Mathematica Workflows

- `BD_GeometryPhotonShadow_Simplified.wl`: geometry, singular surface, external photon sphere, and shadow-impact scale.
- `BD_ImageFormationGeometricWindows_Simplified.wl`: direct/turning photon branches, observer windows, and screen image curves.
- `BD_FluxProfiles_Simplified.wl`: emitted Novikov-Thorne flux profiles with the locked `sqrt(f g h)` metric prefactor.

These three files are the primary reproducibility targets for the thesis appendix.

## Supplementary Diagnostics

- `BD_FluxProfiles_Simplified_exp.wl`: export-enabled flux-profile variant that writes to `./outputs/fluxplot.png`.
- `bd_flux_image_inner_zoom.py`: Python diagnostic prototype for fast near-inner flux-image and image-order visibility tests.
- `make_simple_shadow_proxy_plots.py`: Python helper for simple shadow-scale proxy plots; by default it writes to `./outputs/observational_constraints`.

The Python scripts are diagnostic/proxy tools.  They are useful for checking visual behavior and parameter sensitivity, but they should not be treated as replacements for the canonical Mathematica workflows unless explicitly cross-checked.

## Appendix Notes

- `appendix_super_simplified_notebooks.tex`: single appendix include file.
- `notebook1_geometry_photon_shadow_theory.tex`: theory and implementation map for the geometry notebook.
- `notebook2_image_formation_geometric_windows_theory.tex`: theory and implementation map for image windows.
- `notebook3_flux_profiles_theory.tex`: theory and implementation map for flux profiles.
- `super_simplified_references.bib`: references used by the appendix notes.

## Conventions

- Units: `c = G_infinity = M = 1`.
- Lengths: radii, impact parameters, and screen coordinates are in `G_infinity M`.
- `Phi` denotes the Brans-Dicke scalar field.
- `phi` denotes azimuthal angle or accumulated photon azimuth.
- `Omega` denotes orbital angular velocity.
- Thesis-focus branch: `omega > -4/3`.
- Formal continuation branch: `-3/2 < omega < -4/3`, used only when explicitly stated.
- Flux-profile notebook: the locked Novikov-Thorne metric factor is `sqrt(f g h)`.

## Python Requirements

The Python scripts require:

```bash
pip install -r requirements.txt
```

Typical usage:

```bash
python make_simple_shadow_proxy_plots.py
python bd_flux_image_inner_zoom.py --omega -1.35 --output-set screen --no-pdf
```

Generated files are written under `outputs/` by default and are ignored by Git.

## Thesis Citation

In the thesis appendix, cite the repository URL and, ideally, a commit hash or release tag.  The appendix should summarize the equations and workflow; the repository provides the executable source files.
