"""
Fast Python prototype for Brans-Dicke near-inner flux-image diagnostics.

This ports the diagnostic logic from the Mathematica v5/v6 notebooks:
- same BD metric convention
- same circular-orbit consistency filter
- same locked Novikov-Thorne metric prefactor sqrt(f g h)
- same redshift factor for observed flux
- same image-order screen condition

The main numerical difference is intentional: this script uses fixed vectorized
quadrature and curve rendering for fast diagnostics. It is meant to diagnose
inner image geometry and per-order visibility, not to replace the final
high-precision Mathematica exports without cross-checks.
"""

from __future__ import annotations

import argparse
import math
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Callable

import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap


SCRIPT_DIR = Path(__file__).resolve().parent
FINAL_ROOT = SCRIPT_DIR.parents[2]
EXPORT_DIR = FINAL_ROOT / "exports" / "Figures" / "Python_InnerZoom"


CUSTOM_CMAPS = {
    "bd_spacefire": [
        "#17233a",
        "#23429a",
        "#6d2f8f",
        "#c13c64",
        "#f47b20",
        "#fff17a",
    ],
    "bd_ember": [
        "#23170f",
        "#5c2418",
        "#a23b2a",
        "#e66b1f",
        "#f8bd3d",
        "#fff4b0",
    ],
    "bd_paperwarm": [
        "#284ec4",
        "#2fa7e8",
        "#f6f0a8",
        "#f18b2c",
        "#c8262e",
    ],
    "bd_icefire": [
        "#12233d",
        "#1e66c2",
        "#7ed9ff",
        "#fff2a8",
        "#f26b38",
    ],
}


def flux_colormap(name: str):
    if name in CUSTOM_CMAPS:
        return LinearSegmentedColormap.from_list(name, CUSTOM_CMAPS[name], N=256)
    return plt.get_cmap(name)


@dataclass
class Config:
    omega: float = -1.35
    observer_radius: float = 5000.0
    inclination_deg: float = 80.0
    disk_outer_radius: float = 15.0
    disk_inner_offset: float = 1.0e-5
    flux_inner_offset: float = 1.0e-5
    source_inner_offset: float = 1.0e-5
    source_span: float = 0.45
    source_samples: int = 22
    source_log_samples: int = 42
    flux_integration_step: float = 0.01
    flux_near_inner_samples: int = 70
    flux_near_inner_span: float = 0.40
    flux_plot_lower_cut: float = 1.0e-18
    red_samples: int = 96
    green_samples: int = 120
    turning_log_samples: int = 120
    turning_inner_offset: float = 1.0e-12
    turning_log_max_offset: float = 0.35
    eta_samples: int = 900
    direct_radial_samples: int = 420
    turning_quad_samples: int = 96
    k_orders: tuple[int, ...] = (0, 1, 2)
    log_flux_floor_fraction: float = 1.0e-8
    gamma_flux_exponent: float = 0.35
    zoom_quantile_low: float = 0.005
    zoom_quantile_high: float = 0.995
    zoom_padding_fraction: float = 0.18
    zoom_min_half_width: float = 1.10
    zoom_segment_max_fraction: float = 0.08
    filled_triangle_max_fraction: float = 0.08
    paper_contour_levels: int = 30
    paper_contour_line_levels: int = 0
    paper_colormap: str = "inferno"
    paper_show_colorbar: bool = True
    paper_grid_size: int = 650
    paper_smoothing_passes: int = 1
    raster_interpolation: str = "bicubic"
    screen_grid_size: int = 650
    screen_b_samples: int = 640
    screen_r_samples: int = 760
    screen_u_samples: int = 600
    screen_half_width: float = 0.0
    screen_min_flux_fraction: float = 0.0
    screen_include_k2: bool = False
    screen_flux_stretch: str = "linear"
    screen_flux_gamma: float = 0.45
    screen_flux_log_floor_fraction: float = 1.0e-5
    screen_flux_asinh_softening: float = 0.02
    screen_flux_percentile: float = 99.5
    screen_output_prefix: str = "InnerScreenFlux"
    screen_title_scope: str = "near-inner"
    image_dpi: int = 300
    export_pdf: bool = True
    export_dir: Path = EXPORT_DIR
    export_base_name: str = "BD_FluxImage_SingleOmega_py_innerZoom"
    output_set: str = "screen"
    verbose: bool = True


def finite(x: float | np.ndarray) -> bool:
    return bool(np.all(np.isfinite(x)))


def omega_tag(w: float) -> str:
    return f"{w:.5f}".replace("-", "m").replace(".", "p")


def log_offsets(min_offset: float, max_offset: float, n: int) -> np.ndarray:
    if min_offset <= 0 or max_offset <= min_offset or n < 2:
        return np.array([], dtype=float)
    return np.exp(np.linspace(np.log(min_offset), np.log(max_offset), n))


class BransDickeModel:
    def __init__(self, cfg: Config):
        self.cfg = cfg
        self.w = float(cfg.omega)
        self.inc = math.radians(cfg.inclination_deg)
        self._gauss_x, self._gauss_w = np.polynomial.legendre.leggauss(
            cfg.turning_quad_samples
        )

    @property
    def A(self) -> float:
        return math.sqrt((2.0 * self.w + 4.0) / (2.0 * self.w + 3.0))

    @property
    def B(self) -> float:
        return -((self.w + 1.0) / (self.w + 2.0)) * self.A

    @property
    def eta(self) -> float:
        return 1.0 / self.A

    @property
    def r_sing(self) -> float:
        return 2.0 * self.eta

    @property
    def r_ph(self) -> float:
        return self.eta * (self.A - self.B + 1.0)

    @property
    def subcritical(self) -> bool:
        return -1.5 < self.w < -4.0 / 3.0

    @property
    def admissible_lower_bound(self) -> float:
        return max(self.r_sing, self.r_ph)

    def base(self, r):
        return 1.0 - 2.0 * self.eta / np.asarray(r)

    def f(self, r):
        return self.base(r) ** self.A

    def g(self, r):
        return self.base(r) ** self.B

    def h(self, r):
        r = np.asarray(r)
        return (self.base(r) ** (1.0 + self.B)) * r**2

    def omega_sq(self, r):
        r = np.asarray(r)
        return (
            self.A
            * self.eta
            * self.base(r) ** (self.A - self.B - 1.0)
            / (r**2 * (r + self.eta * (self.B - 1.0)))
        )

    def omega_orbit(self, r):
        osq = self.omega_sq(r)
        return np.sqrt(osq)

    def orbit_denominator(self, r):
        return self.f(r) - self.omega_sq(r) * self.h(r)

    def specific_energy(self, r):
        return self.f(r) / np.sqrt(self.orbit_denominator(r))

    def specific_angular_momentum(self, r):
        return self.omega_orbit(r) * self.h(r) / np.sqrt(self.orbit_denominator(r))

    def physical_circular_orbit(self, r: float | np.ndarray) -> np.ndarray:
        r_arr = np.asarray(r, dtype=float)
        with np.errstate(all="ignore"):
            base = self.base(r_arr)
            osq = self.omega_sq(r_arr)
            den = self.orbit_denominator(r_arr)
            ell = self.specific_angular_momentum(r_arr)
            mask = (
                np.isfinite(base)
                & np.isfinite(osq)
                & np.isfinite(den)
                & np.isfinite(ell)
                & (base > 0)
                & (osq > 0)
                & (den > 0)
                & (ell > 0)
            )
        return mask

    def metric_factor(self, r):
        with np.errstate(all="ignore"):
            val = np.sqrt(self.f(r) * self.g(r) * self.h(r))
        return val

    def turning_impact_parameter(self, r):
        r = np.asarray(r, dtype=float)
        exponent = (1.0 + self.B - self.A) / 2.0
        with np.errstate(all="ignore"):
            val = r * np.exp(exponent * np.log(self.base(r)))
        return val

    def photon_radicand(self, r, b):
        with np.errstate(all="ignore"):
            return 1.0 / (b**2 * self.f(r)) - 1.0 / self.h(r)

    def direct_integrand(self, r, b):
        arg = self.photon_radicand(r, b)
        with np.errstate(all="ignore"):
            val = np.sqrt(self.g(r)) / (self.h(r) * np.sqrt(np.maximum(arg, 1.0e-300)))
        return np.where(np.isfinite(val) & (arg >= -1.0e-24), val, np.nan)

    def turning_integrand_u(self, u, r0, b):
        r = u * u + r0
        arg = self.photon_radicand(r, b)
        with np.errstate(all="ignore"):
            val = (2.0 * u * np.sqrt(self.g(r))) / (
                self.h(r) * np.sqrt(np.maximum(arg, 1.0e-300))
            )
        return np.where(np.isfinite(val) & (arg >= -1.0e-22), val, np.nan)

    def one_plus_z(self, r: float, alpha: np.ndarray) -> np.ndarray:
        b_photon = -np.asarray(alpha) * math.sin(self.inc)
        omega_val = float(self.omega_orbit(r))
        den = float(self.f(r) - self.omega_sq(r) * self.h(r))
        if not np.isfinite(omega_val) or not np.isfinite(den) or den <= 0:
            return np.full_like(np.asarray(alpha, dtype=float), np.nan)
        return (1.0 + omega_val * b_photon) / math.sqrt(den)

    def one_plus_z_array(self, r: np.ndarray, alpha: np.ndarray) -> np.ndarray:
        r_arr = np.asarray(r, dtype=float)
        alpha_arr = np.asarray(alpha, dtype=float)
        b_photon = -alpha_arr * math.sin(self.inc)
        with np.errstate(all="ignore"):
            omega_val = self.omega_orbit(r_arr)
            den = self.f(r_arr) - self.omega_sq(r_arr) * self.h(r_arr)
            z = (1.0 + omega_val * b_photon) / np.sqrt(den)
        return np.where(np.isfinite(z) & (den > 0), z, np.nan)


def fixed_l_effective_potential(model: BransDickeModel, r_eval, r_orbit):
    ell = model.specific_angular_momentum(r_orbit)
    return model.f(r_eval) * (1.0 + ell * ell / model.h(r_eval))


def stability_second_derivative(model: BransDickeModel, r_orbit: float) -> float:
    delta = max(1.0e-4, 1.0e-4 * r_orbit)
    r1 = r_orbit - delta
    if r1 <= model.admissible_lower_bound + 1.0e-6:
        return np.nan
    try:
        v1 = fixed_l_effective_potential(model, r1, r_orbit)
        v2 = fixed_l_effective_potential(model, r_orbit, r_orbit)
        v3 = fixed_l_effective_potential(model, r_orbit + delta, r_orbit)
        val = (v1 - 2.0 * v2 + v3) / (delta * delta)
        return float(val) if np.isfinite(val) else np.nan
    except Exception:
        return np.nan


def get_inner_edge_fast(model: BransDickeModel, r_search_max=40.0) -> float:
    fallback = model.admissible_lower_bound + 1.0e-3
    grid = np.linspace(fallback, r_search_max, 900)
    mask = model.physical_circular_orbit(grid)
    if not np.any(mask):
        return fallback
    radii = grid[mask]
    ells = model.specific_angular_momentum(radii)
    idx = int(np.nanargmin(ells))
    sampled = float(radii[idx])
    left = max(fallback, sampled - 0.5)
    right = min(r_search_max, sampled + 0.5)
    refine = np.linspace(left, right, 500)
    mask_refine = model.physical_circular_orbit(refine)
    if not np.any(mask_refine):
        return sampled
    radii_refine = refine[mask_refine]
    ells_refine = model.specific_angular_momentum(radii_refine)
    return float(radii_refine[int(np.nanargmin(ells_refine))])


def get_outer_stable_branch_inner_edge(model: BransDickeModel, r_search_max=40.0) -> float:
    fallback = get_inner_edge_fast(model, r_search_max=r_search_max)
    grid = np.linspace(fallback, r_search_max, 800)
    stable = []
    for r in grid:
        if bool(model.physical_circular_orbit(r)) and stability_second_derivative(model, r) > 0:
            stable.append(float(r))
    if not stable:
        return fallback
    coarse = min(stable)
    left = max(model.admissible_lower_bound + 1.0e-3, coarse - 0.3)
    right = min(r_search_max, coarse + 0.3)
    refine = np.linspace(left, right, 500)
    stable_refine = []
    for r in refine:
        if bool(model.physical_circular_orbit(r)) and stability_second_derivative(model, r) > 0:
            stable_refine.append(float(r))
    return min(stable_refine) if stable_refine else coarse


def near_inner_disk_edge(model: BransDickeModel) -> float:
    if model.subcritical:
        return model.admissible_lower_bound + model.cfg.disk_inner_offset
    stable_edge = get_outer_stable_branch_inner_edge(model)
    return stable_edge if np.isfinite(stable_edge) else model.admissible_lower_bound + model.cfg.disk_inner_offset


def near_inner_radius_grid(
    r_in: float,
    r_upper: float,
    integration_step: float,
    inner_offset: float,
    near_samples: int,
    near_span: float,
) -> np.ndarray:
    near_max = min(near_span, r_upper - r_in)
    near = r_in + log_offsets(inner_offset, near_max, near_samples)
    if r_in + near_max < r_upper:
        linear = np.arange(r_in + near_max, r_upper + 0.5 * integration_step, integration_step)
    else:
        linear = np.array([], dtype=float)
    vals = np.concatenate([near, linear, np.array([r_upper])])
    vals = vals[(vals > r_in) & (vals <= r_upper)]
    return np.unique(np.round(vals, 12))


def source_radius_grid(model: BransDickeModel, r_min: float, r_max: float) -> np.ndarray:
    cfg = model.cfg
    near_max = min(cfg.source_span, r_max - r_min)
    near = r_min + log_offsets(cfg.source_inner_offset, near_max, cfg.source_log_samples)
    linear = np.linspace(r_min, r_max, max(2, cfg.source_samples))
    vals = np.concatenate([near, linear, np.array([r_min, r_max])])
    vals = vals[(vals >= r_min) & (vals <= r_max)]
    vals = np.unique(np.round(vals, 12))
    mask = model.physical_circular_orbit(vals)
    return vals[mask]


def emitted_flux_profile(model: BransDickeModel):
    cfg = model.cfg
    r_in = near_inner_disk_edge(model)
    r_upper = max(cfg.disk_outer_radius + 0.5, r_in + 1.0)
    r_grid = near_inner_radius_grid(
        r_in,
        r_upper,
        cfg.flux_integration_step,
        cfg.flux_inner_offset,
        cfg.flux_near_inner_samples,
        cfg.flux_near_inner_span,
    )
    mask = model.physical_circular_orbit(r_grid)
    r_vals = r_grid[mask]
    if len(r_vals) < 6:
        raise RuntimeError("insufficient circular-orbit support for flux profile")

    e_vals = model.specific_energy(r_vals)
    l_vals = model.specific_angular_momentum(r_vals)
    o_vals = model.omega_orbit(r_vals)
    m_vals = model.metric_factor(r_vals)
    ok = (
        np.isfinite(e_vals)
        & np.isfinite(l_vals)
        & np.isfinite(o_vals)
        & np.isfinite(m_vals)
        & (e_vals > 0)
        & (l_vals > 0)
        & (o_vals > 0)
        & (m_vals > 0)
    )
    r_vals = r_vals[ok]
    e_vals = e_vals[ok]
    l_vals = l_vals[ok]
    o_vals = o_vals[ok]
    m_vals = m_vals[ok]
    if len(r_vals) < 6:
        raise RuntimeError("insufficient valid orbit rows for flux profile")

    d_l = np.gradient(l_vals, r_vals, edge_order=2)
    d_o = np.gradient(o_vals, r_vals, edge_order=2)
    el = e_vals - o_vals * l_vals
    integrand = np.where(np.isfinite(el) & np.isfinite(d_l) & (el > 0), el * d_l, np.nan)
    if np.count_nonzero(np.isfinite(integrand)) < 5:
        raise RuntimeError("insufficient valid NT integrand samples")

    cumulative = np.zeros_like(r_vals)
    dr = np.diff(r_vals)
    v1 = integrand[:-1]
    v2 = integrand[1:]
    contrib = np.where(np.isfinite(v1) & np.isfinite(v2), 0.5 * dr * (v1 + v2), 0.0)
    cumulative[1:] = np.cumsum(contrib)

    with np.errstate(all="ignore"):
        prefix = -(1.0 / (4.0 * math.pi * m_vals)) * (d_o / (el * el))
        flux = prefix * cumulative
    clean = (
        np.isfinite(flux)
        & (flux > cfg.flux_plot_lower_cut)
        & np.isfinite(r_vals)
        & (r_vals <= cfg.disk_outer_radius)
    )
    if np.count_nonzero(clean) < 2:
        raise RuntimeError("no positive emitted-flux samples survived")
    r_clean = r_vals[clean]
    f_clean = flux[clean]
    def interp(x, r_data=r_clean, f_data=f_clean):
        return np.interp(x, r_data, f_data, left=0.0, right=0.0)

    return {
        "r": r_clean,
        "flux": f_clean,
        "interp": interp,
        "r_in": r_in,
        "r_min": float(r_clean.min()),
        "r_max": float(r_clean.max()),
    }


def source_window_from_flux(model: BransDickeModel, flux: dict) -> tuple[float, float]:
    source_min = flux["r_min"] + model.cfg.source_inner_offset
    source_max = min(
        model.cfg.disk_outer_radius,
        flux["r_max"],
        source_min + model.cfg.source_span,
    )
    return float(source_min), float(source_max)


def cumulative_trapezoid(y: np.ndarray, x: np.ndarray) -> np.ndarray:
    out = np.zeros_like(x, dtype=float)
    if len(x) < 2:
        return out
    dx = np.diff(x)
    contrib = 0.5 * dx * (y[:-1] + y[1:])
    out[1:] = np.cumsum(contrib)
    return out


def cumulative_from_top(y: np.ndarray, x: np.ndarray) -> np.ndarray:
    total = cumulative_trapezoid(y, x)
    return total[-1] - total


def invert_monotone(phi: np.ndarray, r_vals: np.ndarray):
    mask = np.isfinite(phi) & np.isfinite(r_vals)
    if np.count_nonzero(mask) < 2:
        return None
    phi_clean = phi[mask]
    r_clean = r_vals[mask]
    order = np.argsort(phi_clean)
    phi_sorted = phi_clean[order]
    r_sorted = r_clean[order]
    keep = np.concatenate([[True], np.diff(phi_sorted) > 1.0e-8])
    phi_sorted = phi_sorted[keep]
    r_sorted = r_sorted[keep]
    if len(phi_sorted) < 2:
        return None
    return phi_sorted, r_sorted


def invert_turning_radius_grid(model: BransDickeModel, b_grid: np.ndarray, r_source_min: float, r_source_max: float) -> list[float | None]:
    lower = model.r_ph if model.w > -4.0 / 3.0 else model.r_sing
    offsets = log_offsets(model.cfg.turning_inner_offset, max(r_source_max - lower, 1.0e-8), 2200)
    r0_grid = lower + offsets
    r0_grid = r0_grid[(r0_grid > lower) & (r0_grid < r_source_max)]
    if len(r0_grid) < 4:
        return [None for _ in b_grid]
    b_vals = model.turning_impact_parameter(r0_grid)
    valid = np.isfinite(b_vals) & (b_vals > 0)
    r0_grid = r0_grid[valid]
    b_vals = b_vals[valid]
    roots: list[float | None] = []
    for b in b_grid:
        diff = b_vals - b
        idx = np.where(diff[:-1] * diff[1:] <= 0)[0]
        candidates = []
        for j in idx:
            b1, b2 = b_vals[j], b_vals[j + 1]
            r1, r2 = r0_grid[j], r0_grid[j + 1]
            if abs(b2 - b1) < 1.0e-14:
                candidates.append(float(r1))
            else:
                t = (b - b1) / (b2 - b1)
                if 0.0 <= t <= 1.0:
                    candidates.append(float(r1 + t * (r2 - r1)))
        candidates = [r for r in candidates if r < r_source_max]
        roots.append(min(candidates) if candidates else None)
    return roots


def build_screen_inverse_maps(model: BransDickeModel, flux: dict, r_source_min: float, r_source_max: float):
    cfg = model.cfg
    half_width = cfg.screen_half_width
    if half_width <= 0:
        sample_r = np.linspace(r_source_min, r_source_max, 240)
        sample_b = model.turning_impact_parameter(sample_r)
        half_width = 1.12 * max(cfg.zoom_min_half_width, float(np.nanmax(sample_b[np.isfinite(sample_b)])))
    b_grid = np.linspace(0.01, math.sqrt(2.0) * half_width, cfg.screen_b_samples)
    r_source_grid_base = np.linspace(r_source_min, r_source_max, cfg.screen_r_samples)
    r_tail = r_source_max + log_offsets(1.0e-6, cfg.observer_radius - r_source_max, cfg.screen_r_samples)
    r_tail = r_tail[(r_tail > r_source_max) & (r_tail <= cfg.observer_radius)]
    r0_roots = invert_turning_radius_grid(model, b_grid, r_source_min, r_source_max)

    direct_maps = []
    for b, r0 in zip(b_grid, r0_roots):
        if r0 is not None and r0 < r_source_max:
            near_start = max(1.0e-9, r_source_min - r0)
            near_stop = max(near_start * 1.01, r_source_max - r0)
            near_source = r0 + log_offsets(near_start, near_stop, cfg.screen_r_samples)
            near_source = near_source[(near_source >= r_source_min) & (near_source <= r_source_max)]
            r_source_grid = np.unique(np.concatenate([r_source_grid_base, near_source]))
        else:
            r_source_grid = r_source_grid_base
        r_full = np.unique(np.concatenate([r_source_grid, r_tail, np.array([cfg.observer_radius])]))
        vals = model.direct_integrand(r_full, b)
        vals = np.nan_to_num(vals, nan=0.0, posinf=0.0, neginf=0.0)
        cumulative = cumulative_from_top(vals, r_full)
        phi_source = np.interp(r_source_grid, r_full, cumulative)
        b_turn_source = model.turning_impact_parameter(r_source_grid)
        valid = np.isfinite(phi_source) & np.isfinite(b_turn_source) & (b < b_turn_source)
        direct_maps.append(invert_monotone(np.where(valid, phi_source, np.nan), r_source_grid))

    turning_maps = []
    for b, r0 in zip(b_grid, r0_roots):
        if r0 is None or r0 >= r_source_max:
            turning_maps.append(None)
            continue
        r_low = max(r_source_min, r0 + cfg.turning_inner_offset)
        if r_low >= r_source_max:
            turning_maps.append(None)
            continue
        near_start = max(cfg.turning_inner_offset, r_low - r0)
        near_stop = max(near_start * 1.01, r_source_max - r0)
        near_source = r0 + log_offsets(near_start, near_stop, cfg.screen_r_samples)
        r_turn_grid = np.unique(np.concatenate([r_source_grid_base, near_source]))
        r_turn_source = r_turn_grid[(r_turn_grid >= r_low) & (r_turn_grid <= r_source_max)]
        if len(r_turn_source) < 3:
            turning_maps.append(None)
            continue
        u_source = np.sqrt(np.maximum(r_turn_source - r0, 0.0))
        u_source_max = float(np.max(u_source))
        u_obs = math.sqrt(cfg.observer_radius - r0)
        u_near = log_offsets(1.0e-8, max(u_source_max, 1.0e-7), max(20, cfg.screen_u_samples // 2))
        u_far = log_offsets(max(u_source_max, 1.0e-7), u_obs, cfg.screen_u_samples)
        u_grid = np.unique(np.concatenate([u_near, u_far, u_source, np.array([u_obs])]))
        u_grid = u_grid[(u_grid > 0) & (u_grid <= u_obs)]
        if len(u_grid) < 4:
            turning_maps.append(None)
            continue
        vals = model.turning_integrand_u(u_grid, r0, b)
        vals = np.nan_to_num(vals, nan=0.0, posinf=0.0, neginf=0.0)
        cumulative_u = cumulative_trapezoid(vals, u_grid)
        int_obs = float(cumulative_u[-1])
        int_source = np.interp(u_source, u_grid, cumulative_u)
        phi_turn = int_obs + int_source
        turning_maps.append(invert_monotone(phi_turn, r_turn_source))

    return {
        "half_width": half_width,
        "b_grid": b_grid,
        "direct": direct_maps,
        "turning": turning_maps,
    }


def required_phi_for_eta(eta_ang: np.ndarray, inc: float, k: int) -> np.ndarray:
    tan_inc = math.tan(inc)
    sin_eta = np.sin(eta_ang)
    arg = -((sin_eta * tan_inc) / np.sqrt((sin_eta * tan_inc) ** 2 + 1.0))
    return k * math.pi + np.arccos(np.clip(arg, -1.0, 1.0))


def interp_inverse_map(inv_map, t_values: np.ndarray) -> np.ndarray:
    if inv_map is None:
        return np.full_like(t_values, np.nan, dtype=float)
    phi, r_vals = inv_map
    out = np.interp(t_values, phi, r_vals, left=np.nan, right=np.nan)
    return out


def screen_flux_grid_for_order(model: BransDickeModel, flux: dict, inverse_maps: dict, k: int):
    cfg = model.cfg
    half = inverse_maps["half_width"]
    n = cfg.screen_grid_size
    alpha = np.linspace(-half, half, n)
    beta = np.linspace(-half, half, n)
    aa, bbeta = np.meshgrid(alpha, beta)
    impact = np.sqrt(aa * aa + bbeta * bbeta)
    eta_ang = np.mod(np.arctan2(bbeta, aa), 2.0 * math.pi)
    req_phi = required_phi_for_eta(eta_ang, model.inc, k)
    b_grid = inverse_maps["b_grid"]
    b_hi = np.searchsorted(b_grid, impact, side="right")
    b_hi = np.clip(b_hi, 0, len(b_grid) - 1)
    b_lo = np.maximum(b_hi - 1, 0)
    below = impact <= b_grid[0]
    above = impact >= b_grid[-1]
    b_lo[below] = 0
    b_hi[below] = 0
    b_lo[above] = len(b_grid) - 1
    b_hi[above] = len(b_grid) - 1
    denom = b_grid[b_hi] - b_grid[b_lo]
    with np.errstate(invalid="ignore", divide="ignore"):
        b_weight = np.where(denom > 0, (impact - b_grid[b_lo]) / denom, 0.0)
    b_weight = np.clip(b_weight, 0.0, 1.0)

    def observed_flux_for_map(inv_map, t_values: np.ndarray, alpha_values: np.ndarray) -> np.ndarray:
        r_vals = interp_inverse_map(inv_map, t_values)
        if np.all(~np.isfinite(r_vals)):
            return np.zeros_like(t_values, dtype=float)
        f_em = flux["interp"](r_vals)
        z_vals = model.one_plus_z_array(r_vals, alpha_values)
        with np.errstate(all="ignore"):
            f_obs = f_em / (z_vals**4)
        return np.where(np.isfinite(f_obs) & (f_obs > 0), f_obs, 0.0)

    flux_grid = np.zeros_like(impact, dtype=float)
    pair_id = b_lo * len(b_grid) + b_hi
    for pair in np.unique(pair_id):
        mask = pair_id == pair
        if not np.any(mask):
            continue
        lo = int(pair // len(b_grid))
        hi = int(pair % len(b_grid))
        w = b_weight[mask]
        t_vals = req_phi[mask]
        alpha_vals = aa[mask]
        candidates = []
        for branch_name in ("direct", "turning"):
            maps = inverse_maps[branch_name]
            f_lo = observed_flux_for_map(maps[lo], t_vals, alpha_vals)
            if hi == lo:
                f_obs = f_lo
            else:
                f_hi = observed_flux_for_map(maps[hi], t_vals, alpha_vals)
                has_lo = f_lo > 0
                has_hi = f_hi > 0
                f_obs = np.zeros_like(f_lo, dtype=float)
                both = has_lo & has_hi
                f_obs[both] = (1.0 - w[both]) * f_lo[both] + w[both] * f_hi[both]
                f_obs[has_lo & ~has_hi] = f_lo[has_lo & ~has_hi]
                f_obs[~has_lo & has_hi] = f_hi[~has_lo & has_hi]
            candidates.append(f_obs)
        if candidates:
            flux_grid[mask] = np.maximum.reduce(candidates)
    if cfg.screen_min_flux_fraction > 0 and np.max(flux_grid) > 0:
        flux_grid = np.where(flux_grid >= cfg.screen_min_flux_fraction * np.max(flux_grid), flux_grid, 0.0)
    return alpha, beta, flux_grid


def direct_delta_phi(model: BransDickeModel, r_source: float, b_vals: np.ndarray) -> np.ndarray:
    cfg = model.cfg
    max_offset = cfg.observer_radius - r_source
    offsets = np.geomspace(1.0e-8, max_offset, cfg.direct_radial_samples)
    r_grid = r_source + offsets
    b = b_vals[:, None]
    r = r_grid[None, :]
    vals = model.direct_integrand(r, b)
    vals = np.nan_to_num(vals, nan=0.0, posinf=0.0, neginf=0.0)
    return np.trapezoid(vals, r_grid, axis=1)


def gauss_interval(nodes, weights, lo: float, hi: float, func: Callable[[np.ndarray], np.ndarray]) -> float:
    if hi <= lo:
        return 0.0
    mid = 0.5 * (lo + hi)
    half = 0.5 * (hi - lo)
    u = mid + half * nodes
    vals = func(u)
    vals = np.nan_to_num(vals, nan=0.0, posinf=0.0, neginf=0.0)
    return float(half * np.dot(weights, vals))


def turning_delta_phi(model: BransDickeModel, r0: float, r_source: float) -> float:
    cfg = model.cfg
    if r0 >= r_source:
        return np.nan
    b = float(model.turning_impact_parameter(r0))
    if not np.isfinite(b) or b <= 0:
        return np.nan
    nodes, weights = model._gauss_x, model._gauss_w
    eps = 1.0e-8
    u1 = math.sqrt(max(r_source - r0, 0.0))
    u2 = math.sqrt(max(cfg.observer_radius - r0, 0.0))
    f = lambda u: model.turning_integrand_u(u, r0, b)
    return gauss_interval(nodes, weights, eps, u1, f) + gauss_interval(nodes, weights, eps, u2, f)


def build_image_path(model: BransDickeModel, r_source: float) -> np.ndarray:
    cfg = model.cfg
    if not bool(model.physical_circular_orbit(r_source)):
        return np.empty((0, 2))
    b_max = float(model.turning_impact_parameter(r_source))
    if not np.isfinite(b_max) or b_max <= 0.01:
        return np.empty((0, 2))

    b_direct = np.linspace(0.01, b_max - 1.0e-5, cfg.red_samples)
    phi_direct = direct_delta_phi(model, r_source, b_direct)
    direct = np.column_stack([b_direct, phi_direct])
    direct = direct[np.isfinite(direct).all(axis=1)]

    r_min = (
        model.r_ph + cfg.turning_inner_offset
        if model.w > -4.0 / 3.0
        else model.r_sing + cfg.turning_inner_offset
    )
    if r_source <= r_min + cfg.turning_inner_offset:
        return direct

    steps = np.arange(1, cfg.green_samples + 1, dtype=float)
    r0_power = r_min + (
        (r_source - cfg.turning_inner_offset - r_min) * (steps / cfg.green_samples) ** 4
    )
    r0_power = r0_power[::-1]
    if model.subcritical:
        max_log = min(cfg.turning_log_max_offset, r_source - model.r_sing - cfg.turning_inner_offset)
        r0_log = model.r_sing + log_offsets(cfg.turning_inner_offset, max_log, cfg.turning_log_samples)
    else:
        r0_log = np.array([], dtype=float)
    r0_vals = np.concatenate([r0_power, r0_log])
    r0_vals = r0_vals[(r0_vals >= r_min) & (r0_vals <= r_source - cfg.turning_inner_offset)]
    r0_vals = np.unique(np.round(r0_vals, 14))[::-1]

    turning_rows = []
    for r0 in r0_vals:
        b = float(model.turning_impact_parameter(r0))
        if not np.isfinite(b) or b <= 0:
            continue
        phi = turning_delta_phi(model, float(r0), r_source)
        if np.isfinite(phi):
            turning_rows.append((b, phi))
    turning = np.array(turning_rows, dtype=float) if turning_rows else np.empty((0, 2))

    return np.vstack([direct, turning]) if len(turning) else direct


def screen_root_rows(path: np.ndarray, k: int, inc: float, eta_samples: int) -> list[list[tuple[float, float, float, float]]]:
    if len(path) < 2:
        return []
    eta_vals = np.linspace(0.0, 2.0 * math.pi, eta_samples)
    phi1 = path[:-1, 1]
    phi2 = path[1:, 1]
    b1 = path[:-1, 0]
    b2 = path[1:, 0]
    denom = phi2 - phi1
    valid_seg = np.abs(denom) > 1.0e-14
    rows = []
    tan_inc = math.tan(inc)
    for eta_ang in eta_vals:
        req_phi = k * math.pi + math.acos(
            -((math.sin(eta_ang) * tan_inc) / math.sqrt((math.sin(eta_ang) ** 2) * tan_inc**2 + 1.0))
        )
        cross = valid_seg & (((phi1 <= req_phi) & (req_phi <= phi2)) | ((phi2 <= req_phi) & (req_phi <= phi1)))
        idx = np.where(cross)[0]
        roots = []
        for j in idx:
            t = (req_phi - phi1[j]) / denom[j]
            if 0.0 <= t <= 1.0:
                b_val = b1[j] + t * (b2[j] - b1[j])
                roots.append((eta_ang, b_val * math.cos(eta_ang), b_val * math.sin(eta_ang), b_val))
        if roots:
            roots.sort(key=lambda row: -row[3])
            dedup = []
            seen = set()
            for row in roots:
                key = round(row[3], 10)
                if key not in seen:
                    dedup.append(row)
                    seen.add(key)
            rows.append(dedup)
        else:
            rows.append([])
    return rows


def build_branch_data(
    model: BransDickeModel,
    r_source: float,
    flux_func: Callable[[float], float],
) -> dict:
    path = build_image_path(model, r_source)
    branches_by_order = {}
    for k in model.cfg.k_orders:
        rows = screen_root_rows(path, k, model.inc, model.cfg.eta_samples)
        max_roots = max((len(row) for row in rows), default=0)
        roots = {}
        for root_index in range(max_roots):
            pts = []
            for row in rows:
                if len(row) > root_index:
                    _, alpha, beta, _ = row[root_index]
                    z = model.one_plus_z(r_source, np.array([alpha]))[0]
                    f_em = flux_func(r_source)
                    f_obs = f_em / (z**4) if np.isfinite(z) and z > 0 and f_em > 0 else 0.0
                    pts.append({"alpha": alpha, "beta": beta, "flux": float(f_obs)})
            if pts:
                roots[root_index] = pts
        branches_by_order[k] = roots
    return {"r_source": r_source, "branches": branches_by_order}


def build_dataset(model: BransDickeModel):
    t0 = time.time()
    flux = emitted_flux_profile(model)
    source_min = flux["r_min"] + model.cfg.source_inner_offset
    source_max = min(model.cfg.disk_outer_radius, flux["r_max"], source_min + model.cfg.source_span)
    source_radii = source_radius_grid(model, source_min, source_max)
    if len(source_radii) < 2:
        raise RuntimeError("insufficient source slices after circular-orbit filtering")

    if model.cfg.verbose:
        print(
            f"omega={model.w:.5f}; r_sing={model.r_sing:.8g}; r_ph={model.r_ph:.8g}; "
            f"r_in={flux['r_in']:.8g}; source slices={len(source_radii)}"
        )
    branch_sets = []
    for i, r_source in enumerate(source_radii, start=1):
        if model.cfg.verbose:
            print(f"  source {i:03d}/{len(source_radii)} r={r_source:.8g}")
        branch_sets.append(build_branch_data(model, float(r_source), lambda r: float(flux["interp"](r))))
    all_flux = [
        pt["flux"]
        for source in branch_sets
        for roots in source["branches"].values()
        for pts in roots.values()
        for pt in pts
    ]
    fmax = max([1.0e-14, *all_flux])
    if model.cfg.verbose:
        print(f"built dataset in {time.time() - t0:.1f}s; max Fobs={fmax:.8g}")
    return {
        "model": model,
        "flux": flux,
        "source_radii": source_radii,
        "branch_sets": branch_sets,
        "observed_flux_max": fmax,
    }


def points_for_orders(dataset, orders: tuple[int, ...]) -> np.ndarray:
    pts = []
    for source in dataset["branch_sets"]:
        for k in orders:
            for root_pts in source["branches"].get(k, {}).values():
                pts.extend([[p["alpha"], p["beta"]] for p in root_pts])
    return np.array(pts, dtype=float) if pts else np.empty((0, 2))


def flux_values_for_orders(dataset, orders: tuple[int, ...]) -> np.ndarray:
    vals = []
    for source in dataset["branch_sets"]:
        for k in orders:
            for root_pts in source["branches"].get(k, {}).values():
                vals.extend([p["flux"] for p in root_pts])
    return np.array(vals, dtype=float)


def points_flux_for_orders(dataset, orders: tuple[int, ...]) -> tuple[np.ndarray, np.ndarray]:
    pts = []
    vals = []
    for source in dataset["branch_sets"]:
        for k in orders:
            for root_pts in source["branches"].get(k, {}).values():
                for p in root_pts:
                    pts.append([p["alpha"], p["beta"]])
                    vals.append(p["flux"])
    if not pts:
        return np.empty((0, 2)), np.empty((0,))
    pts_arr = np.array(pts, dtype=float)
    vals_arr = np.array(vals, dtype=float)
    mask = np.isfinite(pts_arr).all(axis=1) & np.isfinite(vals_arr) & (vals_arr > 0)
    return pts_arr[mask], vals_arr[mask]


def deduplicate_points_values(
    pts: np.ndarray,
    vals: np.ndarray,
    decimals: int = 7,
) -> tuple[np.ndarray, np.ndarray]:
    if len(pts) == 0:
        return pts, vals
    buckets: dict[tuple[float, float], float] = {}
    rounded = np.round(pts, decimals)
    for key_arr, val in zip(rounded, vals):
        key = (float(key_arr[0]), float(key_arr[1]))
        buckets[key] = max(float(val), buckets.get(key, 0.0))
    pts_out = np.array(list(buckets.keys()), dtype=float)
    vals_out = np.array(list(buckets.values()), dtype=float)
    return pts_out, vals_out


def zoom_range(dataset, orders: tuple[int, ...]) -> tuple[tuple[float, float], tuple[float, float]]:
    cfg = dataset["model"].cfg
    pts = points_for_orders(dataset, orders)
    if len(pts) < 4:
        h = cfg.zoom_min_half_width
        return (-h, h), (-h, h)
    qlo, qhi = cfg.zoom_quantile_low, cfg.zoom_quantile_high
    qx = np.quantile(pts[:, 0], [qlo, qhi])
    qy = np.quantile(pts[:, 1], [qlo, qhi])
    cx, cy = float(qx.mean()), float(qy.mean())
    half = max(
        cfg.zoom_min_half_width,
        (1.0 + cfg.zoom_padding_fraction) * max((qx[1] - qx[0]) / 2.0, (qy[1] - qy[0]) / 2.0),
    )
    return (cx - half, cx + half), (cy - half, cy + half)


def flux_scale(values: np.ndarray, norm: float, mode: str, cfg: Config) -> np.ndarray:
    x = np.clip(values / norm, 0.0, 1.0) if norm > 0 else np.zeros_like(values)
    if mode == "log":
        floor = cfg.log_flux_floor_fraction
        return np.clip((np.log10(np.maximum(x, floor)) - np.log10(floor)) / (0.0 - np.log10(floor)), 0.0, 1.0)
    if mode == "gamma":
        return x ** cfg.gamma_flux_exponent
    return x


def render_view(dataset, name: str, orders: tuple[int, ...], mode: str):
    model = dataset["model"]
    cfg = model.cfg
    xr, yr = zoom_range(dataset, orders)
    max_seg = cfg.zoom_segment_max_fraction * max(xr[1] - xr[0], yr[1] - yr[0])

    segments = []
    values = []
    colors = []
    order_colors = {0: "#ff7a14", 1: "#3385ff", 2: "#eeeeee"}
    for source in dataset["branch_sets"]:
        for k in orders:
            for root_pts in source["branches"].get(k, {}).values():
                for p1, p2 in zip(root_pts[:-1], root_pts[1:]):
                    xy1 = np.array([p1["alpha"], p1["beta"]], dtype=float)
                    xy2 = np.array([p2["alpha"], p2["beta"]], dtype=float)
                    if not np.all(np.isfinite(xy1)) or not np.all(np.isfinite(xy2)):
                        continue
                    if np.linalg.norm(xy2 - xy1) > max_seg:
                        continue
                    segments.append([xy1, xy2])
                    values.append(0.5 * (p1["flux"] + p2["flux"]))
                    colors.append(order_colors.get(k, "#aaaaaa"))

    fig, ax = plt.subplots(figsize=(6.0, 6.0), dpi=cfg.image_dpi)
    fig.patch.set_facecolor("#0d121a")
    ax.set_facecolor("#0d121a")
    if segments:
        if mode == "geometry":
            lc = LineCollection(segments, colors=colors, linewidths=0.55, alpha=0.78)
        else:
            vals = np.array(values, dtype=float)
            order_vals = flux_values_for_orders(dataset, orders)
            norm = max(1.0e-14, float(np.nanmax(order_vals)) if len(order_vals) else dataset["observed_flux_max"])
            scaled = flux_scale(vals, norm, mode, cfg)
            lc = LineCollection(segments, cmap="magma", linewidths=0.72, alpha=0.94)
            lc.set_array(scaled)
            lc.set_clim(0.0, 1.0)
        ax.add_collection(lc)

    ax.set_xlim(*xr)
    ax.set_ylim(*yr)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel(r"$\alpha\,[G_\infty M]$", color="white")
    ax.set_ylabel(r"$\beta\,[G_\infty M]$", color="white")
    ax.tick_params(colors="white", which="both", direction="in", top=True, right=True)
    for spine in ax.spines.values():
        spine.set_color("#dddddd")
    ax.set_title(
        rf"$\omega={model.w:.5f}$  {name}",
        color="white",
        fontweight="bold",
        pad=10,
    )
    fig.tight_layout()
    return fig


def render_filled_view(dataset, name: str, orders: tuple[int, ...]):
    model = dataset["model"]
    cfg = model.cfg
    xr, yr, triang, vals_scaled = triangulated_flux_for_orders(dataset, orders)

    fig, ax = plt.subplots(figsize=(6.0, 6.0), dpi=cfg.image_dpi)
    fig.patch.set_facecolor("#0d121a")
    ax.set_facecolor("#0d121a")

    if triang is not None and vals_scaled is not None:
        ax.tripcolor(
            triang,
            vals_scaled,
            shading="gouraud",
            cmap="inferno",
            vmin=0.0,
            vmax=1.0,
            alpha=1.0,
        )
    else:
        ax.text(
            0.5,
            0.5,
            "insufficient points",
            color="white",
            transform=ax.transAxes,
            ha="center",
            va="center",
        )

    ax.set_xlim(*xr)
    ax.set_ylim(*yr)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel(r"$\alpha\,[G_\infty M]$", color="white")
    ax.set_ylabel(r"$\beta\,[G_\infty M]$", color="white")
    ax.tick_params(colors="white", which="both", direction="in", top=True, right=True)
    for spine in ax.spines.values():
        spine.set_color("#dddddd")
    ax.set_title(
        rf"$\omega={model.w:.5f}$  {name}",
        color="white",
        fontweight="bold",
        pad=10,
    )
    fig.tight_layout()
    return fig


def triangulated_flux_for_orders(
    dataset,
    orders: tuple[int, ...],
    norm: float | None = None,
    plot_range: tuple[tuple[float, float], tuple[float, float]] | None = None,
):
    model = dataset["model"]
    cfg = model.cfg
    xr, yr = plot_range if plot_range is not None else zoom_range(dataset, orders)
    pts, vals = points_flux_for_orders(dataset, orders)
    in_view = (
        (pts[:, 0] >= xr[0])
        & (pts[:, 0] <= xr[1])
        & (pts[:, 1] >= yr[0])
        & (pts[:, 1] <= yr[1])
    ) if len(pts) else np.array([], dtype=bool)
    pts, vals = deduplicate_points_values(pts[in_view], vals[in_view])
    if len(pts) < 4:
        return xr, yr, None, None

    norm_val = max(1.0e-14, float(norm) if norm is not None else float(np.nanmax(vals)))
    vals_scaled = vals / norm_val
    try:
        triang = mtri.Triangulation(pts[:, 0], pts[:, 1])
    except Exception:
        return xr, yr, None, None

    triangles = triang.triangles
    if len(triangles) == 0:
        return xr, yr, None, None
    p = pts[triangles]
    e01 = np.linalg.norm(p[:, 0, :] - p[:, 1, :], axis=1)
    e12 = np.linalg.norm(p[:, 1, :] - p[:, 2, :], axis=1)
    e20 = np.linalg.norm(p[:, 2, :] - p[:, 0, :], axis=1)
    max_edge = cfg.filled_triangle_max_fraction * max(xr[1] - xr[0], yr[1] - yr[0])
    mask = np.maximum.reduce([e01, e12, e20]) > max_edge
    if len(mask) == 0 or np.all(mask):
        return xr, yr, None, None
    triang.set_mask(mask)
    return xr, yr, triang, vals_scaled


def style_image_axes(ax, xr, yr):
    ax.set_xlim(*xr)
    ax.set_ylim(*yr)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel(r"$\alpha\,[G_\infty M]$", color="white")
    ax.set_ylabel(r"$\beta\,[G_\infty M]$", color="white")
    ax.tick_params(colors="white", which="both", direction="in", top=True, right=True)
    for spine in ax.spines.values():
        spine.set_color("#dddddd")


def render_paper_style_view(dataset, name: str, orders: tuple[int, ...]):
    model = dataset["model"]
    cfg = model.cfg
    plot_range = zoom_range(dataset, orders)
    xr, yr = plot_range
    global_vals = flux_values_for_orders(dataset, orders)
    global_norm = max(
        1.0e-14,
        float(np.nanmax(global_vals)) if len(global_vals) else dataset["observed_flux_max"],
    )
    order_groups = [(k,) for k in orders] if len(orders) > 1 else [orders]

    fig, ax = plt.subplots(figsize=(6.2, 6.0), dpi=cfg.image_dpi)
    fig.patch.set_facecolor("#0d121a")
    ax.set_facecolor("#0d121a")

    levels = np.linspace(0.0, 1.0, max(4, cfg.paper_contour_levels))
    line_levels = np.linspace(0.1, 0.9, cfg.paper_contour_line_levels)
    filled = None
    for group in order_groups:
        _, _, triang, vals_scaled = triangulated_flux_for_orders(
            dataset,
            group,
            norm=global_norm,
            plot_range=plot_range,
        )
        if triang is None or vals_scaled is None:
            continue
        filled = ax.tricontourf(
            triang,
            vals_scaled,
            levels=levels,
            cmap=flux_colormap(cfg.paper_colormap),
            vmin=0.0,
            vmax=1.0,
        )
        if cfg.paper_contour_line_levels > 0:
            visible_line_levels = line_levels[
                (line_levels >= np.nanmin(vals_scaled)) & (line_levels <= np.nanmax(vals_scaled))
            ]
            if len(visible_line_levels):
                ax.tricontour(
                    triang,
                    vals_scaled,
                    levels=visible_line_levels,
                    colors="white",
                    linewidths=0.28,
                    alpha=0.34,
                )
    if filled is not None:
        if cfg.paper_show_colorbar:
            cbar = fig.colorbar(filled, ax=ax, fraction=0.046, pad=0.035)
            cbar.set_label(r"$F_{\rm obs}/F_{\rm obs,max}$", color="white")
            cbar.ax.yaxis.set_tick_params(color="white")
            plt.setp(cbar.ax.get_yticklabels(), color="white")
            cbar.outline.set_edgecolor("#dddddd")
    else:
        ax.text(
            0.5,
            0.5,
            "insufficient points",
            color="white",
            transform=ax.transAxes,
            ha="center",
            va="center",
        )

    style_image_axes(ax, xr, yr)
    ax.set_title(
        rf"$\omega={model.w:.5f}$  {name}",
        color="white",
        fontweight="bold",
        pad=10,
    )
    fig.tight_layout()
    return fig


def smooth_masked_grid(z: np.ma.MaskedArray, passes: int) -> np.ma.MaskedArray:
    if passes <= 0:
        return z
    mask = np.ma.getmaskarray(z)
    data = z.filled(0.0).astype(float)
    weight = (~mask).astype(float)
    kernel = np.array(
        [
            [1.0, 2.0, 1.0],
            [2.0, 4.0, 2.0],
            [1.0, 2.0, 1.0],
        ],
        dtype=float,
    )
    for _ in range(passes):
        data_pad = np.pad(data, 1, mode="edge")
        weight_pad = np.pad(weight, 1, mode="edge")
        data_acc = np.zeros_like(data)
        weight_acc = np.zeros_like(weight)
        for i in range(3):
            for j in range(3):
                data_acc += kernel[i, j] * data_pad[i : i + data.shape[0], j : j + data.shape[1]]
                weight_acc += kernel[i, j] * weight_pad[i : i + weight.shape[0], j : j + weight.shape[1]]
        with np.errstate(invalid="ignore", divide="ignore"):
            data = np.where(weight_acc > 0, data_acc / weight_acc, 0.0)
        data[mask] = 0.0
    return np.ma.array(data, mask=mask)


def stretched_screen_flux_grid(flux_grid: np.ndarray, cfg: Config) -> np.ma.MaskedArray:
    mask = ~(np.isfinite(flux_grid) & (flux_grid > 0))
    if np.all(mask):
        return np.ma.array(np.zeros_like(flux_grid, dtype=float), mask=mask)

    data = np.where(mask, 0.0, flux_grid).astype(float)
    positive = data[~mask]
    max_flux = float(np.nanmax(positive))
    if max_flux <= 0:
        return np.ma.array(np.zeros_like(flux_grid, dtype=float), mask=mask)

    stretch = cfg.screen_flux_stretch.lower()
    if stretch == "linear":
        z = data / max_flux
    elif stretch == "sqrt":
        z = np.sqrt(np.clip(data / max_flux, 0.0, None))
    elif stretch == "gamma":
        gamma = max(cfg.screen_flux_gamma, 1.0e-6)
        z = np.power(np.clip(data / max_flux, 0.0, None), gamma)
    elif stretch == "log":
        floor = max(cfg.screen_flux_log_floor_fraction * max_flux, 1.0e-300)
        z = np.log1p(data / floor) / np.log1p(max_flux / floor)
    elif stretch == "asinh":
        soft = max(cfg.screen_flux_asinh_softening, 1.0e-12)
        z = np.arcsinh(data / (soft * max_flux)) / np.arcsinh(1.0 / soft)
    elif stretch == "percentile":
        p = min(max(cfg.screen_flux_percentile, 50.0), 100.0)
        cap = max(float(np.nanpercentile(positive, p)), 1.0e-300)
        z = np.clip(data / cap, 0.0, 1.0)
    elif stretch == "equalize":
        sorted_vals = np.sort(positive)
        cdf = np.linspace(0.0, 1.0, len(sorted_vals))
        z = np.zeros_like(data)
        z[~mask] = np.interp(positive, sorted_vals, cdf)
    else:
        raise ValueError(f"unknown screen flux stretch: {cfg.screen_flux_stretch}")

    z = np.clip(z, 0.0, 1.0)
    return np.ma.array(z, mask=mask)


def interpolated_flux_grid_for_orders(
    dataset,
    orders: tuple[int, ...],
    norm: float,
    plot_range: tuple[tuple[float, float], tuple[float, float]],
):
    model = dataset["model"]
    cfg = model.cfg
    xr, yr = plot_range
    _, _, triang, vals_scaled = triangulated_flux_for_orders(
        dataset,
        orders,
        norm=norm,
        plot_range=plot_range,
    )
    if triang is None or vals_scaled is None:
        return None, None, None
    xi = np.linspace(xr[0], xr[1], cfg.paper_grid_size)
    yi = np.linspace(yr[0], yr[1], cfg.paper_grid_size)
    xx, yy = np.meshgrid(xi, yi)
    interp = mtri.LinearTriInterpolator(triang, vals_scaled)
    zz = interp(xx, yy)
    zz = np.ma.masked_invalid(zz)
    zz = smooth_masked_grid(zz, cfg.paper_smoothing_passes)
    return xi, yi, np.ma.clip(zz, 0.0, 1.0)


def combine_masked_grids(grids: list[np.ma.MaskedArray]) -> np.ma.MaskedArray | None:
    valid = [g for g in grids if g is not None]
    if not valid:
        return None
    data = np.zeros(valid[0].shape, dtype=float)
    mask_all = np.ones(valid[0].shape, dtype=bool)
    for grid in valid:
        mask = np.ma.getmaskarray(grid)
        data = np.where(~mask, np.maximum(data, grid.filled(0.0)), data)
        mask_all &= mask
    return np.ma.array(data, mask=mask_all)


def render_paper_raster_view(dataset, name: str, orders: tuple[int, ...]):
    model = dataset["model"]
    cfg = model.cfg
    plot_range = zoom_range(dataset, orders)
    xr, yr = plot_range
    global_vals = flux_values_for_orders(dataset, orders)
    global_norm = max(
        1.0e-14,
        float(np.nanmax(global_vals)) if len(global_vals) else dataset["observed_flux_max"],
    )
    order_groups = [(k,) for k in orders] if len(orders) > 1 else [orders]

    xi = yi = None
    grids = []
    for group in order_groups:
        xi, yi, zz = interpolated_flux_grid_for_orders(
            dataset,
            group,
            norm=global_norm,
            plot_range=plot_range,
        )
        if zz is not None:
            grids.append(zz)
    zz = combine_masked_grids(grids)

    fig, ax = plt.subplots(figsize=(6.2, 6.0), dpi=cfg.image_dpi)
    fig.patch.set_facecolor("#0d121a")
    ax.set_facecolor("#0d121a")

    image = None
    if zz is not None and xi is not None and yi is not None:
        cmap = flux_colormap(cfg.paper_colormap).copy()
        cmap.set_bad((0.0, 0.0, 0.0, 0.0))
        image = ax.imshow(
            zz,
            origin="lower",
            extent=(xr[0], xr[1], yr[0], yr[1]),
            cmap=cmap,
            vmin=0.0,
            vmax=1.0,
            interpolation=cfg.raster_interpolation,
        )
        if cfg.paper_contour_line_levels > 0:
            line_levels = np.linspace(0.1, 0.9, cfg.paper_contour_line_levels)
            ax.contour(
                xi,
                yi,
                zz,
                levels=line_levels,
                colors="white",
                linewidths=0.22,
                alpha=0.26,
            )
        if cfg.paper_show_colorbar:
            cbar = fig.colorbar(image, ax=ax, fraction=0.046, pad=0.035)
            cbar.set_label(r"$F_{\rm obs}/F_{\rm obs,max}$", color="white")
            cbar.ax.yaxis.set_tick_params(color="white")
            plt.setp(cbar.ax.get_yticklabels(), color="white")
            cbar.outline.set_edgecolor("#dddddd")
    else:
        ax.text(
            0.5,
            0.5,
            "insufficient points",
            color="white",
            transform=ax.transAxes,
            ha="center",
            va="center",
        )

    style_image_axes(ax, xr, yr)
    ax.set_title(
        rf"$\omega={model.w:.5f}$  {name}",
        color="white",
        fontweight="bold",
        pad=10,
    )
    fig.tight_layout()
    return fig


def render_screen_flux_image(
    model: BransDickeModel,
    alpha: np.ndarray,
    beta: np.ndarray,
    flux_grid: np.ndarray,
    name: str,
):
    cfg = model.cfg
    fig, ax = plt.subplots(figsize=(6.2, 6.0), dpi=cfg.image_dpi)
    fig.patch.set_facecolor("#0d121a")
    ax.set_facecolor("#0d121a")
    max_flux = float(np.nanmax(flux_grid)) if np.any(np.isfinite(flux_grid)) else 0.0
    if max_flux > 0:
        z_raw = stretched_screen_flux_grid(flux_grid, cfg)
        z = smooth_masked_grid(z_raw, cfg.paper_smoothing_passes)
        cmap = flux_colormap(cfg.paper_colormap).copy()
        cmap.set_bad((0.0, 0.0, 0.0, 0.0))
        image = ax.imshow(
            z,
            origin="lower",
            extent=(alpha[0], alpha[-1], beta[0], beta[-1]),
            cmap=cmap,
            vmin=0.0,
            vmax=1.0,
            interpolation=cfg.raster_interpolation,
        )
        if cfg.paper_contour_line_levels > 0:
            line_levels = np.linspace(0.1, 0.9, cfg.paper_contour_line_levels)
            ax.contour(
                alpha,
                beta,
                z,
                levels=line_levels,
                colors="white",
                linewidths=0.20,
                alpha=0.22,
            )
        if cfg.paper_show_colorbar:
            cbar = fig.colorbar(image, ax=ax, fraction=0.046, pad=0.035)
            cbar.set_label(
                rf"$F_{{\rm obs}}/F_{{\rm obs,max}}$ ({cfg.screen_flux_stretch})",
                color="white",
            )
            cbar.ax.yaxis.set_tick_params(color="white")
            plt.setp(cbar.ax.get_yticklabels(), color="white")
            cbar.outline.set_edgecolor("#dddddd")
    else:
        ax.text(
            0.5,
            0.5,
            "no valid screen intersections",
            color="white",
            transform=ax.transAxes,
            ha="center",
            va="center",
        )
    xr = (alpha[0], alpha[-1])
    yr = (beta[0], beta[-1])
    style_image_axes(ax, xr, yr)
    title_names = {
        f"{cfg.screen_output_prefix}_All": f"{cfg.screen_title_scope} total",
        f"{cfg.screen_output_prefix}_PrimaryK0": "primary image",
        f"{cfg.screen_output_prefix}_SecondaryK1": "secondary image",
        f"{cfg.screen_output_prefix}_TertiaryK2": "tertiary image",
        f"{cfg.screen_output_prefix}_TertiaryK2_Audit": "tertiary image audit",
    }
    display_name = title_names.get(name, name.replace("_", " "))
    ax.set_title(
        rf"$\omega={model.w:.5f}$  {display_name} [{cfg.screen_flux_stretch}]",
        color="white",
        fontweight="bold",
        fontsize=15,
        pad=10,
    )
    fig.tight_layout()
    return fig


def run_screen_mode(cfg: Config):
    model = BransDickeModel(cfg)
    t0 = time.time()
    flux = emitted_flux_profile(model)
    r_source_min, r_source_max = source_window_from_flux(model, flux)
    if cfg.verbose:
        print(
            f"omega={model.w:.5f}; r_sing={model.r_sing:.8g}; r_ph={model.r_ph:.8g}; "
            f"r_in={flux['r_in']:.8g}; screen source window={r_source_min:.8g} to {r_source_max:.8g}"
        )
        print("building inverse screen maps...")
    inverse_maps = build_screen_inverse_maps(model, flux, r_source_min, r_source_max)
    if cfg.verbose:
        print(
            f"inverse maps ready in {time.time() - t0:.1f}s; "
            f"screen half-width={inverse_maps['half_width']:.6g}"
        )
    tag = omega_tag(cfg.omega)
    run_dir = cfg.export_dir / f"{cfg.export_base_name}_w{tag}"
    active_orders = cfg.k_orders if cfg.screen_include_k2 else tuple(k for k in cfg.k_orders if k < 2)
    order_grids = {}
    for k in active_orders:
        if cfg.verbose:
            print(f"rasterizing screen order k={k}...")
        order_grids[k] = screen_flux_grid_for_order(model, flux, inverse_maps, k)

    alpha = next(iter(order_grids.values()))[0]
    beta = next(iter(order_grids.values()))[1]
    all_flux = np.maximum.reduce([order_grids[k][2] for k in active_orders])
    order_names = {
        0: f"{cfg.screen_output_prefix}_PrimaryK0",
        1: f"{cfg.screen_output_prefix}_SecondaryK1",
        2: f"{cfg.screen_output_prefix}_TertiaryK2" if cfg.screen_include_k2 else f"{cfg.screen_output_prefix}_TertiaryK2_Audit",
    }
    views = [(f"{cfg.screen_output_prefix}_All", all_flux)]
    views.extend([(order_names.get(k, f"InnerScreenFlux_K{k}"), order_grids[k][2]) for k in active_orders])
    for view_name, flux_grid in views:
        fig = render_screen_flux_image(model, alpha, beta, flux_grid, view_name)
        path_base = run_dir / view_name
        export_fig(fig, path_base, cfg.export_pdf)
        if cfg.verbose:
            print(f"exported {path_base}.png")
    if cfg.verbose:
        print(f"screen mode finished in {time.time() - t0:.1f}s")


def export_fig(fig, path_base: Path, export_pdf: bool):
    path_base.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path_base.with_suffix(".png"), facecolor=fig.get_facecolor(), bbox_inches="tight")
    if export_pdf:
        fig.savefig(path_base.with_suffix(".pdf"), facecolor=fig.get_facecolor(), bbox_inches="tight")
    plt.close(fig)


def run(cfg: Config):
    if cfg.output_set == "screen":
        run_screen_mode(cfg)
        return
    model = BransDickeModel(cfg)
    dataset = build_dataset(model)
    tag = omega_tag(cfg.omega)
    run_dir = cfg.export_dir / f"{cfg.export_base_name}_w{tag}"
    curve_views = [
        ("InnerGeometryAll", cfg.k_orders, "geometry"),
        ("InnerLogObservedAll", cfg.k_orders, "log"),
        ("InnerGammaObservedAll", cfg.k_orders, "gamma"),
        ("InnerGeometryK0", (0,), "geometry"),
        ("InnerLogObservedK0", (0,), "log"),
        ("InnerGeometryK1", (1,), "geometry"),
        ("InnerLogObservedK1", (1,), "log"),
        ("InnerGeometryK2", (2,), "geometry"),
        ("InnerLogObservedK2", (2,), "log"),
    ]
    filled_views = [
        ("InnerFilledLinearAll", cfg.k_orders, "filled_linear"),
        ("InnerFilledLinearK0", (0,), "filled_linear"),
        ("InnerFilledLinearK1", (1,), "filled_linear"),
        ("InnerFilledLinearK2", (2,), "filled_linear"),
    ]
    paper_views = [
        ("PaperLinearContourAll", cfg.k_orders, "paper_linear"),
        ("PaperLinearContourK0", (0,), "paper_linear"),
        ("PaperLinearContourK1", (1,), "paper_linear"),
        ("PaperLinearContourK2", (2,), "paper_linear"),
    ]
    raster_views = [
        ("PaperRasterLinearAll", cfg.k_orders, "paper_raster"),
        ("PaperRasterLinearK0", (0,), "paper_raster"),
        ("PaperRasterLinearK1", (1,), "paper_raster"),
        ("PaperRasterLinearK2", (2,), "paper_raster"),
    ]
    if cfg.output_set == "curves":
        views = curve_views
    elif cfg.output_set == "filled":
        views = filled_views
    elif cfg.output_set == "paper":
        views = paper_views
    elif cfg.output_set == "all":
        views = curve_views + filled_views + paper_views + raster_views
    else:
        views = raster_views
    for view_name, orders, mode in views:
        if mode == "filled_linear":
            fig = render_filled_view(dataset, view_name, orders)
        elif mode == "paper_linear":
            fig = render_paper_style_view(dataset, view_name, orders)
        elif mode == "paper_raster":
            fig = render_paper_raster_view(dataset, view_name, orders)
        else:
            fig = render_view(dataset, view_name, orders, mode)
        path_base = run_dir / view_name
        export_fig(fig, path_base, cfg.export_pdf)
        if cfg.verbose:
            print(f"exported {path_base}.png")


def parse_args() -> Config:
    parser = argparse.ArgumentParser(description="Fast BD near-inner flux-image diagnostic renderer.")
    parser.add_argument("--omega", type=float, default=Config.omega)
    parser.add_argument("--inclination-deg", type=float, default=Config.inclination_deg)
    parser.add_argument("--source-samples", type=int, default=Config.source_samples)
    parser.add_argument("--source-log-samples", type=int, default=Config.source_log_samples)
    parser.add_argument("--source-span", type=float, default=Config.source_span)
    parser.add_argument("--source-inner-offset", type=float, default=Config.source_inner_offset)
    parser.add_argument("--flux-inner-offset", type=float, default=Config.flux_inner_offset)
    parser.add_argument("--flux-integration-step", type=float, default=Config.flux_integration_step)
    parser.add_argument("--flux-near-inner-samples", type=int, default=Config.flux_near_inner_samples)
    parser.add_argument("--flux-near-inner-span", type=float, default=Config.flux_near_inner_span)
    parser.add_argument("--eta-samples", type=int, default=Config.eta_samples)
    parser.add_argument("--red-samples", type=int, default=Config.red_samples)
    parser.add_argument("--green-samples", type=int, default=Config.green_samples)
    parser.add_argument("--turning-log-samples", type=int, default=Config.turning_log_samples)
    parser.add_argument("--direct-radial-samples", type=int, default=Config.direct_radial_samples)
    parser.add_argument("--turning-quad-samples", type=int, default=Config.turning_quad_samples)
    parser.add_argument("--zoom-segment-max-fraction", type=float, default=Config.zoom_segment_max_fraction)
    parser.add_argument("--filled-triangle-max-fraction", type=float, default=Config.filled_triangle_max_fraction)
    parser.add_argument("--paper-contour-levels", type=int, default=Config.paper_contour_levels)
    parser.add_argument("--paper-contour-line-levels", type=int, default=Config.paper_contour_line_levels)
    parser.add_argument("--paper-colormap", default=Config.paper_colormap)
    parser.add_argument("--paper-grid-size", type=int, default=Config.paper_grid_size)
    parser.add_argument("--paper-smoothing-passes", type=int, default=Config.paper_smoothing_passes)
    parser.add_argument("--raster-interpolation", default=Config.raster_interpolation)
    parser.add_argument("--screen-grid-size", type=int, default=Config.screen_grid_size)
    parser.add_argument("--screen-b-samples", type=int, default=Config.screen_b_samples)
    parser.add_argument("--screen-r-samples", type=int, default=Config.screen_r_samples)
    parser.add_argument("--screen-u-samples", type=int, default=Config.screen_u_samples)
    parser.add_argument("--screen-half-width", type=float, default=Config.screen_half_width)
    parser.add_argument("--screen-min-flux-fraction", type=float, default=Config.screen_min_flux_fraction)
    parser.add_argument("--include-k2", action="store_true")
    parser.add_argument(
        "--screen-flux-stretch",
        choices=("linear", "sqrt", "gamma", "log", "asinh", "percentile", "equalize"),
        default=Config.screen_flux_stretch,
    )
    parser.add_argument("--screen-flux-gamma", type=float, default=Config.screen_flux_gamma)
    parser.add_argument("--screen-flux-log-floor-fraction", type=float, default=Config.screen_flux_log_floor_fraction)
    parser.add_argument("--screen-flux-asinh-softening", type=float, default=Config.screen_flux_asinh_softening)
    parser.add_argument("--screen-flux-percentile", type=float, default=Config.screen_flux_percentile)
    parser.add_argument("--screen-output-prefix", default=Config.screen_output_prefix)
    parser.add_argument("--screen-title-scope", default=Config.screen_title_scope)
    parser.add_argument("--no-colorbar", action="store_true")
    parser.add_argument("--image-dpi", type=int, default=Config.image_dpi)
    parser.add_argument("--no-pdf", action="store_true")
    parser.add_argument("--export-dir", type=Path, default=EXPORT_DIR)
    parser.add_argument("--export-base-name", default=Config.export_base_name)
    parser.add_argument("--output-set", choices=("screen", "raster", "paper", "filled", "curves", "all"), default=Config.output_set)
    parser.add_argument("--quiet", action="store_true")
    args = parser.parse_args()
    return Config(
        omega=args.omega,
        inclination_deg=args.inclination_deg,
        source_samples=args.source_samples,
        source_log_samples=args.source_log_samples,
        source_span=args.source_span,
        source_inner_offset=args.source_inner_offset,
        flux_inner_offset=args.flux_inner_offset,
        flux_integration_step=args.flux_integration_step,
        flux_near_inner_samples=args.flux_near_inner_samples,
        flux_near_inner_span=args.flux_near_inner_span,
        eta_samples=args.eta_samples,
        red_samples=args.red_samples,
        green_samples=args.green_samples,
        turning_log_samples=args.turning_log_samples,
        direct_radial_samples=args.direct_radial_samples,
        turning_quad_samples=args.turning_quad_samples,
        zoom_segment_max_fraction=args.zoom_segment_max_fraction,
        filled_triangle_max_fraction=args.filled_triangle_max_fraction,
        paper_contour_levels=args.paper_contour_levels,
        paper_contour_line_levels=args.paper_contour_line_levels,
        paper_colormap=args.paper_colormap,
        paper_grid_size=args.paper_grid_size,
        paper_smoothing_passes=args.paper_smoothing_passes,
        raster_interpolation=args.raster_interpolation,
        screen_grid_size=args.screen_grid_size,
        screen_b_samples=args.screen_b_samples,
        screen_r_samples=args.screen_r_samples,
        screen_u_samples=args.screen_u_samples,
        screen_half_width=args.screen_half_width,
        screen_min_flux_fraction=args.screen_min_flux_fraction,
        screen_include_k2=args.include_k2,
        screen_flux_stretch=args.screen_flux_stretch,
        screen_flux_gamma=args.screen_flux_gamma,
        screen_flux_log_floor_fraction=args.screen_flux_log_floor_fraction,
        screen_flux_asinh_softening=args.screen_flux_asinh_softening,
        screen_flux_percentile=args.screen_flux_percentile,
        screen_output_prefix=args.screen_output_prefix,
        screen_title_scope=args.screen_title_scope,
        paper_show_colorbar=not args.no_colorbar,
        image_dpi=args.image_dpi,
        export_pdf=not args.no_pdf,
        export_dir=args.export_dir,
        export_base_name=args.export_base_name,
        output_set=args.output_set,
        verbose=not args.quiet,
    )


if __name__ == "__main__":
    run(parse_args())
