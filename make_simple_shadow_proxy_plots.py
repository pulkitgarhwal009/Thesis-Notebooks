import argparse
from pathlib import Path
import math

import numpy as np
import matplotlib.pyplot as plt


SCRIPT_DIR = Path(__file__).resolve().parent
DEFAULT_EXPORT_DIR = SCRIPT_DIR / "outputs" / "observational_constraints"


def bd_shadow_ratio(omega: float) -> float:
    """Return b_sh(omega)/(3 sqrt(3) M) for the external-photon-sphere branch."""
    A = math.sqrt((2.0 * omega + 4.0) / (2.0 * omega + 3.0))
    B = -((omega + 1.0) / (omega + 2.0)) * A
    eta = 1.0 / A  # M = 1

    r_ph = eta * (1.0 + A - B)
    X_ph = 1.0 - 2.0 * eta / r_ph

    b_sh = r_ph * (X_ph ** ((1.0 + B - A) / 2.0))
    b_gr = 3.0 * math.sqrt(3.0)
    return b_sh / b_gr


def bd_shadow_diameter(omega: float) -> float:
    """Return the dimensionless shadow diameter 2 b_sh/M."""
    return 6.0 * math.sqrt(3.0) * bd_shadow_ratio(omega)


def crossing_for_ratio(target_ratio: float, lo: float = 0.0, hi: float = 100.0) -> float:
    """Bisection solve for b_sh/b_GR = target_ratio."""
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if bd_shadow_ratio(mid) < target_ratio:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def save_all(fig, filename_stem: str, output_dirs: list[Path]) -> None:
    for out_dir in output_dirs:
        out_dir.mkdir(parents=True, exist_ok=True)
        fig.savefig(out_dir / f"{filename_stem}.png", bbox_inches="tight")
        fig.savefig(out_dir / f"{filename_stem}.pdf", bbox_inches="tight")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Generate simple Brans-Dicke shadow-scale proxy plots."
    )
    parser.add_argument(
        "--export-dir",
        type=Path,
        default=DEFAULT_EXPORT_DIR,
        help="Primary output directory. Defaults to ./outputs/observational_constraints.",
    )
    parser.add_argument(
        "--extra-export-dir",
        type=Path,
        action="append",
        default=[],
        help="Optional additional output directory. Can be repeated.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    output_dirs = [args.export_dir, *args.extra_export_dir]

    omega = np.r_[np.linspace(0.0, 12.0, 500), np.linspace(12.2, 100.0, 450)]
    diameter = np.array([bd_shadow_diameter(float(w)) for w in omega])
    deficit_percent = 100.0 * (1.0 - np.array([bd_shadow_ratio(float(w)) for w in omega]))

    gr_diameter = 6.0 * math.sqrt(3.0)
    omega_10 = crossing_for_ratio(0.90)
    omega_5 = crossing_for_ratio(0.95)
    omega_1 = crossing_for_ratio(0.99)

    plt.rcParams.update(
        {
            "font.family": "serif",
            "font.size": 12,
            "axes.linewidth": 0.9,
            "xtick.direction": "in",
            "ytick.direction": "in",
            "xtick.top": True,
            "ytick.right": True,
        }
    )

    fig, ax = plt.subplots(figsize=(8.2, 4.7), dpi=220)
    ax.set_facecolor("#f2f2f2")
    ax.plot(omega, diameter, color="#0b4dff", lw=2.4, label="BD shadow diameter")
    ax.axhline(
        gr_diameter,
        color="black",
        lw=1.7,
        ls=(0, (2, 2)),
        label="Schwarzschild diameter",
    )
    ax.axhspan(
        0.9 * gr_diameter,
        1.1 * gr_diameter,
        color="#d9d9d9",
        alpha=0.75,
        zorder=0,
        label=r"$\pm 10\%$ band",
    )
    ax.axhline(0.9 * gr_diameter, color="#d62728", lw=1.5, ls=(0, (4, 3)))
    ax.axhline(1.1 * gr_diameter, color="#d62728", lw=1.5, ls=(0, (4, 3)))
    ax.axvline(omega_10, color="#159a22", lw=2.0)
    ax.text(
        omega_10 + 0.9,
        0.9 * gr_diameter - 0.13,
        rf"$\omega\simeq {omega_10:.2f}$",
        color="#159a22",
        fontsize=12,
    )
    ax.set_xlim(0.0, 100.0)
    ax.set_ylim(7.55, 11.55)
    ax.set_xlabel(r"Brans--Dicke coupling $\omega$")
    ax.set_ylabel(r"Shadow diameter $2b_{\rm sh}/M$")
    ax.legend(frameon=False, loc="center left", bbox_to_anchor=(1.02, 0.55))
    ax.grid(color="white", lw=1.0)
    fig.tight_layout()
    save_all(fig, "BD_ObsShadow_simple_diameter_band_v1", output_dirs)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7.2, 4.5), dpi=220)
    ax.plot(omega, deficit_percent, color="#103d73", lw=2.3)
    for y, label in [(10.0, "10%"), (5.0, "5%"), (1.0, "1%")]:
        ax.axhline(y, color="#c43c39", lw=1.1, ls=(0, (4, 3)))
        ax.text(101.5, y, label, va="center", color="#c43c39", fontsize=10)
    for x, y, label in [
        (omega_10, 10.0, rf"$\omega\simeq {omega_10:.2f}$"),
        (omega_5, 5.0, rf"$\omega\simeq {omega_5:.1f}$"),
        (omega_1, 1.0, rf"$\omega\simeq {omega_1:.1f}$"),
    ]:
        ax.axvline(x, color="#777777", lw=0.9, ls=":")
        ax.text(x + 1.0, y + 1.0, label, fontsize=10, color="#444444")
    ax.set_xlim(0.0, 105.0)
    ax.set_ylim(0.0, 28.0)
    ax.set_xlabel(r"Brans--Dicke coupling $\omega$")
    ax.set_ylabel(r"Shadow-scale deficit $100(1-b_{\rm sh}/b_{\rm GR})$")
    ax.grid(alpha=0.25)
    fig.tight_layout()
    save_all(fig, "BD_ObsShadow_simple_fractional_deficit_v1", output_dirs)
    plt.close(fig)

    print(f"omega_10={omega_10:.6f}")
    print(f"omega_5={omega_5:.6f}")
    print(f"omega_1={omega_1:.6f}")


if __name__ == "__main__":
    main()
