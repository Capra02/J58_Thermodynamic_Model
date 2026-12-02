"""Plot the compressor and turbine maps imported by maps_off_design.

Run from anywhere with the project environment:

    python Off_design/plot_maps.py

Both maps use the course convention: corrected flow on the x-axis, pressure
ratio on the y-axis, one curve per corrected speed line N, the beta lines, the
surge line / PR limits and smooth efficiency contours (evaluated on a dense
(N, beta) grid through the map lookups).

Saves compressor_map.png and turbine_map.png next to this script and shows
the figures if a display is available.
"""

from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np
from import_maps_off_design import load_compressor_map, load_turbine_map

OUT_DIR = Path(__file__).resolve().parent

GRID = 50  # points per axis of the dense (N, beta) grid used for the contours


def _dense_points(lookup_flow, lookup_pr, lookup_eta, speeds, betas):
    """Evaluate flow, PR and efficiency on a dense (N, beta) grid for contouring."""
    n_grid = np.linspace(speeds.min(), speeds.max(), GRID)
    b_grid = np.linspace(betas.min(), betas.max(), GRID)
    flow = np.array([[lookup_flow(n, b) for b in b_grid] for n in n_grid])
    pr = np.array([[lookup_pr(n, b) for b in b_grid] for n in n_grid])
    eta = np.array([[lookup_eta(n, b) for b in b_grid] for n in n_grid])
    return flow, pr, eta


def _add_eta_contours(ax, flow, pr, eta):
    """Smooth efficiency contours on the (flow, PR) plane."""
    triang = mtri.Triangulation(flow.ravel(), pr.ravel())
    contours = ax.tricontour(triang, eta.ravel(), levels=10, cmap="viridis", linewidths=0.7)
    ax.clabel(contours, fmt="eta=%.2f", fontsize=8)


def plot_compressor_map(comp, path: Path) -> None:
    """Compressor map: PR vs corrected flow per speed line, beta lines, surge line, eta contours."""
    fig, (ax_map, ax_eta) = plt.subplots(1, 2, figsize=(15, 6.5))

    mf = comp.sections["Mass Flow"]
    pr = comp.sections["Pressure Ratio"]
    et = comp.sections["Efficiency"]

    for i, n in enumerate(mf.speeds):
        ax_map.plot(mf.values[i], pr.values[i], label=f"N={n:.3g}")
        ax_eta.plot(mf.values[i], et.values[i], label=f"N={n:.3g}")

    # beta lines across the speed lines
    for j in range(0, len(mf.betas), 2):
        ax_map.plot(mf.values[:, j], pr.values[:, j], color="0.7", lw=0.6, zorder=1)

    surge_m, surge_pr = comp.surge_line()
    ax_map.plot(surge_m, surge_pr, "k--", lw=2.5, label="surge line")

    flow_g, pr_g, eta_g = _dense_points(comp.mass_flow, comp.pressure_ratio, comp.efficiency,
                                        mf.speeds, mf.betas)
    _add_eta_contours(ax_map, flow_g, pr_g, eta_g)

    ax_map.set_xlabel("corrected mass flow (map units)")
    ax_map.set_ylabel("pressure ratio")
    ax_map.set_title("Compressor map")
    ax_map.legend(fontsize=8, ncol=2)
    ax_map.grid(alpha=0.3)

    ax_eta.set_xlabel("corrected mass flow (map units)")
    ax_eta.set_ylabel("isentropic efficiency")
    ax_eta.set_title("Compressor efficiency")
    ax_eta.legend(fontsize=8, ncol=2)
    ax_eta.grid(alpha=0.3)

    fig.tight_layout()
    fig.savefig(path, dpi=150)


def plot_turbine_map(turb, path: Path) -> None:
    """Turbine map: PR vs corrected flow per speed line, PR limits, eta contours."""
    fig, (ax_map, ax_eta) = plt.subplots(1, 2, figsize=(15, 6.5))

    mf = turb.sections["Mass Flow"]

    for n, pr, flow, eta in turb.speed_lines():
        ax_map.plot(flow, pr, label=f"N={n:.3g}")
        ax_eta.plot(flow, eta, label=f"N={n:.3g}")

    n_grid = np.linspace(mf.speeds.min(), mf.speeds.max(), 50)
    ax_map.plot([turb.mass_flow(n, 0.0) for n in n_grid],
                [turb.pressure_ratio_limits(n)[0] for n in n_grid],
                "k--", lw=2, label="PR min (beta=0)")
    ax_map.plot([turb.mass_flow(n, 1.0) for n in n_grid],
                [turb.pressure_ratio_limits(n)[1] for n in n_grid],
                "k:", lw=2, label="PR max (beta=1)")

    ax_map.set_xlabel("corrected flow parameter (map units)")
    ax_map.set_ylabel("pressure ratio (expansion)")
    ax_map.set_title("Turbine map")
    ax_map.legend(fontsize=8, ncol=2)
    ax_map.grid(alpha=0.3)

    ax_eta.set_xlabel("corrected flow parameter (map units)")
    ax_eta.set_ylabel("isentropic efficiency")
    ax_eta.set_title("Turbine efficiency")
    ax_eta.legend(fontsize=8, ncol=2)
    ax_eta.grid(alpha=0.3)

    fig.tight_layout()
    fig.savefig(path, dpi=150)


if __name__ == "__main__":
    compressor = load_compressor_map()
    turbine = load_turbine_map()

    comp_path = OUT_DIR / "compressor_map.png"
    turb_path = OUT_DIR / "turbine_map.png"
    plot_compressor_map(compressor, comp_path)
    plot_turbine_map(turbine, turb_path)
    print(f"saved {comp_path}")
    print(f"saved {turb_path}")
    plt.show()
