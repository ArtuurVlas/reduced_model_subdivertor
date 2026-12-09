"""Deterministic radiosity model vs test-particle Monte Carlo, side by side.

Usage:  python compare.py [--mesh 0.01] [--zeta 0.3] [--n 1e19] [--T 300]
                          [--V 600 -600 300] [--T_wall 300] [--particles 200000] [--seed 12345]
                          [--moments [--cells 10]] [--geometry file.toml] [--save compare.png]
Same options as show_results.py, plus the number of MC particles and the seed.
Default: prints pumped and gate fractions (deterministic, MC +- 1 sigma, difference in
sigma) and draws the show_results figure with the MC points and error bars added.
--moments: compares the gas state instead, per cell of a cells x cells grid: prints the
common shift and scatter of (det - MC)/sigma for n, T, p, u_x, u_y and plots MC against deterministic.
"""
import matplotlib.pyplot as plt
import numpy as np

from montecarlo.tpmc import run_tpmc
from radiosity.moments import cell_average
from radiosity.solver import run_model
from show_results import case_parser, describe_case, gates_from_args, geometry_from_args, plot_results


def compare_case(mesh_size, zeta_pump, gates, n_particles, seed, T_wall=300.0, geometry=None,
                 absorbance=None, T_reflect=None):
    """Run both models on the same panels, both at wall temperature T_wall [K], in the
    geometry (None: the box), with the gate absorbance and T_reflect dicts. Returns (det, mc): the run_model and run_tpmc result dicts
    (rates per metre depth [s^-1 m^-1])."""
    det = run_model(mesh_size, zeta_pump, gates, T_wall=T_wall, geometry=geometry,
                    absorbance=absorbance, T_reflect=T_reflect)
    mc = run_tpmc(det["panels"], zeta_pump, gates, n_particles=n_particles, seed=seed,
                  T_wall=T_wall, absorbance=absorbance, T_reflect=T_reflect)
    return det, mc


def compare_moments(mesh_size, zeta_pump, gates, n_particles, seed, nx=10, ny=10,
                    T_wall=300.0, geometry=None, absorbance=None, T_reflect=None):
    """Gas state per cell of an nx x ny grid from both models on the same panels, both
    at wall temperature T_wall [K], in the geometry (None: the box), with the gate
    absorbance and T_reflect dicts. Cells not fully
    inside the gas are NaN in both.

    Returns (det_cells, mc_cells): the cell_average dict and run_tpmc's "cells" dict
    (n [m^-3], u [m/s], T [K], p [Pa]; MC values with "_err" batch errors).
    """
    det = run_model(mesh_size, zeta_pump, gates, T_wall=T_wall, geometry=geometry,
                    absorbance=absorbance, T_reflect=T_reflect)
    mc = run_tpmc(det["panels"], zeta_pump, gates, n_particles=n_particles, seed=seed,
                  T_wall=T_wall, grid=(nx, ny), absorbance=absorbance, T_reflect=T_reflect)
    return cell_average(det, nx, ny), mc["cells"]


def z_summary(z):
    """Summary of z = (det - MC) / sigma over cells or panels (NaN left out).

    All cells (and panels) are tallied from the same particles, so the MC values share
    one common shift: a run whose particles stay a little longer raises every cell at
    once. Each sigma is right, but the z are not independent, and rms z alone is not
    ~1 for pure noise. Split it: "shift" = mean z (pure noise: within about +-1, as one
    draw; at most N(0, 1) when the cells move fully together), "scatter" = rms of
    z - shift (pure noise: ~1), "max_dev" = max |z - shift|.
    """
    z = np.asarray(z, dtype=float)
    z = z[np.isfinite(z)]
    shift = z.mean()
    return {"shift": shift, "scatter": np.sqrt(np.mean((z - shift) ** 2)),
            "max_dev": np.abs(z - shift).max()}


MOMENTS = [  # name, unit, how to take it from a cells dict
    ("n", "m$^{-3}$", lambda c: c["n"], lambda c: c["n_err"]),
    ("T", "K", lambda c: c["T"], lambda c: c["T_err"]),
    ("p", "Pa", lambda c: c["p"], lambda c: c["p_err"]),
    ("u_x", "m/s", lambda c: c["u"][:, 0], lambda c: c["u_err"][:, 0]),
    ("u_y", "m/s", lambda c: c["u"][:, 1], lambda c: c["u_err"][:, 1]),
]


def print_moment_comparison(det, mc):
    """Per quantity, over cells, z = (det - MC) / sigma split as in z_summary."""
    print(f"{'per cell':10s}{'shift':>8s}{'scatter':>9s}{'max dev':>9s}"
          "   (pure noise: shift within ~+-1, scatter ~1; see z_summary)")
    for name, _, get, err in MOMENTS:
        s = z_summary((get(det) - get(mc)) / err(mc))
        print(f"{name:10s}{s['shift']:+8.2f}{s['scatter']:9.2f}{s['max_dev']:9.2f}")


def plot_moment_comparison(det, mc):
    """Four panels (n, T, p, u_y): MC with 1-sigma error bars against deterministic,
    one point per cell, with the line y = x."""
    fig, axes = plt.subplots(2, 2, figsize=(10, 9), layout="constrained")
    for ax, i in zip(axes.flat, (0, 1, 2, 4)):
        name, unit, get, err = MOMENTS[i]
        x, y = get(det), get(mc)
        lo, hi = np.nanmin([np.nanmin(x), np.nanmin(y)]), np.nanmax([np.nanmax(x), np.nanmax(y)])
        pad = 0.05 * (hi - lo)
        ax.plot([lo - pad, hi + pad], [lo - pad, hi + pad], color="#999999", lw=1, label="y = x")
        ax.errorbar(x, y, yerr=err(mc), fmt="o", ms=3.5, mfc="white", color="#257de0",
                    elinewidth=1, label="cells")
        label = name.replace("u_y", "$u_y$")
        ax.set_xlabel(f"deterministic {label} [{unit}]")
        ax.set_ylabel(f"Monte Carlo {label} [{unit}]")
        ax.set_aspect("equal")
        ax.grid(color="#eeeeee", lw=0.6)
    axes[0, 0].legend(frameon=False)
    return fig


def print_comparison(det, mc):
    """Table of fractions: deterministic, MC +- sigma, (det - MC) / sigma ("exact" when the
    MC fraction has no spread, e.g. every particle pumped); and a
    per-panel summary of (det - MC) / sigma for the arriving rate."""
    rows = [("pumped", det["pumped_fraction"], mc["pumped_fraction"], mc["pumped_fraction_err"])]
    rows += [(f"out {g}", det["leaving_fraction"][g], mc["leaving_fraction"][g],
              mc["leaving_fraction_err"][g]) for g in det["leaving_fraction"]]
    print(f"{'fraction of inflow':20s}{'deterministic':>14s}{'Monte Carlo':>20s}{'diff/sigma':>12s}")
    for name, d, m, e in rows:
        # MC error 0: every particle ended the same way, the MC fraction is exact
        z = f"{(d - m) / e:.2f}" if e > 0 else "exact" if abs(d - m) < 1e-9 else f"diff {d - m:+.1e}"
        print(f"{name:20s}{d:14.4f}{m:12.4f} +- {e:.4f}{z:>12s}")
    z = (det["arriving"] - mc["arriving"]) / mc["arriving_err"]
    s = z_summary(z)
    print(f"per panel arriving rate, (det - MC)/sigma over {len(z)} panels: "
          f"shift {s['shift']:+.2f}, scatter {s['scatter']:.2f}, max |z - shift| {s['max_dev']:.2f}"
          "  (pure noise: shift within ~+-1, scatter ~1)")


def main():
    ap = case_parser(__doc__.splitlines()[0])
    ap.add_argument("--particles", type=int, default=200_000, help="number of MC particles")
    ap.add_argument("--seed", type=int, default=12345, help="MC random seed")
    ap.add_argument("--moments", action="store_true", help="compare n, u, T, p per cell")
    ap.add_argument("--cells", type=int, default=10, help="cells per side for --moments")
    a = ap.parse_args()
    geometry = geometry_from_args(a)
    gates = gates_from_args(a, geometry)

    if a.moments:
        det, mc = compare_moments(a.mesh, a.zeta, gates, a.particles, a.seed,
                                  a.cells, a.cells, T_wall=a.T_wall, geometry=geometry)
        print(f"mesh {a.mesh} m, zeta {a.zeta}, T_wall {a.T_wall:g} K, gate n {a.n:g} m^-3, T {a.T:g} K, V {a.V} m/s, "
              f"MC particles {a.particles}, seed {a.seed}, {a.cells} x {a.cells} cells")
        print_moment_comparison(det, mc)
        fig = plot_moment_comparison(det, mc)
        if a.save:
            fig.savefig(a.save, dpi=120)
        else:
            plt.show()
        return

    det, mc = compare_case(a.mesh, a.zeta, gates, a.particles, a.seed,
                           T_wall=a.T_wall, geometry=geometry)
    print(describe_case(a, len(det["J"])) + f", MC particles {a.particles}, seed {a.seed}")
    print_comparison(det, mc)

    fig = plot_results(det, mc)
    if a.save:
        fig.savefig(a.save, dpi=120)
    else:
        plt.show()


if __name__ == "__main__":
    main()
