"""Deterministic radiosity model vs test-particle Monte Carlo, side by side.

Usage:  python compare.py [--mesh 0.01] [--zeta 0.3] [--n 1e19] [--T 300]
                          [--V 600 -600 300] [--particles 200000] [--seed 12345]
                          [--save compare.png]
Same options as show_results.py, plus the number of MC particles and the seed.
Prints pumped and gate fractions (deterministic, MC +- 1 sigma, difference in sigma)
and draws the show_results figure with the MC points and error bars added.
"""
import matplotlib.pyplot as plt
import numpy as np

from show_results import case_parser, describe_case, gates_from_args, plot_results
from solver import run_model
from tpmc import run_tpmc


def compare_case(mesh_size, zeta_pump, gates, n_particles, seed):
    """Run both models on the same panels. Returns (det, mc): the run_model and
    run_tpmc result dicts (rates per metre depth [s^-1 m^-1])."""
    det = run_model(mesh_size, zeta_pump, gates)
    mc = run_tpmc(det["panels"], zeta_pump, gates, n_particles=n_particles, seed=seed)
    return det, mc


def print_comparison(det, mc):
    """Table of fractions: deterministic, MC +- sigma, (det - MC) / sigma; and a
    per-panel summary of (det - MC) / sigma for the arriving rate."""
    rows = [("pumped", det["pumped_fraction"], mc["pumped_fraction"], mc["pumped_fraction_err"])]
    rows += [(f"out {g}", det["leaving_fraction"][g], mc["leaving_fraction"][g],
              mc["leaving_fraction_err"][g]) for g in det["leaving_fraction"]]
    print(f"{'fraction of inflow':20s}{'deterministic':>14s}{'Monte Carlo':>20s}{'diff/sigma':>12s}")
    for name, d, m, e in rows:
        print(f"{name:20s}{d:14.4f}{m:12.4f} +- {e:.4f}{(d - m) / e:12.2f}")
    z = (det["arriving"] - mc["arriving"]) / mc["arriving_err"]
    print(f"per panel arriving rate, (det - MC)/sigma over {len(z)} panels: "
          f"mean {z.mean():.2f}, rms {np.sqrt(np.mean(z**2)):.2f}, max |z| {np.abs(z).max():.2f}")


def main():
    ap = case_parser(__doc__.splitlines()[0])
    ap.add_argument("--particles", type=int, default=200_000, help="number of MC particles")
    ap.add_argument("--seed", type=int, default=12345, help="MC random seed")
    a = ap.parse_args()

    det, mc = compare_case(a.mesh, a.zeta, gates_from_args(a), a.particles, a.seed)
    print(describe_case(a, len(det["J"])) + f", MC particles {a.particles}, seed {a.seed}")
    print_comparison(det, mc)

    fig = plot_results(det, mc)
    if a.save:
        fig.savefig(a.save, dpi=120)
    else:
        plt.show()


if __name__ == "__main__":
    main()
