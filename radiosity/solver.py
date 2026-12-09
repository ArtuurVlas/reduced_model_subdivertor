"""Radiosity solve for the 2D free-molecular box.

All rates are per metre of depth [s^-1 m^-1]; fluxes per unit area [m^-2 s^-1].
"""
import numpy as np

from radiosity.gatesource import complete_gates, default_gates, gate_arrival_rates
from radiosity.geometry import box_geometry
from radiosity.mesh import build_panels
from radiosity.viewfactors import view_factor_matrix
from radiosity.walls import panel_temperatures


def panel_zeta(panels, zeta_pump):
    """Capture probability per panel (N,) [-]: 0 on walls, zeta_pump on the pump,
    1 on gates (everything arriving at a gate leaves the box)."""
    label = panels["label"]
    zeta = np.zeros(len(label))
    zeta[label == "pump"] = zeta_pump
    zeta[np.char.startswith(label.astype(str), "gate")] = 1.0
    return zeta


def solve_radiosity(F, Y, zeta):
    """Emitted rates N (N,) [s^-1 m^-1] from (I - D F^T) N = D Y, D = diag(1 - zeta).

    F[i, j]: view factor from i to j [-]; Y: direct gate arrival rates [s^-1 m^-1];
    zeta: capture probability per panel [-] (derivation.md Step 6).
    """
    D = 1.0 - zeta
    A = np.eye(len(Y)) - D[:, None] * F.T
    return np.linalg.solve(A, D * Y)


def run_model(mesh_size=0.01, zeta_pump=0.3, gates=None, T_wall=300.0, geometry=None):
    """Mesh, view factors, gate source and radiosity solve; returns a dict of results.

    mesh_size [m]; zeta_pump [-]; gates: dict label -> list of Maxwellian components
    (default: default_gates()); T_wall [K]: wall and pump temperature, one number or a
    dict segment -> T (see radiosity.walls). Stored in the result as "T_wall" (dict per
    segment) and "T_panel" (per panel) for the moments; the fluxes do not depend on it.
    geometry: a radiosity.geometry dict (default: the box); stored as "geometry".
    Rates per metre depth [s^-1 m^-1], fluxes [m^-2 s^-1].
    """
    if geometry is None:
        geometry = box_geometry()
    panels = build_panels(geometry, mesh_size)
    T_seg, T_panel = panel_temperatures(panels, T_wall)
    gates = complete_gates(panels, default_gates() if gates is None else gates)
    F = view_factor_matrix(panels)
    Y, inflow = gate_arrival_rates(panels, gates)
    zeta = panel_zeta(panels, zeta_pump)
    N = solve_radiosity(F, Y, zeta)

    # Arriving rate per panel: re-emitted gas from all panels + direct gate gas
    A = F.T @ N + Y
    L = panels["length"]
    pump = panels["label"] == "pump"
    leaving = {g: A[panels["label"] == g].sum() for g in gates}
    total_in = sum(inflow.values())
    pumped = (zeta[pump] * A[pump]).sum()          # Step 7
    return {
        "panels": panels, "F": F, "Y": Y, "zeta": zeta,
        "gates": gates, "mesh_size": mesh_size, "geometry": geometry,
        "T_wall": T_seg, "T_panel": T_panel,
        "emitted": N, "arriving": A, "J": N / L, "Phi": A / L,
        "inflow": inflow, "pumped": pumped, "leaving": leaving,
        "pumped_fraction": pumped / total_in,
        "leaving_fraction": {g: v / total_in for g, v in leaving.items()},
    }
