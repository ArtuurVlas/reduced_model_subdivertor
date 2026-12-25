"""Hot molecules coming down through the gates, in the limit where they fly much further than the room is wide.

BGK and Shakhov relax every molecule towards one Maxwellian at the local mean. A few very hot molecules then heat and drag all the cold gas around them, which
real pair collisions do not do (docs/research/2026-12-24-hot-molecules-collision-model.md). Here the hot part flies without collisions to its first wall hit; what the
wall re-emits joins the cold gas, which is solved with collisions (dvm.solve). No parameters, but a condition: the free path of the hot part (free_path) must be
much longer than the room. JT-60SA: 0.3-1 m against 0.05-0.5 m. ITER and DEMO: not valid.
"""
import numpy as np

from collisions import dvm
from radiosity.constants import K_B, M_D2
from radiosity.gatesource import complete_absorbance
from radiosity.solver import panel_zeta, run_model

# Momentum transfer cross section of H2 with H2 at rest [1e-20 m^2] against the energy of the moving molecule [eV]: Phelps, J. Phys. Chem. Ref. Data 19 (1990) 653, Table 10.
# Measured below 0.3 eV (viscosity) and above 1 keV, interpolated by Phelps in between. D2: the same at the same energy.
_E = (0.1, 1.0, 13.34, 100.0, 1000.0)
_Q = (19.8, 12.5, 3.43, 0.445, 0.0114)


def free_path(n, T):
    """Mean free path [m] of a molecule with the mean energy 2 kT of a gas at rest at T [K] crossing a gate, in cold gas of density n [1/m^3]."""
    E = 2 * T / 11604.518
    return 1 / (n * 1e-20 * np.exp(np.interp(np.log(E), np.log(_E), np.log(_Q))))


def solve(geometry, mesh_size, gates, *, T_hot=2000.0, zeta_pump=0.3, absorbance=None, released=None, **kw):
    """As dvm.solve, but the parts of the inflow hotter than T_hot [K] cross the room without collisions. "fractions" are of the whole inflow; "cold" is the
    result of dvm.solve for the rest, "path" the shortest free path of a hot part [m]. The density and the returning gas do not include the hot part."""
    gas = {g: [v] if isinstance(v, dict) else list(v) for g, v in gates.items()}
    hot = {g: [{**x, "V": np.asarray(x.get("V", (0, 0, 0)), float)} for x in v if x["T"] > T_hot] for g, v in gas.items()}
    cold = {g: [x for x in v if x["T"] <= T_hot] for g, v in gas.items()}
    first = run_model(mesh_size, zeta_pump, hot, geometry=geometry, absorbance=absorbance)
    P = first["panels"]
    hits, zeta = first["Y"], panel_zeta(P, zeta_pump, complete_absorbance(P, absorbance, zeta_pump))
    own = np.zeros(len(zeta)) if released is None else np.asarray(released(P) if callable(released) else released, float)
    s = dvm.solve(geometry, mesh_size, cold, zeta_pump=zeta_pump, absorbance=absorbance, released=own + (1 - zeta) * hits / P["length"], **kw)
    total = s["inflow"] + (zeta * hits).sum()
    out = {o: (f * s["inflow"] + (zeta * hits)[P["label"] == ("pump" if o == "pumped" else o)].sum()) / total for o, f in s["fractions"].items()}
    n = np.average(s["n"], weights=s["mesh"].area)
    return {"fractions": out, "inflow": total, "cold": s, "hits": hits, "path": min((free_path(n, x["T"]) for v in hot.values() for x in v), default=np.inf)}
